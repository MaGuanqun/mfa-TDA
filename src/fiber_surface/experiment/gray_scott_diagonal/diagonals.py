"""Try both diagonals of each remaining directed CA rim and select the admissible one with the smallest worst angle."""
import csv
import json
import numpy as np
from workflow import out, run, cfg, read_ply, write_ply, SideField, samples
from fronts import open_edges, wallmask, h
from local_front import angles, native, bin_dir
from topology import topology

src = out / 'partial.ply'
p, f, l, corners = read_ply(src)
low, high = p[f].min(1), p[f].max(1)
_, off = open_edges(p, f)
assert len(off) == 8
successor = {int(a):int(b) for a,b in off}
assert len(successor) == 8 and set(successor) == set(successor.values())
loops = []
while successor:
    start = min(successor)
    ring = [start]
    while (vertex := successor.pop(ring[-1])) != start:
        ring.append(vertex)
    assert len(ring) == 4
    for a,b in zip(ring, np.roll(ring,-1)):
        faces = np.flatnonzero((f==a).any(1) & (f==b).any(1))
        assert len(faces) == 1 and l[faces[0]] == 3
    loops.append(ring)
def audit(field,points,added,removed,name):
    tri=points[added]
    lengths,n,area,minor=angles(tri)
    sites=samples(tri)
    val,j=field.derivatives(sites.reshape(-1,3))
    grad=-j[:,2].reshape(-1,7,3)
    cos=np.einsum('ij,ikj->ik',n,grad)/(area[:,None]*np.linalg.norm(grad,axis=2))
    largest=np.degrees(np.arccos(np.clip(cos,-1,1))).max(1)
    val=val.reshape(-1,7,3)
    path=out/(name+'-sites.txt')
    np.savetxt(path,np.column_stack([np.full(sites.size//3,3),sites.reshape(-1,3)]),fmt=['%d','%.17g','%.17g','%.17g'])
    prefix=out/(name+'-sites')
    native([bin_dir/'fiber_grid_recovery','project-samples',run/'stages',path,prefix],prefix.with_suffix('.log'),(0,2))
    data=np.genfromtxt(prefix.with_suffix('.csv'),names=True,delimiter=',',ndmin=1)
    # Check other nearby sides and all new faces with the native intersection predicate.
    near=np.flatnonzero(((low<=tri.max((0,1))+1e-8)&(high>=tri.min((0,1))-1e-8)).all(1))
    near=np.setdiff1d(near,removed)
    local=np.vstack([f[near],added]);lab=np.r_[l[near],np.full(len(added),3)]
    subset=out/(name+'-probe.ply')
    write_ply(subset,points,local,lab,corners)
    rc=native([bin_dir/'fiber_repair_boundary',run/'stages',subset,out/name],out/(name+'.log'),(0,1))
    pairs=None
    if rc==0:
        with (out/(name+'_pairs.csv')).open() as fp:pairs=len(list(csv.DictReader(fp)))
    es=np.sort(np.concatenate([local[:,[k,(k+1)%3]] for k in range(3)]),axis=1)
    _,cnt=np.unique(es,axis=0,return_counts=True)
    num_dup=len(local)-len(np.unique(np.sort(local,axis=1),axis=0))
    residual=float(abs(val[:,:3,2]).max())
    stats=dict(faces=len(added),removed=len(removed),max_angle=float(largest.max()),faces_over_85=int((largest>85).sum()),
               faces_over_90=int((largest>90).sum()),min_corner_angle=float(minor.min()),max_edge_length=float(lengths.max()),
               vertex_residual=residual,range_inside=bool(val[:,:3].min()>=-1.01e-10),
               sites=len(data),failed_projections=int((data['success']==0).sum()),
               max_projection=float(data['distance'].max()),intersecting_pairs=pairs,duplicate_faces=num_dup,
               nonmanifold_edges=int((cnt>2).sum()),native_status=rc)
    stats['ok']=bool(rc==0 and pairs==0 and not num_dup and not (cnt>2).any() and stats['range_inside'] and residual<=1.01e-10
                     and largest.max()<=cfg['angle'] and minor.min()>=.1 and lengths.max()<=2*h+1e-10 and data['success'].all())
    return stats

def passes_except_angle(stats):
    return (stats['native_status']==0 and stats['intersecting_pairs']==0 and stats['duplicate_faces']==0 and
            stats['nonmanifold_edges']==0 and stats['range_inside'] and stats['vertex_residual']<=1.01e-10 and
            stats['min_corner_angle']>=.1 and stats['max_edge_length']<=2*h+1e-10 and stats['failed_projections']==0)

def on_box_edges(x,faces):
    edges,_=open_edges(x,faces)
    on=wallmask(x)
    return set(tuple(sorted(map(int,edge))) for edge in edges[(on[edges[:,0]]&on[edges[:,1]]).any(1)])


direct = {}
with SideField(cfg, 2) as field:
    for idx, ring in enumerate(loops, 1):
        trials = {}
        for shift in (0, 1):
            a,b,c,d = map(int,np.roll(ring,-shift))
            label = f'diagonal-{a}-{c}'
            trials[label] = audit(field, p, np.array([[c,b,a],[d,c,a]]), [], f'loop{idx}-{label}')
        direct[str(idx)] = trials
added=[];records=[]
for idx,ring in enumerate(loops,1):
    options=[]
    for shift in (0,1):
        a,b,c,d=map(int,np.roll(ring,-shift))
        stats=direct[str(idx)][f'diagonal-{a}-{c}']
        if passes_except_angle(stats):options.append((stats['max_angle'],a,c,np.array([[c,b,a],[d,c,a]]),stats))
    if not options:raise ValueError(f'Loop {idx} has no admissible diagonal')
    _,a,c,t,st=min(options,key=lambda x:x[0])
    added.extend(t)
    records.append(dict(loop=idx,diagonal=[a,c],new_face_ids=list(range(len(f)+len(added)-2,len(f)+len(added))),triangles=t.tolist(),metrics=st))
added=np.asarray(added)
dest=out/'diagonal-fill.ply'
write_ply(dest,p,np.vstack([f,added]),np.r_[l,[3]*len(added)],corners)
rp,rf,rl,rc=read_ply(dest)
assert rc==corners and np.array_equal(rp,p) and np.array_equal(rf[:-4],f) and np.array_equal(rf[-4:],added)
assert np.array_equal(rl[:-4],l) and np.all(rl[-4:]==3)
after=topology(rp,rf,rl);before=topology(p,f,l)
assert after['off_box']==0 and after['open_edges']==before['open_edges']-8
assert on_box_edges(rp,rf)==on_box_edges(p,f)
assert not any(after[k] for k in ['nonmanifold_edges','inconsistent_edges','extra_vertex_fans','irregular_rim_vertices','degenerate_faces'])
native([bin_dir/'fiber_repair_boundary',run/'stages',dest,out/'diagonal-fill-full'],out/'diagonal-fill-full.log')
with (out/'diagonal-fill-full_pairs.csv').open() as fp:after['intersections']=len(list(csv.DictReader(fp)))
assert after['intersections']==0
with SideField(cfg,2) as field:
    stats=audit(field,rp,rf[-4:],[],'diagonal-final-sites')
    assert passes_except_angle(stats)
result=dict(source=str(src),output=str(dest),before=before,after=after,normal_cutoff_waived_for_new_faces_only=85,
            old_faces_and_vertices_exact=True,identical_on_box_edges=True,new_vertices=0,
            loops=records,combined_quality=stats)
(out/'diagonal-fill.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2),flush=True)
