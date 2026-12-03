"""Fit eligible open-edge tips to the wall within h, then check their local triangles."""
from pathlib import Path
import csv
import subprocess
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from join_isabel_refinements import rim
from workflow import cfg, out, run, read_ply, write_ply

baseline = out / 'rim.ply'
h = cfg['step']
bounds = np.stack([cfg['box_min'], cfg['box_max']], axis=1).ravel()
names = ['xmin', 'xmax', 'ymin', 'ymax', 'tmin', 'tmax']
def offsets(p):
    return abs(p[:,np.arange(6)//2]-bounds)

def box_edges(p,edges):
    on = offsets(p) <= h*1e-8
    return (on[edges[:,0]] & on[edges[:,1]]).any(1)

def inventory():
    p, f, labels, corners = read_ply(baseline)
    assert h==.01 and not any(corners)
    edges = rim(f,len(p))
    off = edges[~box_edges(p,edges)]
    assert len(off)>0
    ids,local = np.unique(off,return_inverse=True)
    u,v=local.reshape(-1,2).T
    _,groups=connected_components(coo_matrix((np.ones(len(u)),(u,v)),shape=(len(ids),)*2),directed=False)
    return p,f,labels,corners,edges,off,[ids[groups==g] for g in np.unique(groups)]

from cap_field import Query
from refine_coordnet_sides import samples

bin_dir = Path('build/src/fiber_surface').resolve()
config = cfg
eps = h*1e-8

def execute(args, dest, allowed=(0,)):
    with (out/(dest+'.log')).open('w') as log:
        proc = subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
    if proc.returncode not in allowed:
        raise RuntimeError(f'{dest} exited {proc.returncode}')
    return proc.returncode

def project(records, name):
    path=out/(name+'.txt')
    np.savetxt(path, records, fmt=['%d','%.17g','%.17g','%.17g'])
    execute([bin_dir/'fiber_grid_recovery','project-samples',run/'stages',path,out/name],name,(0,2))
    return np.genfromtxt(out/(name+'.csv'), delimiter=',', names=True, ndmin=1)

def intersections(path, name):
    execute([bin_dir/'fiber_repair_boundary',run/'stages',path,out/name],name)
    with (out/(name+'_pairs.csv')).open() as s:
        return [(int(row['face_a']),int(row['face_b'])) for row in csv.DictReader(s)]

p,f,labels,corners,edges,off,groups=inventory()
candidates=[]
loops=[]
for group,vs in enumerate(groups):
    e=off[np.isin(off[:,0],vs)]
    if len(e)!=2:
        assert len(e)==4 and (offsets(p[vs]).min(1)>h).all()
        loops.append({'group':group,'edges':len(e),'nearest_plane_distance':float(offsets(p[vs]).min())})
        continue
    v=int(np.unique(e,return_counts=True)[0][np.unique(e,return_counts=True)[1]==2].item())
    ends=vs[vs!=v]
    touches=offsets(p[ends])<=eps
    common=np.flatnonzero(touches.all(0))
    nearest=int(offsets(p[[v]])[0].argmin())
    wall=common if len(common) else np.flatnonzero(touches.any(0))
    assert nearest in wall
    rows=np.flatnonzero((f==v).any(1))
    side=int(np.unique(labels[rows]).item())
    assert 1 <= side <= 3
    candidates.append(dict(group=group,tip=v,ends=ends.tolist(),patch=side,rows=rows,
                           nearest=nearest,wall=wall,depth=float(offsets(p[[v]])[0,nearest])))

local_rows=np.unique(np.concatenate([c['rows'] for c in candidates]))
assert len(local_rows)==sum(len(c['rows']) for c in candidates)

def assess(q, query, name):
    tri=q[f[local_rows]]
    pts=samples(tri)
    global_side=labels[local_rows].astype(int)
    side=global_side-1
    phi,jac=query.derivatives(pts.reshape(-1,3))
    g=-jac[np.arange(len(phi)),np.repeat(side,7)].reshape(-1,7,3)
    normal=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    size=np.linalg.norm(normal,axis=1)
    grad_len=np.linalg.norm(g,axis=2)
    cos=np.einsum('ij,ikj->ik',normal,g)/np.maximum(size[:,None]*grad_len,1e-300)
    angles=np.degrees(np.arccos(np.clip(cos,-1,1)))
    lengths=np.linalg.norm(tri-np.roll(tri,1,axis=1),axis=2).max(1)
    degenerate=size<=eps*lengths
    origin_tri=p[f[local_rows]]
    n0=np.cross(origin_tri[:,1]-origin_tri[:,0],origin_tri[:,2]-origin_tri[:,0])
    flipped=(normal*n0).sum(1)<=0
    records=np.column_stack([np.repeat(global_side,7),pts.reshape(-1,3)])
    proj=project(records,name+'-sites')['success'].reshape(-1,7)
    tips=np.array([c['tip'] for c in candidates])
    z=query.field.batch(q[tips])
    a=query.triangle[np.array([c['patch'] for c in candidates])-1]
    b=query.triangle[np.array([c['patch'] for c in candidates])%3]
    t=np.einsum('ij,ij->i',z-a,b-a)/np.sum((b-a)**2,axis=1)
    residual=np.linalg.norm(z-(a+np.clip(t,0,1)[:,None]*(b-a)),axis=1)
    stats=[]
    for i,c in enumerate(candidates):
        sel=np.isin(local_rows,c['rows'])
        unit=dict(group=c['group'],tip=c['tip'],patch=c['patch'],nearest_face=names[c['nearest']],
                  end_faces=[names[j] for j in c['wall']],depth=c['depth'],
                  move=float(np.linalg.norm(q[c['tip']]-p[c['tip']])),vertex_residual=float(residual[i]),
                  max_angle=float(angles[sel].max()),faces_over_angle=int((angles[sel].max(1)>config['angle']).sum()),
                  faces_reversed_to_field=int((angles[sel].max(1)>90).sum()),faces_reversed_to_original=int(flipped[sel].sum()),
                  degenerate=int(degenerate[sel].sum()),projection_failures=int((proj[sel]==0).sum()),
                  over_length=int((lengths[sel]>2*h+eps).sum()),faces=len(c['rows']))
        stats.append(unit)
    return stats

def save_mesh(name,q):
    dest=out/(name+'.ply')
    write_ply(dest,q,f,labels,corners)
    return dest

with Query(config,2) as field:
    corner = p.copy()
    for candidate in candidates:
        for plane in candidate['wall']:
            corner[candidate['tip'], plane//2] = bounds[plane]
    # At a corner shared by two different box faces, hold both face coordinates.
    tips=[c['tip'] for c in candidates]
    native=project(np.column_stack([[c['patch'] for c in candidates],corner[tips]]),'on-face-fit')
    fitted=p.copy()
    for c,row in zip(candidates,native):
        v=c['tip']
        x=np.array([row['corrected_x'],row['corrected_y'],row['corrected_z']])
        if row['success'] and np.linalg.norm(x-p[v])<=h:
            for plane in c['wall']:
                assert x[plane//2]==bounds[plane]
            fitted[v]=x
    fit_stats=assess(fitted,field,'fitted')
    # First keep moves meeting the run's range solve, face normal, local edge length
    # and seven-site projection tests. Check the entire mesh for intersections.
    guarded=p.copy()
    for c,s in zip(candidates,fit_stats):
        if (s['move'] and s['vertex_residual']<=config['solve']*1.01 and
            not any(s[k] for k in ('degenerate','faces_over_angle','projection_failures','over_length'))):
            guarded[c['tip']]=fitted[c['tip']]
    checked_path=save_mesh('guarded',guarded)
    pairs=intersections(checked_path,'guarded-initial')
    rejected=set()
    if pairs:
        hit={x for pair in pairs for x in pair}
        for c in candidates:
            if hit.intersection(c['rows']) and (guarded[c['tip']]!=p[c['tip']]).any():
                guarded[c['tip']]=p[c['tip']]
                rejected.add(c['group'])
        checked_path=save_mesh('guarded',guarded)
    pairs=intersections(checked_path,'guarded')
    assert not pairs

    sides = labels <= 3
    write_ply(out/'guarded-sides.ply', guarded, f[sides], labels[sides], corners)
