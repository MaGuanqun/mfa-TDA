"""Advance open fronts to the wall, then optionally reconstruct one neighboring triangle ring."""
from pathlib import Path
import csv, json, sys, subprocess
import numpy as np
from scipy.spatial import Delaunay, QhullError, cKDTree
from matplotlib.path import Path as Polygon
from fronts import root,run,source,cfg,h,lo,hi,walls,wallmask,open_edges,fronts
from repair_coordnet_caps import rim
from refine_coordnet_sides import SideField, samples
from join_isabel_refinements import read_ply,write_ply

class Refused(Exception):
    pass

def require(test,why):
    if not test: raise Refused(why)

def unit(x):
    norm=np.linalg.norm(x)
    require(norm>1e-12,'singular chart direction')
    return x/norm

class Chart:
    # Hold the distance to the wall constant on each Newton correction. The
    # other chart coordinate parameterizes the contour along the box face.
    def __init__(self,field,center,side,plane):
        self.field,self.center,self.side,self.plane=field,center,side,plane
        self.axis=plane//2
        _,jac=field.derivatives(center[None,:])
        g=-jac[0,side].copy()
        g[self.axis]=0
        self.lift=unit(g)
        depth=np.eye(3)[self.axis]*(1 if plane%2==0 else -1)
        self.basis=np.stack([np.cross(depth,self.lift),depth])
    def xy(self,p):
        return (p-self.center)@self.basis.T
    def roots(self,seed):
        x=seed.copy()
        for _ in range(30):
            require(np.all((x>=lo)&(x<=hi)),'projection left domain')
            phi,j=self.field.derivatives(x)
            r=phi[:,self.side]
            mask=abs(r)>3e-11
            if not mask.any():
                require(phi.min()>=-1e-10,'outside finite range edge')
                return x
            slopes=j[mask,self.side]@self.lift
            require((abs(slopes)>1e-10).all(),'singular slice')
            x[mask]-=(r[mask]/slopes)[:,None]*self.lift
            require(np.linalg.norm(x-seed,axis=1).max()<=h,'correction over h')
        raise Refused('Newton did not converge')
    def path(self,a,c,step,min_segments=1):
        # Phase is fixed in the local chart. Check physical spacing after projection.
        n=max(min_segments,int(np.ceil(np.linalg.norm(a-c)/step)))
        for _ in range(6):
            s=np.linspace(0,1,n+1)[1:-1,None]
            x=np.vstack([a,self.roots(a+s*(c-a)) if len(s) else np.empty((0,3)),c])
            lengths=np.linalg.norm(np.diff(x,axis=0),axis=1)
            if lengths.max()<=step*(1+1e-8):
                return x
            n=max(n+1,int(np.ceil(n*lengths.max()/step)))
        raise Refused('advance spacing')

def angles(tri):
    length=np.linalg.norm(np.roll(tri,-1,axis=1)-tri,axis=2)
    normals=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    area=np.linalg.norm(normals,axis=1)
    corner=[]
    for i in range(3):
        u=tri[:,(i+1)%3]-tri[:,i]
        v=tri[:,(i+2)%3]-tri[:,i]
        corner.append(np.degrees(np.arctan2(area,np.einsum('ij,ij->i',u,v))))
    return length,normals,area,np.min(corner,axis=0)

def quality(field,q,g,side):
    tri=q[g]
    lengths,norm,area,minor=angles(tri)
    require((area>h*1e-8*lengths.max(1)).all(),'degenerate')
    require(lengths.max()<=2*h+1e-10,'edge longer than 2h')
    require(minor.min()>=.1,'angle below 0.1 deg')
    sites=samples(tri)
    phi,jac=field.derivatives(sites.reshape(-1,3))
    grad=-jac[:,side].reshape(-1,7,3)
    cos=np.einsum('ij,ikj->ik',norm,grad)/(area[:,None]*np.linalg.norm(grad,axis=2))
    worst=float(np.degrees(np.arccos(np.clip(cos.min(),-1,1))))
    require(worst<=cfg['angle'],'field angle over 85 deg')
    phi=phi.reshape(-1,7,3)
    require(abs(phi[:,:3,side]).max()<=1.01e-10 and phi[:,:3].min()>=-1.01e-10,'vertex range residual')
    return dict(min_angle=float(minor.min()),max_normal=worst,max_edge=float(lengths.max()),
                max_vertex_phi=float(abs(phi[:,:3,side]).max()))

def extension(chart,p,a,b,c,step):
    # Preserve both old front edges and grow a strip from their common tip.
    boundary=chart.path(p[a],p[c],step,min_segments=2)
    j=len(boundary)//2
    mid=boundary[j]
    advance=chart.path(p[b],mid,step)
    new=np.vstack([advance[1:-1],boundary[1:-1]])
    first=len(p)
    boxverts=[a]+list(range(first+len(advance)-2,first+len(new)))+[c]
    spine=[b]+list(range(first,first+len(advance)-2))+[boxverts[j]]
    faces=[]
    for v,w in zip(spine[:-2],spine[1:-1]):
        faces.extend([[v,a,w],[c,v,w]])
    # Last fan follows all the newly fitted boundary edges A -> C.
    for u,v in zip(boxverts[:-1],boxverts[1:]):
        faces.append([spine[-2],u,v])
    return new,np.asarray(faces),np.empty(0,int),dict(advance_steps=len(spine)-1,rim_steps=len(boundary)-1)

def local_ring(chart,p,f,all_open,a,b,c,step):
    rows=np.flatnonzero(np.isin(f,(a,b,c)).any(1))
    edges=rim(f[rows],len(p))
    # Interface edges follow the orientation of the removed triangles. Replace
    # only the exterior boundary interval with a newly traced wall contour.
    is_outer=np.array([(int(u),int(v)) in all_open for u,v in edges])
    outer=edges[is_outer]
    require(len(set(outer[:,0])-set(outer[:,1]))==1,'multiple boundary paths')
    start,=set(outer[:,0])-set(outer[:,1])
    end,=set(outer[:,1])-set(outer[:,0])
    require((wallmask(p[[start,end]])[:,chart.plane]).all(),'wall endpoints differ')
    interface=dict(edges[~is_outer])
    path=[end]
    while path[-1] in interface:
        path.append(interface.pop(path[-1]))
    require(not interface and path[-1]==start,'interface is not one path')
    boundary=chart.path(p[start],p[end],step,min_segments=2)
    # Start at B, and add intermediate projected vertices on a path to the
    # near-wall contour. Their distance is bounded by the requested step.
    # Choose the wall point nearest B in the chart, leaving rim endpoints fixed.
    nearest=int(np.argmin(np.linalg.norm(boundary[1:-1]-p[b],axis=1)))+1
    advance=chart.path(p[b],boundary[nearest],step)
    boxpts=boundary[1:-1]
    retained=np.array(path,dtype=int)
    ring3=np.vstack([p[retained],boxpts])
    ring2=chart.xy(ring3)
    area=np.sum(ring2[:,0]*np.roll(ring2[:,1],-1)-ring2[:,1]*np.roll(ring2[:,0],-1))*.5
    require(area>1e-14,'folded chart polygon')
    poly=Polygon(ring2)
    # Keep the original tip as an interior vertex. Vertices closer than a
    # small fraction of the step to an outer edge make unnecessary slivers.
    require(poly.contains_point(chart.xy(p[[b]])[0]),'tip outside chart')
    must3=np.vstack([p[[b]],advance[1:-1]])
    ids=list(retained)+list(range(len(p),len(p)+len(boxpts)))+[b]+list(range(len(p)+len(boxpts),len(p)+len(boxpts)+len(advance)-2))
    x3=np.vstack([ring3,must3])
    x2=chart.xy(x3)
    # Sample new interior vertices on a triangular lattice in the chart. Lift
    # from a nearby old triangle to stay on the local branch.
    seeds=[]
    lower,upper=ring2.min(0),ring2.max(0)
    delta=np.roll(ring2,-1,axis=0)-ring2
    span=np.sum(delta*delta,axis=1)
    require(np.all(span>1e-24),'repeated ring vertex')
    for j,y in enumerate(np.arange(lower[1]+step*np.sqrt(3)/4,upper[1],step*np.sqrt(3)/2)):
        for x in np.arange(lower[0]+step*(.25+.5*(j%2)),upper[0],step):
            uv=np.array([x,y])
            if not poly.contains_point(uv) or np.linalg.norm(x2-uv,axis=1).min()<.45*step: continue
            t=np.clip(np.einsum('ij,ij->i',uv-ring2,delta)/span,0,1)
            if np.linalg.norm(uv-ring2-t[:,None]*delta,axis=1).min()<.35*step: continue
            near=np.argmin(np.linalg.norm(x2-uv,axis=1))
            seeds.append(x3[near]+(uv-x2[near])@chart.basis)
    interior=chart.roots(np.array(seeds)) if seeds else np.empty((0,3))
    new=np.vstack([boxpts,advance[1:-1],interior])
    ids.extend(range(len(p)+len(new)-len(interior),len(p)+len(new)))
    x2=np.vstack([x2,chart.xy(interior)])
    require(len(np.unique(x2.round(14),axis=0))==len(x2),'repeated chart vertex')
    dt=Delaunay(x2)
    cells=dt.simplices[poly.contains_points(x2[dt.simplices].mean(1))]
    # Refuse any shortcut through a concave edge or unused interior sample.
    edge_set={tuple(z) for z in rim(cells,len(x2))}
    expected={(i,(i+1)%len(ring2)) for i in range(len(ring2))}
    require(edge_set==expected and len(np.unique(cells))==len(x2),'triangulation skipped constraint')
    return new,np.asarray(ids)[cells],rows,dict(advance_steps=len(advance)-1,rim_steps=len(boundary)-1)

def native(args,log,valid=(0,)):
    with log.open('w') as fp: proc=subprocess.run(args,stdout=fp,stderr=subprocess.STDOUT)
    if proc.returncode not in valid: raise RuntimeError(f'{log}: {proc.returncode} {log.read_text()[-250:]}')
    return proc.returncode
bin_dir=Path('build/src/fiber_surface').resolve()
def evaluate(new,extra,rows,chart,side):
    require(len(new)>0,'no new vertices')
    require(np.all((new>=lo)&(new<=hi)),'vertex outside domain')
    q=np.vstack([p,new])
    stats=quality(field,q,extra,side)
    # Local broad phase keeps all existing triangles whose bounding boxes
    # overlap the new patch, including other components and range sides.
    low=q[extra].min((0,1))-1e-8; high=q[extra].max((0,1))+1e-8
    near=np.flatnonzero(((lower<=high)&(upper>=low)).all(1))
    near=np.setdiff1d(near,rows)
    labels=np.r_[l[near],np.full(len(extra),side+1)]
    mesh=np.vstack([f[near],extra])
    local=out/'probe.ply';write_ply(local,q,mesh,labels,corners)
    rc=native([bin_dir/'fiber_repair_boundary',run/'stages',local,out/'probe'],out/'probe.log',(0,1))
    require(rc==0,'native incidence/degeneracy')
    with (out/'probe_pairs.csv').open() as fp:
        require(not list(csv.DictReader(fp)),'self-intersection')
    return stats

def build(choices):
    keep=np.ones(len(f),bool); points=[p]; tris=[]; labels=[]; off=0
    for new,extra,rows,meta in choices:
        require(keep[rows].all(),'overlapping edits')
        keep[rows]=False
        tris.append(np.where(extra>=len(p),extra+off,extra))
        labels.append(np.full(len(extra),meta['patch']))
        off+=len(new);points.append(new)
    return np.vstack(points),np.vstack([f[keep],*tris]),np.concatenate([l[keep],*labels]),int(keep.sum())

def summarize(choices,mode):
    q,g,labels,first=build(choices)
    dst=out/(mode+'.ply')
    write_ply(dst,q,g,labels,corners)
    edges,off=open_edges(q,g)
    native([bin_dir/'fiber_repair_boundary',run/'stages',dst,out/mode],out/(mode+'.log'))
    with (out/(mode+'_pairs.csv')).open() as fp: pairs=len(list(csv.DictReader(fp)))
    if pairs: raise ValueError(f'{pairs} global intersections')
    stats=dict(fronts_joined=len(choices),new_vertices=sum(len(i[0]) for i in choices),
               new_faces=len(g)-first,replaced_faces=len(f)-first,side_triangles=len(g),
               off_box=len(off),open_edges=len(edges),intersections=pairs)
    assert len(off)==34-2*len(choices)
    if len(g)>first:
        sites=samples(q[g[first:]])
        rec=np.column_stack([np.repeat(labels[first:],7),sites.reshape(-1,3)])
        prefix=out/(mode+'-sites');path=prefix.with_suffix('.txt')
        np.savetxt(path,rec,fmt=['%d','%.17g','%.17g','%.17g'])
        native([bin_dir/'fiber_grid_recovery','project-samples',run/'stages',path,prefix],out/(mode+'-sites.log'))
        data=np.genfromtxt(prefix.with_suffix('.csv'),names=True,delimiter=',',ndmin=1)
        assert data['success'].all()
        stats.update(sites=len(data),failed_projections=0,max_projection=float(data['distance'].max()))
    return stats

if __name__=='__main__':
    step=h/2; out=root/'fronts';out.mkdir()
    p,f,l,corners=read_ply(source)
    e,off=open_edges(p,f);chains,loops=fronts(p,f,off)
    assert len(chains)==13 and sorted(map(len,loops))==[4,4] and len(off)==34
    ext={tuple(z) for z in e}
    lower,upper=p[f].min(1),p[f].max(1)
    repairs=[]; records=[]
    with SideField(cfg,2) as field:
        for a,b,c,plane in chains:
            side=int(np.unique(l[(f==b).any(1)]).item())-1
            chart=Chart(field,p[b],side,plane)
            result=dict(tip=b,patch=side+1)
            for name in ('extension','ring'):
                try:
                    if name=='extension': new,extra,rows,meta=extension(chart,p,a,b,c,step)
                    else: new,extra,rows,meta=local_ring(chart,p,f,ext,a,b,c,step)
                    quality_stats=evaluate(new,extra,rows,chart,side)
                    meta.update(patch=side+1,**quality_stats)
                    item=new,extra,rows,meta
                    repairs.append(item)
                    result[name]=dict(accepted=True,new_vertices=len(new),new_faces=len(extra),replaced_faces=len(rows),**meta)
                    break
                except (Refused,QhullError) as exc:
                    result[name]=dict(accepted=False,reason=str(exc))
            records.append(result);print(result,flush=True)
    summary = summarize(repairs, 'refined')
    assert summary['fronts_joined'] == 13
    summary.update(step=step, source=str(source), fronts=records)
    (out/'results.json').write_text(json.dumps(summary, indent=2)+'\n')
