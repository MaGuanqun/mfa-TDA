from pathlib import Path
from hashlib import sha256
import json,os
import numpy as np
from scipy.spatial import cKDTree
from join_isabel_refinements import read_ply,write_ply
from refine_coordnet_sides import settings,SideField,samples
out = Path(os.environ['GS_RUN']).resolve()
run = out
source = out / 'diagonal-fill.ply'
cfg=settings(run)
workers=int(os.environ.get('SLURM_CPUS_PER_TASK','4'))
def dump(name,data):
    (out/name).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
def find_diagonals(p,f,l,required=True):
    a,g,t,_=read_ply(source)
    targets=a[g[-4:]]
    dist,idx=cKDTree(p).query(targets.reshape(-1,3))
    lookup={int(v) for v in idx[dist==0]}
    rows=np.flatnonzero(np.isin(f,list(lookup)).all(1)&(l==3))
    matches=[]
    for pts in targets:
        found=[int(i) for i in rows if any(np.array_equal(np.roll(p[f[i]],k,axis=0),pts) for k in range(3))]
        if required and len(found)!=1:raise RuntimeError('Required diagonal face missing or repeated: '+str(found))
        matches+=found
    return np.array(matches,int)
def face_metrics(field,p,f,l):
    cos=np.ones((len(f),7));success=np.ones((len(f),7),bool);distance=np.zeros((len(f),7))
    for label in np.unique(l):
        grouped=np.flatnonzero(l==label)
        for ids in np.array_split(grouped,max(1,int(np.ceil(len(grouped)/10000)))):
            tri=p[f[ids]];sites=samples(tri)
            x,inv=np.unique(sites.reshape(-1,3),axis=0,return_inverse=True)
            inv=inv.reshape(-1,7)
            val,j=field.derivatives(x)
            if label<=3:
                k=int(label)-1
                gv=-j[:,k];gv=gv/np.maximum(np.linalg.norm(gv,axis=1)[:,None],1e-300)
                normal=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
                normal=normal/np.maximum(np.linalg.norm(normal,axis=1)[:,None],1e-300)
                cos[ids]=np.einsum('ij,ikj->ik',normal,gv[inv])
                fitted,ok=field.project(x,np.full(len(x),k),val,j,cfg['spatial'],cfg['step'],follow_wall=True)
            else:
                plane=(int(label)-4)//2
                bound=(cfg['box_min'],cfg['box_max'])[(int(label)-4)%2][plane]
                assert (tri[:,:,plane]==bound).all()
                ok=np.ones(len(x),bool);fitted=x.copy()
                need=val.min(1)<-cfg['solve']
                if need.any():fitted[need],ok[need]=field.project(x[need],val[need].argmin(1),val[need],j[need],cfg['spatial'],cfg['step'],follow_wall=True)
            success[ids]=ok[inv]
            distance[ids]=np.where(ok,np.linalg.norm(fitted-x,axis=1),0)[inv]
    return cos,success,distance
def recheck_failures(p,f,l,ok,dist,name):
    import subprocess
    ids,k=np.where(~ok)
    if not len(ids):return
    sites=samples(p[f[ids]])[np.arange(len(k)),k]
    inp=out/(name+'-samples.txt');prefix=out/(name+'-replay')
    np.savetxt(inp,np.column_stack([l[ids],sites]),fmt=['%d','%.17g','%.17g','%.17g'])
    proc=subprocess.run(['build/src/fiber_surface/fiber_grid_recovery','project-samples',str(run/'stages'),str(inp),str(prefix)])
    if proc.returncode not in (0,2):raise RuntimeError(proc.returncode)
    data=np.genfromtxt(str(prefix)+'.csv',delimiter=',',names=True,ndmin=1)
    assert len(data)==len(ids)
    ok[ids,k]=data['success'].astype(bool)
    dist[ids,k]=np.where(ok[ids,k],data['distance'],0)
