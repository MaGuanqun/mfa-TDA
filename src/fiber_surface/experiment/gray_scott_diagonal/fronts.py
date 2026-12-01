from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from repair_coordnet_caps import rim
from join_isabel_refinements import read_ply, write_ply
from refine_coordnet_sides import SideField, settings, samples

from workflow import out as root, run, cfg
source = root / 'guarded-sides.ply'
h=cfg['step']
lo,hi=np.array(cfg['box_min']),np.array(cfg['box_max'])
walls=np.stack([lo,hi],axis=1).ravel()
def wallmask(p):
    return abs(p[:,np.arange(6)//2]-walls)<=1e-10
def open_edges(p,f):
    e=rim(f,len(p))
    on=wallmask(p)
    return e,e[~(on[e[:,0]] & on[e[:,1]]).any(1)]

def fronts(p,f,off):
    ids,inv=np.unique(off,return_inverse=True)
    u,v=inv.reshape(-1,2).T
    _,group=connected_components(coo_matrix((np.ones(len(u)),(u,v)),shape=(len(ids),)*2),directed=False)
    chains=[]; loops=[]
    for g in np.unique(group):
        vs=ids[g==group]; e=off[np.isin(off[:,0],vs)]
        if len(vs)==3 and len(e)==2:
            a,=set(e[:,0])-set(e[:,1])
            b=e[e[:,0]==a,1].item()
            c=e[e[:,0]==b,1].item()
            plane,=np.flatnonzero(wallmask(p[[a]])[0]&wallmask(p[[c]])[0])
            chains.append(tuple(map(int,(a,b,c,plane))))
        else:
            loops.append(vs)
    return chains,loops
