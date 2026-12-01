"""Count edge incidences and connected triangle fans."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from fronts import wallmask
def topology(p,f,labels):
    half=np.stack((f,np.roll(f,-1,axis=1)),axis=2).reshape(-1,2)
    corner=np.arange(3*len(f))
    following=3*(corner//3)+(corner%3+1)%3
    key=np.min(half,1).astype('i8')*len(p)+np.max(half,1)
    order=np.argsort(key);_,first,n=np.unique(key[order],return_index=True,return_counts=True)
    singles=half[order[first[n==1]]]
    pair=first[n==2];e,g=order[pair],order[pair+1]
    forward=half[e,0]==half[g,0]
    u=np.r_[e,following[e]]
    v=np.r_[np.where(forward,g,following[g]),np.where(forward,following[g],g)]
    m=3*len(f)
    num_fans,_=connected_components(coo_matrix((np.ones(len(u),dtype='i1'),(u,v)),shape=(m,m)),directed=False)
    used=np.unique(f)
    degree=np.bincount(singles.ravel(),minlength=len(p))
    on=wallmask(p)
    tri=p[f]
    ab,ac=tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]
    degenerate=np.linalg.norm(np.cross(ab,ac),axis=1)<=1e-10*np.maximum(np.linalg.norm(ab,axis=1),np.linalg.norm(ac,axis=1))
    return dict(triangles=len(f),open_edges=len(singles),off_box=int((~(on[singles[:,0]]&on[singles[:,1]]).any(1)).sum()),
                nonmanifold_edges=int((n>2).sum()),inconsistent_edges=int(forward.sum()),extra_vertex_fans=int(num_fans-len(used)),
                irregular_rim_vertices=int(((degree!=0)&(degree!=2)).sum()),degenerate_faces=int(degenerate.sum()),
                cap_triangles_by_face=np.bincount(labels,minlength=10)[4:10].tolist())
