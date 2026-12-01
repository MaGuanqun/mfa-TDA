import json,sys
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from join_isabel_refinements import read_ply

def get_shells(p,f):
    a=f.ravel();b=np.roll(f,-1,axis=1).ravel()
    g=coo_matrix((np.ones(len(a),np.uint8),(a,b)),shape=(len(p),len(p)))
    n,ids=connected_components(g,directed=False)
    index=ids[f[:,0]]
    assert np.all(ids[f]==index[:,None])
    shells=[]
    for i in np.unique(index):
        faces=np.flatnonzero(index==i)
        verts=np.unique(f[faces]);center=p[verts].mean(0)
        a,b,c=(p[f[faces]]-center).transpose(1,0,2)
        vol=float(np.einsum('ij,ij->i',a,np.cross(b,c)).sum()/6.)
        shells.append(dict(id=int(i),triangles=len(faces),vertices=len(verts),volume=vol,
                           lo=p[verts].min(0).tolist(),hi=p[verts].max(0).tolist()))
    return index,shells

if __name__=='__main__':
    path,out=map(Path,sys.argv[1:])
    p,f,l,_=read_ply(path); index,shells=get_shells(p,f)
    np.save(out/'shell-index.npy',index)
    (out/'shells.json').write_text(json.dumps(shells,indent=2)+'\n')
    print('shells',len(shells),'negative',sum(s['volume']<0 for s in shells),
          'signed volume',sum(s['volume'] for s in shells),'largest shell',max(s['triangles'] for s in shells),flush=True)
