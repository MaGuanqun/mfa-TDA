"""Constrained tetrahedralization and verification of the final Gray–Scott PLC."""
import hashlib
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from join_isabel_refinements import read_ply

surface, out = map(Path, sys.argv[1:3])
assert hashlib.sha256(surface.read_bytes()).hexdigest() == json.loads((out/'summary.json').read_text())['sha256']
xyz, faces, labels, _ = read_ply(surface)
idx = np.load(out/'shell-index.npy')
shells = json.loads((out/'shells.json').read_text())
members = [np.flatnonzero(idx == shell['id']) for shell in shells]
parts = out/'tetgen'
parts.mkdir(exist_ok=True)

def winding(tris, x):
    a,b,c=(tris-x).transpose(1,0,2)
    la,lb,lc=(np.linalg.norm(v,axis=1) for v in (a,b,c))
    triple=np.einsum('ij,ij->i',a,np.cross(b,c))
    dot=lambda a,b: np.einsum('ij,ij->i',a,b)
    return np.arctan2(triple,la*lb*lc+dot(a,b)*lc+dot(b,c)*la+dot(c,a)*lb).sum()/(2*np.pi)

def topology():
    parents=[]
    seeds=[]
    for i,s in enumerate(shells):
        tri=xyz[faces[members[i]]]
        normals=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
        twice_area=np.linalg.norm(normals,axis=1)
        k=np.argmax(twice_area)
        center=tri[k].mean(axis=0)
        inward=-np.sign(s['volume'])*normals[k]/twice_area[k]
        seed=center+inward*min(np.sqrt(twice_area[k])*1e-4,1e-6)
        assert abs(abs(winding(tri,seed))-1)<1e-5,(i,seed)
        seeds.append(seed.tolist())
        candidates=[j for j,t in enumerate(shells)
                    if abs(t['volume'])>abs(s['volume']) and
                    np.all(np.asarray(t['lo'])<=np.asarray(s['lo'])+1e-12) and
                    np.all(np.asarray(t['hi'])>=np.asarray(s['hi'])-1e-12)]
        parents.append(next((j for j in sorted(candidates,key=lambda j:abs(shells[j]['volume']))
                             if abs(winding(xyz[faces[members[j]]],center))>0.5),None))
    def depth(i):
        return 0 if parents[i] is None else depth(parents[i])+1
    depths=[depth(i) for i in range(len(shells))]
    regions={i:[j for j,p in enumerate(parents) if p==i]
             for i,d in enumerate(depths) if d%2==0}
    for i,holes in regions.items():
        for h in holes:
            for j,p in enumerate(parents):
                if p==h:
                    assert abs(winding(xyz[faces[members[j]]],seeds[h]))<0.5
    meta=dict(parents=parents,depths=depths,hole_seeds={h:seeds[h] for hs in regions.values() for h in hs},
              orientation_disagreements=[i for i,d in enumerate(depths) if (shells[i]['volume']<0)!=(d%2!=0)])
    (out/'containment.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('Material regions',len(regions),'cavities',sum(map(len,regions.values())),
          'orientation disagreements',meta['orientation_disagreements'],flush=True)
    return regions,seeds

def read_table(path,count):
    with path.open() as f:
        header=next(f).split()
        data=np.loadtxt(f,ndmin=2,max_rows=int(header[0]),usecols=range(count))
    assert len(data)==int(header[0])
    return data

def volume6(points,tets):
    v=points[tets]
    return np.einsum('ij,ij->i',v[:,1]-v[:,0],np.cross(v[:,2]-v[:,0],v[:,3]-v[:,0]))

def key_rows(a):
    b=np.ascontiguousarray(np.sort(a,axis=1).astype('i4'))
    return b.view('V12').ravel()

def validate(i, holes, indices, verts, local, pts, tets, marker_faces):
    assert np.isfinite(pts).all() and tets.min()>=0 and tets.max()<len(pts)
    assert len(np.unique(tets))==len(pts)
    assert np.array_equal(pts[:len(verts)],xyz[verts]), 'TetGen moved a boundary vertex'
    signed=volume6(pts,tets)
    reverse=signed<0
    tets[reverse,:2]=tets[reverse,:2][:,::-1]
    assert np.isfinite(signed).all() and np.abs(signed).min()>0
    # Ascending triples plus permutation parity check the orientation on both uses.
    fs=tets[:,[[1,2,3],[0,3,2],[0,1,3],[0,2,1]]].reshape(-1,3)
    parity=(fs[:,0]>fs[:,1])^(fs[:,0]>fs[:,2])^(fs[:,1]>fs[:,2])
    keys=key_rows(fs)
    order=np.argsort(keys)
    keys=keys[order]
    starts=np.r_[0,1+np.flatnonzero(keys[1:]!=keys[:-1])]
    counts=np.diff(np.r_[starts,len(keys)])
    assert counts.max()<=2
    inner=starts[counts==2]
    assert np.all(parity[order[inner]]!=parity[order[inner+1]])
    border=order[starts[counts==1]]
    expected=marker_faces[:,1:4].astype('i4')
    facet_id=marker_faces[:,4].astype('i4')-1
    assert np.all(np.isin(facet_id,indices))
    assert np.array_equal(np.sort(key_rows(expected)),keys[starts[counts==1]]), 'Unexpected exterior face'
    pos=np.searchsorted(indices,facet_id)
    original=xyz[faces[facet_id]]
    realized=pts[expected]
    e1=original[:,1]-original[:,0];e2=original[:,2]-original[:,0]
    normal=np.cross(e1,e2);double_area=np.linalg.norm(normal,axis=1)
    normal/=double_area[:,None]
    diff=realized-original[:,0,None,:]
    plane=np.abs(np.einsum('nki,ni->nk',diff,normal))
    assert plane.max()<1e-10
    def coords(v):
        return np.einsum('nki,ni->nk',v,normal)/double_area[:,None]
    u=coords(np.cross(diff,e2[:,None,:])); v=coords(np.cross(e1[:,None,:],diff))
    assert min(u.min(),v.min(),(1-u-v).min())> -1e-5,'Facet escaped source triangle'
    area=np.linalg.norm(np.cross(realized[:,1]-realized[:,0],realized[:,2]-realized[:,0]),axis=1)
    area_sum=np.bincount(pos,weights=area,minlength=len(indices))
    orig=xyz[faces[indices]]
    orig_area=np.linalg.norm(np.cross(orig[:,1]-orig[:,0],orig[:,2]-orig[:,0]),axis=1)
    assert np.all(area_sum>0) and np.allclose(area_sum,orig_area,rtol=1e-6,atol=1e-19),'Incomplete facet coverage'
    # Validate normals of the actual outward-oriented exterior faces against material parity.
    order2=np.argsort(key_rows(expected))
    geom=pts[fs[border]]
    actual_n=np.cross(geom[:,1]-geom[:,0],geom[:,2]-geom[:,0])
    src_sign=np.array([np.sign(s['volume'])*(1 if j==i else -1) for j,s in enumerate(shells)])
    assert np.all(np.einsum('ij,ij->i',actual_n,normal[order2])*src_sign[idx[facet_id[order2]]]>0)
    tet_volume=float(np.abs(signed).sum()/6)
    expected_volume=abs(shells[i]['volume'])-sum(abs(shells[j]['volume']) for j in holes)
    assert np.isclose(tet_volume,expected_volume,rtol=1e-9,atol=1e-15),(i,tet_volume,expected_volume)
    return dict(volume=tet_volume,expected_volume=expected_volume,min_cell_volume=float(abs(signed).min()/6),
                max_cell_volume=float(abs(signed).max()/6),points=len(pts),tetrahedra=len(tets),exterior_faces=len(border),
                original_faces=len(indices),exact_boundary_faces=bool(len(border)==len(local) and
                np.array_equal(np.sort(key_rows(local)),np.sort(key_rows(expected)))),max_facet_plane_error=float(plane.max()))

def fill(item):
    i,holes=item
    dest=parts/f'region-{i:02d}'
    dest.mkdir(exist_ok=True)
    if (dest/'checked.json').exists():
        return
    indices=np.sort(np.concatenate([members[s] for s in [i]+holes]))
    verts,local=np.unique(faces[indices],return_inverse=True)
    local=local.reshape(-1,3)
    with (dest/'region.poly').open('w') as f:
        f.write(f'{len(verts)} 3 0 0\n')
        np.savetxt(f,np.column_stack([np.arange(len(verts)),xyz[verts]]),fmt='%d %.17g %.17g %.17g')
        f.write(f'{len(local)} 1\n')
        np.savetxt(f,np.column_stack([indices+1,local]),fmt='1 0 %d\n3 %d %d %d')
        f.write(f'{len(holes)}\n')
        for h in holes:
            f.write(f'{h} '+' '.join(format(v,'.17g') for v in seeds[h])+'\n')
        f.write('0\n')
    for j,flags in enumerate(['-pYMQzT1e-12','-pMQzT1e-13','-pMQzT1e-15']):
        with (dest/f'tetgen-{j}.log').open('w') as log:
            proc=subprocess.run(['tetgen',flags,'region.poly'],cwd=dest,stdout=log,stderr=subprocess.STDOUT)
        ele=dest/'region.1.ele'
        if proc.returncode!=0 or not ele.exists():
            print('TetGen retry',i,flags,proc.returncode,flush=True)
            continue
        nt=read_table(dest/'region.1.node',4)
        assert np.array_equal(nt[:,0],np.arange(len(nt)))
        pts=np.ascontiguousarray(nt[:,1:])
        tets=read_table(ele,5)[:,1:].astype('i4')
        marks=read_table(dest/'region.1.face',5)
        stats=validate(i,holes,indices,verts,local,pts,tets,marks)
        stats.update(region=i,holes=holes,flags=flags)
        np.savez(dest/'cells.npz',points=pts,tets=tets)
        (dest/'checked.json').write_text(json.dumps(stats,indent=2)+'\n')
        print('Verified region',i,len(tets),'tets',flush=True)
        return
    raise RuntimeError(f'TetGen failed for region {i}, see {dest}')

if __name__=='__main__':
    regions,seeds=topology()
    with ThreadPoolExecutor(max_workers=min(12,int(os.environ['SLURM_CPUS_PER_TASK']))) as pool:
        list(pool.map(fill, sorted(regions.items(),key=lambda item:-shells[item[0]]['triangles'])))
