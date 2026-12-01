import json
import numpy as np
from workflow import SideField, cfg, dump, face_metrics, find_diagonals, out, read_ply, recheck_failures, workers
p,f,l,c=read_ply(out/'boundary.ply')
protected=find_diagonals(p,f,l)
with SideField(cfg,workers) as field:
    cos,ok,dist=face_metrics(field,p,f,l)
    recheck_failures(p,f,l,ok,dist,'surface-final')
worst=np.degrees(np.arccos(np.clip(cos.min(1),-1,1)))
summary={}
for name,mask in [('all_sides',l<=3),('sides_except_four_diagonals',(l<=3)&~np.isin(np.arange(len(f)),protected)),('four_diagonals',np.isin(np.arange(len(f)),protected)),('caps',l>=4)]:
    summary[name]=dict(faces=int(mask.sum()),sites=int(ok[mask].size),failed_projections=int((~ok[mask]).sum()),max_successful_projection=float(dist[mask].max()))
    if name!='caps':
        summary[name].update(max_normal_angle=float(worst[mask].max()),faces_above_85=int((worst[mask]>85).sum()),faces_above_90=int((worst[mask]>90).sum()))
summary['four_diagonal_final_face_ids']=protected.tolist()
summary['failed_face_ids']=np.flatnonzero(~ok.all(1)).tolist()
summary['faces_above_85_ids']=np.flatnonzero(worst>85).tolist()
dump('face-sites.json',summary);print(json.dumps(summary,indent=2))
