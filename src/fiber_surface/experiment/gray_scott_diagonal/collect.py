import json
import numpy as np
from workflow import cfg, digest, dump, find_diagonals, out, read_ply, source
import re,csv
def read(name):return json.loads((out/name).read_text())
mesh=out/'boundary.ply'
p,f,l,_=read_ply(mesh)
a=read('audit.json');vol=read('volume-validation.json');vsites=read('face-sites.json');cov=read('coverage.json');grid=read('grid-membership.json');raw=read('source-grid.json')
top={k:int(v) for k,v in re.findall(r'(\w+)=(-?\d+)',a['topology'])}
assert top and not any(v for k,v in top.items() if k!='Euler') and a['intersections_checked']
assert a['vertices']==len(p) and a['triangles']==len(f)==vol['exterior_faces']==vol['source_faces']
assert vol['min_cell_volume']>0 and vol['all_exterior_triangles_unchanged'] and not read('containment.json')['orientation_disagreements']
assert a['samples']==20000 and not a['failed_projections']
assert set(find_diagonals(p,f,l))==set(vsites['four_diagonal_final_face_ids'])
assert vsites['caps']['failed_projections']==0 and vsites['all_sides']['failed_projections']==0
assert vsites['sides_except_four_diagonals']['faces_above_85']==0 and vsites['four_diagonals']['faces_above_85']==4
assert all(v['triangles']>0 and v['mismatches_beyond_h']==0 for v in cov.values())
assert read('summary.json')['sha256']==digest(mesh)
recovery=(out/'contacts.log').read_text()
m=re.search(r'Retained native triangles (\d+) of (\d+) recovered triangles (\d+) donor components (\d+)',recovery)
assert m
retained,native,fitted,components=map(int,m.groups())
patch_counts={key:int((l==i).sum()) for i,key in enumerate(['AB','BC','CA','xmin','xmax','ymin','ymax','tmin','tmax'],1)}
files={n:dict(bytes=(out/n).stat().st_size,sha256=digest(out/n)) for n in ['boundary.ply','fiber_surface.vtk','fiber_volume.vtk']}
assert files['fiber_volume.vtk']['sha256']==vol['sha256']
summary=dict(dataset='Gray–Scott Bubbles',frames=[2,65],range_triangle_concentrations=[[.32,.35],[.57,.13],[.32,.56]],
            space_time_domain=[[-1,1],[-1,1],[0,1]],march_h=.01,local_front_step=.005,starting_mesh=str(source),
            starting_mesh_sha256=digest(source),model_digests=cfg['model_digests'],files=files,
            repair=dict(input_side_triangles=native,retained_at_contact_repair=retained,removed_at_contact_repair=native-retained,
                        field_fitted_side_faces_at_contact_repair=fitted,field_fitted_components=components,rim_chord_tolerance=.00001,
                        exact_original_diagonal_faces_in_final_mesh=vsites['four_diagonal_final_face_ids'],angle_waiver_degrees=85),
            surface=dict(vertices=len(p),triangles=len(f),patch_counts=patch_counts,side_triangles=int((l<=3).sum()),cap_triangles=int((l>3).sum()),
                         topology=top,area_of_side_patches=a['side_area'],max_vertex_range_residual=a['max_vertex_range_residual'],
                         max_vertex_overshoot=a['max_vertex_overshoot'],sampled_projection_count=a['samples'],failed_sampled_projections=a['failed_projections'],
                         d95=a['projection_p95'],sample_max_projection=a['projection_max'],normal_degrees_p95=a['normal_degrees_p95'],all_face_sites=vsites),
            cap_coverage=dict(spacing=.0025,**{k:sum(v[k] for v in cov.values()) for k in ['samples','selected','false_positive','false_negative','mismatches_beyond_h']},
                              farthest_disagreement_from_rim=max(v['max_mismatch_distance_to_rim'] for v in cov.values()),by_face=cov),
            volume={k:vol[k] for k in ['tetrahedra','points','material_regions','preserved_cavities','tetrahedral_volume','min_cell_volume','max_cell_volume','box_fraction','all_exterior_triangles_unchanged','exterior_faces']},
            grid_membership=dict(dimensions=[200,200,100],points=4000000,primary_convention='closed mesh including points on box caps',
                                 versus_fitted_field=grid['closed_caps'],stencil_only_for_comparison=grid['stencil'],original_simulation_grid=raw))
dump('metrics.json',summary)
row=dict(model='Gray-Scott Bubbles INR',h=.01,local_step=.005,triangles=len(f),open_edges=top['boundary_edges'],
         nonmanifold_vertices=top['nonmanifold_vertices'],intersecting_pairs=top['intersections'],
         max_vertex_range_residual=a['max_vertex_range_residual'],max_vertex_overshoot=a['max_vertex_overshoot'],d95=a['projection_p95'],
         iou_fitted_200x200x100=grid['closed_caps']['iou'],iou_source_128x128x64=raw['mesh_vs_source']['iou'],
         tetrahedra=vol['tetrahedra'],volume=vol['tetrahedral_volume'])
with (out/'metrics.csv').open('w') as fp:
    wr=csv.DictWriter(fp,fieldnames=list(row));wr.writeheader();wr.writerow(row)
print(json.dumps(row,indent=2))
