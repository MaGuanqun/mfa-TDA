import hashlib
import json
import os
import socket
import sys
from pathlib import Path

import numpy as np
import vtk
from scipy.spatial import cKDTree
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy

def boundary_edge_ids(surface_path, points, tets):
    """Transfer surface EdgeIds to each exterior face in vtkTetra.GetFace order."""
    reader = vtk.vtkPolyDataReader()
    reader.SetFileName(str(surface_path))
    reader.Update()
    surface = reader.GetOutput()
    labels = surface.GetCellData().GetArray("EdgeIds")
    if reader.GetErrorCode() or labels is None:
        raise ValueError(f"Could not read surface EdgeIds from {surface_path}")
    edge_ids = vtk_to_numpy(labels)
    offsets = vtk_to_numpy(surface.GetPolys().GetOffsetsArray())
    if (not np.all(np.diff(offsets) == 3) or edge_ids.shape != (len(offsets) - 1,)
            or edge_ids.dtype.kind not in "iu" or np.any((edge_ids < 0) | (edge_ids > 3))):
        raise ValueError("Expected a triangle surface with one range-edge or cap ID per cell")

    # TetGen reorders vertices. Join the meshes by exact coordinates and unordered triangles.
    surface_points = vtk_to_numpy(surface.GetPoints().GetData())
    _, point_ids = cKDTree(points).query(surface_points)
    np.testing.assert_array_equal(points[point_ids], surface_points)
    triangles = vtk_to_numpy(surface.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    surface_faces = np.sort(point_ids[triangles], axis=1)
    surface_order = np.lexsort(surface_faces.T[::-1])

    tetra = vtk.vtkTetra()
    for vertex in range(4):
        tetra.GetPointIds().SetId(vertex, vertex)
    local_faces = [[tetra.GetFace(face).GetPointId(i) for i in range(3)] for face in range(4)]
    faces = np.sort(tets[:, local_faces].reshape(-1, 3), axis=1)
    unique_faces, first, uses = np.unique(faces, axis=0, return_index=True, return_counts=True)
    if np.any(uses > 2):
        raise ValueError("Nonmanifold tetrahedron face")
    exterior = uses == 1
    np.testing.assert_array_equal(unique_faces[exterior], surface_faces[surface_order])

    face_ids = np.full((len(tets), 4), -1, dtype=np.int32)
    face_ids.ravel()[first[exterior]] = edge_ids[surface_order]
    cell_ids = face_ids.max(axis=1)
    mixed = np.any((face_ids >= 0) & (face_ids != cell_ids[:, None]), axis=1)
    cell_ids[mixed] = -2
    return cell_ids, face_ids


out=Path(sys.argv[1])
tree=json.loads((out/'containment.json').read_text())
sources=[i for i,d in enumerate(tree['depths']) if d%2==0]
points=[]
cells=[]
tags=[]
regions=[]
offset=0
for region_id,i in enumerate(sources,1):
    dest=out/'tetgen'/f'region-{i:02d}'
    record=json.loads((dest/'checked.json').read_text())
    with np.load(dest/'cells.npz') as mesh:
        points.append(mesh['points'])
        cells.append(mesh['tets']+offset)
    tags.append(np.full(len(cells[-1]),region_id,np.int32))
    offset+=len(points[-1])
    record['vtk_region_id']=region_id
    regions.append(record)
xyz=np.concatenate(points)
connectivity=np.concatenate(cells)
region_ids=np.concatenate(tags)
assert len(np.unique(xyz,axis=0))==len(xyz)

grid=vtk.vtkUnstructuredGrid()
vtk_points=vtk.vtkPoints()
vtk_points.SetData(numpy_to_vtk(xyz,deep=True))
grid.SetPoints(vtk_points)
vtk_cells=vtk.vtkCellArray()
vtk_cells.SetData(4,numpy_to_vtkIdTypeArray(connectivity.ravel().astype('i8'),deep=True))
grid.SetCells(vtk.VTK_TETRA,vtk_cells)
ids=numpy_to_vtk(region_ids,deep=True)
ids.SetName('RegionId')
grid.GetCellData().SetScalars(ids)
edge_ids, face_edge_ids = boundary_edge_ids(out / "fiber_surface.vtk", xyz, connectivity)
for name, values in (("EdgeIds", edge_ids), ("FaceEdgeIds", face_edge_ids)):
    array = numpy_to_vtk(values, deep=True)
    array.SetName(name)
    grid.GetCellData().AddArray(array)
path=out/'fiber_volume.vtk'
temporary=path.with_name('writing_volume.vtk')
writer=vtk.vtkUnstructuredGridWriter()
writer.SetFileName(str(temporary))
writer.SetFileTypeToBinary()
writer.SetFileVersion(42)
writer.SetInputData(grid)
assert writer.Write()==1 and writer.GetErrorCode()==0
reader=vtk.vtkUnstructuredGridReader()
reader.SetFileName(str(temporary))
reader.Update()
mesh=reader.GetOutput()
assert reader.GetErrorCode()==0
assert np.array_equal(vtk_to_numpy(mesh.GetPoints().GetData()),xyz)
assert mesh.GetNumberOfCells()==len(connectivity)
assert np.all(vtk_to_numpy(mesh.GetCellTypesArray())==vtk.VTK_TETRA)
assert np.array_equal(vtk_to_numpy(mesh.GetCellData().GetScalars()),region_ids)
for name, expected_ids in (("EdgeIds", edge_ids), ("FaceEdgeIds", face_edge_ids)):
    array = mesh.GetCellData().GetArray(name)
    if array is None:
        raise ValueError(f"Missing volume cell array {name}")
    np.testing.assert_array_equal(vtk_to_numpy(array), expected_ids)
assert np.all(np.diff(vtk_to_numpy(mesh.GetCells().GetOffsetsArray()))==4)
read_cells=vtk_to_numpy(mesh.GetCells().GetConnectivityArray()).reshape(-1,4)
assert np.array_equal(read_cells,connectivity)
# Separate calculation on the reloaded VTK grid via VTK's cell-size filter.
sizes=vtk.vtkCellSizeFilter()
sizes.SetInputData(mesh);sizes.ComputeLengthOff();sizes.ComputeAreaOff()
sizes.ComputeVertexCountOff();sizes.ComputeVolumeOn();sizes.Update()
vol=vtk_to_numpy(sizes.GetOutput().GetCellData().GetArray('Volume'))
assert np.isfinite(vol).all() and vol.min()>0
expected=sum(k['expected_volume'] for k in regions)
assert np.isclose(vol.sum(),expected,rtol=1e-10,atol=1e-15)
loc=vtk.vtkStaticCellLocator()
loc.SetDataSet(mesh);loc.BuildLocator()
def containing_tets(point):
    # vtkTetra's default FindCell tolerance accepts some points across a face.
    # Use the locator for broad-phase selection and test barycentric coordinates.
    ids=vtk.vtkIdList()
    loc.FindCellsWithinBounds(np.repeat(point,2),ids)
    ids=np.array([ids.GetId(j) for j in range(ids.GetNumberOfIds())],int)
    if not len(ids):
        return ids
    corners=xyz[read_cells[ids]]
    mat=(corners[:,1:]-corners[:,:1]).transpose(0,2,1)
    b=np.linalg.solve(mat,(point-corners[:,0])[:,:,None])[:,:,0]
    return ids[(np.minimum(1-b.sum(1),b.min(1)))>=-1e-10]
for seed in tree['hole_seeds'].values():
    assert len(containing_tets(seed))==0,('occupied cavity',seed)
for region_id,ids_for_region in enumerate(cells,1):
    first=ids_for_region[0]
    hits=containing_tets(xyz[first].mean(0))
    assert len(hits)==1 and region_ids[hits[0]]==region_id
checksum=hashlib.sha256(temporary.read_bytes()).hexdigest()
stats=dict(filename=path.name,sha256=checksum,bytes=temporary.stat().st_size,
           axes=['x','y','t'],domain=[[-1,1],[-1,1],[0,1]],vtk_point_type='float64',vtk_cell_type='VTK_TETRA',
           region_id_range=[1,len(regions)],tetrahedra=len(vol),points=len(xyz),material_regions=len(regions),
           preserved_cavities=len(tree['hole_seeds']),cavity_seeds_checked=len(tree['hole_seeds']),
           exterior_faces=sum(k['exterior_faces'] for k in regions),source_faces=sum(k['original_faces'] for k in regions),
           all_exterior_triangles_unchanged=all(k['exact_boundary_faces'] for k in regions),
           signed_boundary_volume=expected,tetrahedral_volume=float(vol.sum()),box_fraction=float(vol.sum()/4),
           min_cell_volume=float(vol.min()),max_cell_volume=float(vol.max()),job=os.environ['SLURM_JOB_ID'],
           node=socket.gethostname(),tetgen_version='1.6.0',vtk_version=vtk.vtkVersion.GetVTKVersion(),
           checks=['Read-back equality of all points, tetrahedra, and RegionId values',
                   'Exact EdgeIds transfer from every surface triangle to its exterior tetrahedron face',
                   'Read-back equality of cell EdgeIds and all four FaceEdgeIds components',
                   'One or two uses per face; opposite orientation on every interior pair',
                   'Outward boundary orientation and complete original-facet coverage in each region',
                   'Positive VTK cell volumes; regional tetrahedral and signed boundary volumes agree',
                   'Locator search and barycentric containment verify an empty seed in every cavity and an interior point in every material region'],
           regions=regions)
temporary.replace(path)
(out/'volume-validation.json').write_text(json.dumps(stats,indent=2)+'\n')
print(json.dumps({k:v for k,v in stats.items() if k not in ('checks','regions')},indent=2))
