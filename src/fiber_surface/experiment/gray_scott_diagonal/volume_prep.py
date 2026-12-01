import numpy as np
from workflow import digest, dump, find_diagonals, out, read_ply, run
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy
from topology import topology
mesh=out/'boundary.ply'
p,f,l,_=read_ply(mesh)
stats=topology(p,f,l)
find_diagonals(p,f,l)
assert not any(stats[k] for k in ('open_edges','off_box','nonmanifold_edges','inconsistent_edges','extra_vertex_fans','irregular_rim_vertices','degenerate_faces'))
assert all(stats['cap_triangles_by_face'])
dump('summary.json',dict(sha256=digest(mesh),triangles=len(f),source_march=str(run)))
dump('mesh-topology.json',stats)
# Export a labeled, full-precision side-and-cap surface for ParaView and
# read it back to confirm all coordinates, triangle windings and patch IDs.
surface=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(p,deep=True));surface.SetPoints(pts)
cells=vtk.vtkCellArray();cells.SetData(3,numpy_to_vtkIdTypeArray(np.ascontiguousarray(f,dtype=np.int64).ravel(),deep=True));surface.SetPolys(cells)
patch=numpy_to_vtk(np.ascontiguousarray(l),deep=True);patch.SetName('Patch');surface.GetCellData().SetScalars(patch)
wr=vtk.vtkPolyDataWriter();wr.SetFileName(str(out/'fiber_surface.vtk'));wr.SetInputData(surface);wr.SetFileVersion(42);wr.SetFileTypeToBinary();assert wr.Write()
rd=vtk.vtkPolyDataReader();rd.SetFileName(str(out/'fiber_surface.vtk'));rd.Update();copy=rd.GetOutput()
assert np.array_equal(p,vtk_to_numpy(copy.GetPoints().GetData())) and np.array_equal(f,vtk_to_numpy(copy.GetPolys().GetConnectivityArray()).reshape(-1,3))
assert np.array_equal(l,vtk_to_numpy(copy.GetCellData().GetScalars()))
print(stats,flush=True)
