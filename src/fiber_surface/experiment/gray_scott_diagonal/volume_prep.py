"""Export the closed Gray–Scott surface with both patch and range-edge cell labels."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy


def write_surface_vtk(path, points, faces, patches):
    if patches.shape != (len(faces),) or np.any((patches < 1) | (patches > 9)):
        raise ValueError("Expected one patch ID in 1–9 per surface triangle")
    # Native patches 1–3 follow the range polyline; 4–9 are domain-face caps.
    edge_ids = np.minimum(patches, 4) - 1

    surface = vtk.vtkPolyData()
    vertices = vtk.vtkPoints()
    vertices.SetData(numpy_to_vtk(points, deep=True))
    surface.SetPoints(vertices)

    cells = vtk.vtkCellArray()
    connectivity = np.ascontiguousarray(faces, dtype=np.int64).ravel()
    cells.SetData(3, numpy_to_vtkIdTypeArray(connectivity, deep=True))
    surface.SetPolys(cells)

    patch_array = numpy_to_vtk(np.ascontiguousarray(patches), deep=True)
    patch_array.SetName("Patch")
    surface.GetCellData().SetScalars(patch_array)
    edge_array = numpy_to_vtk(edge_ids, deep=True)
    edge_array.SetName("EdgeIds")
    surface.GetCellData().AddArray(edge_array)

    # Replace an existing result only after reading back its geometry and labels.
    with TemporaryDirectory(dir=path.parent) as temp:
        staged = Path(temp) / path.name
        writer = vtk.vtkPolyDataWriter()
        writer.SetFileName(str(staged))
        writer.SetInputData(surface)
        writer.SetFileVersion(42)
        writer.SetFileTypeToBinary()
        if not writer.Write() or writer.GetErrorCode():
            raise OSError(f"Failed to write {staged}")

        reader = vtk.vtkPolyDataReader()
        reader.SetFileName(str(staged))
        reader.Update()
        loaded = reader.GetOutput()
        if reader.GetErrorCode() or loaded.GetNumberOfCells() != len(faces):
            raise ValueError(f"Failed to read back the complete surface from {staged}")
        np.testing.assert_array_equal(vtk_to_numpy(loaded.GetPoints().GetData()), points)
        np.testing.assert_array_equal(vtk_to_numpy(loaded.GetPolys().GetConnectivityArray()), connectivity)
        cell_data = loaded.GetCellData()
        if cell_data.GetScalars().GetName() != "Patch":
            raise ValueError("Expected Patch as the active cell scalar")
        for name, expected in (("Patch", patches), ("EdgeIds", edge_ids)):
            array = cell_data.GetArray(name)
            if array is None:
                raise ValueError(f"Missing {name} cell data")
            np.testing.assert_array_equal(vtk_to_numpy(array), expected)
        staged.replace(path)


if __name__ == "__main__":
    from topology import topology
    from workflow import digest, dump, find_diagonals, out, read_ply, run

    mesh = out / "boundary.ply"
    points, faces, patches, _ = read_ply(mesh)
    stats = topology(points, faces, patches)
    find_diagonals(points, faces, patches)
    assert not any(stats[k] for k in ("open_edges", "off_box", "nonmanifold_edges", "inconsistent_edges",
                                      "extra_vertex_fans", "irregular_rim_vertices", "degenerate_faces"))
    assert all(stats["cap_triangles_by_face"])
    write_surface_vtk(out / "fiber_surface.vtk", points, faces, patches)
    dump("summary.json", dict(sha256=digest(mesh), triangles=len(faces), source_march=str(run)))
    dump("mesh-topology.json", stats)
    print(stats, flush=True)
