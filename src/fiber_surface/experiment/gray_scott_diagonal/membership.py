"""Compare closed-mesh membership on both the paper grid and the original simulation grid."""
import json
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from evaluate_coordnet_table import grid_selection, mesh_mask
from sample_coordnet_grid import read_grid
from workflow import SideField, cfg, dump, out, read_ply

points, faces, labels, _ = read_ply(out / 'boundary.ply')
caps = vtk.vtkPolyData()
vertices = vtk.vtkPoints()
vertices.SetData(numpy_to_vtk(points, deep=True))
caps.SetPoints(vertices)
cells = vtk.vtkCellArray()
indices = np.ascontiguousarray(faces[labels >= 4], dtype='i8')
cells.SetData(3, numpy_to_vtkIdTypeArray(indices.ravel(), deep=True))
caps.SetPolys(cells)
locator = vtk.vtkStaticCellLocator()
locator.SetDataSet(caps)
locator.BuildLocator()


def mask_at_nodes(axes, spacing):
    image = vtk.vtkImageData()
    image.SetDimensions(*(len(axis) for axis in axes))
    image.SetOrigin(*cfg['box_min'])
    image.SetSpacing(*spacing)
    stencil = mesh_mask(points, faces, image)
    closed = stencil.copy()
    box = np.ones_like(stencil)
    box[1:-1, 1:-1, 1:-1] = False
    indices = np.argwhere(box)
    xyz = np.column_stack([axis[indices[:, 2-i]] for i, axis in enumerate(axes)])
    cell, sub, squared_distance = vtk.reference(0), vtk.reference(0), vtk.reference(0.)
    closest = [0.] * 3
    for index, position in zip(indices, xyz):
        locator.FindClosestPoint(position, closest, cell, sub, squared_distance)
        closed[tuple(index)] = float(squared_distance) <= 1e-24
    return stencil, closed


def counts(mesh, target):
    both = int((mesh & target).sum())
    excess = int((mesh & ~target).sum())
    missed = int((~mesh & target).sum())
    return dict(both=both, excess=excess, missed=missed, iou=both / (both + excess + missed))


def grid_axes(dims):
    return [np.linspace(a, b, n) for a, b, n in zip(cfg['box_min'], cfg['box_max'], dims)]


fine, fitted_values = read_grid(out / 'fine')
for key in ('model_digests', 'triangle', 'box_min', 'box_max', 'domain_min', 'domain_max'):
    assert cfg[key] == fine[key]
stencil, closed = mask_at_nodes(grid_axes(fine['dimensions']), fine['spacing'])
target = grid_selection(*fitted_values, np.array(fine['triangle']))
dump('grid-membership.json', dict(stencil=counts(stencil, target), closed_caps=counts(closed, target)))

query = json.loads(Path(__file__).with_name('query.json').read_text())
assert np.array_equal(query['model_output_triangle'], cfg['triangle'])
dims = query['training']['dimensions_xyz']
axes = grid_axes(dims)
source = [np.memmap(out / 'inputs' / (name + '.bin'), mode='r', dtype='<f4', shape=tuple(reversed(dims)))
          for name in ('A', 'B')]
truth = grid_selection(*(values.astype(float) for values in source), np.array(query['concentration_triangle']))
spacing = (np.array(cfg['box_max']) - cfg['box_min']) / (np.array(dims) - 1)
_, closed = mask_at_nodes(axes, spacing)
fitted = np.empty_like(truth)
xx, yy = np.meshgrid(*axes[:2])
with SideField(cfg, 8) as field:
    for index, time in enumerate(axes[2]):
        positions = np.column_stack([xx.ravel(), yy.ravel(), np.full(xx.size, time)])
        fitted[index] = (field.batch(positions).min(axis=1) >= 0).reshape(xx.shape)

dump('source-grid.json', dict(dimensions=dims, samples=truth.size, mesh_vs_source=counts(closed, truth),
                             mesh_vs_fitted=counts(closed, fitted), fitted_vs_source=counts(fitted, truth),
                             domain_face_convention='closed caps', frames=[2, 65]))
