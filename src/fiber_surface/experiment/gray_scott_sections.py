"""Plot fixed-time sections and compare two closed meshes at off-grid Gray--Scott queries.

Pass the TTK sampling grid (grid.json and fields.npy), repaired PLY, capped TTK
PLY, tetrahedral VTK, and output PDF. The model paths in
grid.json must point to the two float64 TorchScript exports used for sampling.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import PolyCollection
import numpy as np
import torch
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from evaluate_coordnet_table import grid_selection, mesh_mask
from join_isabel_refinements import read_ply
from sample_coordnet_grid import read_grid


def model_values(points, models, grid):
    low, high = (np.array(grid[key]) for key in ("domain_min", "domain_max"))
    result = np.empty((2, len(points)))
    with torch.inference_mode():
        for start in range(0, len(points), 2048):
            xyz = points[start:start + 2048]
            coordinates = ((xyz - low) * (2 / (high - low)) - 1)[:, ::-1].copy()
            inputs = torch.from_numpy(coordinates)
            for i, model in enumerate(models):
                result[i, start:start + len(xyz)] = model(inputs).numpy().reshape(-1)
    if not np.isfinite(result).all():
        raise ValueError("Non-finite field value")
    return result


def mesh_section(cutter, plane, time):
    plane.SetOrigin(0, 0, time)
    cutter.Update()
    cut = cutter.GetOutput()
    if not cut.GetNumberOfPolys():
        return np.empty((0, 3, 2)), 0.
    cells = cut.GetPolys()
    if not np.all(np.diff(vtk_to_numpy(cells.GetOffsetsArray())) == 3):
        raise ValueError("Non-triangular section")
    faces = vtk_to_numpy(cells.GetConnectivityArray()).reshape(-1, 3)
    xy = vtk_to_numpy(cut.GetPoints().GetData())[faces, :2].astype(float)
    ab, ac = xy[:, 1] - xy[:, 0], xy[:, 2] - xy[:, 0]
    area = np.abs(ab[:, 0] * ac[:, 1] - ab[:, 1] * ac[:, 0]).sum() / 2
    return xy, area


def agreement(selected, target):
    both = int((selected & target).sum())
    missed = int((target & ~selected).sum())
    excess = int((selected & ~target).sum())
    return dict(both=both, missed=missed, excess=excess, iou=both/(both + missed + excess))


def main(args):
    grid, stored = read_grid(args.grid)
    dims = np.array(grid["dimensions"])
    lo, hi, spacing = (np.array(grid[key]) for key in ("box_min", "box_max", "spacing"))
    models = [torch.jit.load(path, map_location="cpu").eval() for path in grid["models"]]
    torch.set_num_threads(2)
    # Verify normalization and axis order at several stored model samples.
    indices = np.array([[0, 0, 0], [13, 71, 19], [47, 31, 3], dims - 1])
    expected = stored[:, indices[:, 2], indices[:, 1], indices[:, 0]]
    np.testing.assert_allclose(model_values(lo + indices * spacing, models, grid), expected, atol=1e-12, rtol=0)
    axes = [a + (np.arange(0, n - 1, 2) + .5) * d for a, n, d in zip(lo, dims, spacing)]
    x, y, times = axes
    t_grid, y_grid, x_grid = np.meshgrid(times, y, x, indexing="ij")
    points = np.column_stack([g.ravel() for g in (x_grid, y_grid, t_grid)])
    values = model_values(points, models, grid)
    target = grid_selection(*values, np.array(grid["triangle"])).reshape(t_grid.shape)

    image = vtk.vtkImageData()
    image.SetDimensions(len(x), len(y), len(times))
    image.SetOrigin(*(lo + spacing / 2))
    image.SetSpacing(*(2 * spacing))
    stats = dict(tested=target.size, selected=int(target.sum()))
    for label, path in (("repaired", args.repaired), ("capped_ttk", args.ttk)):
        xyz, faces, _, _ = read_ply(path)
        selected = mesh_mask(xyz, faces, image)
        stats[label] = agreement(selected, target)
    reader = vtk.vtkUnstructuredGridReader()
    reader.SetFileName(str(args.volume))
    reader.Update()
    volume = reader.GetOutput()
    if not volume.GetNumberOfCells() or not np.all(vtk_to_numpy(volume.GetCellTypesArray()) == vtk.VTK_TETRA):
        raise ValueError("Expected a nonempty tetrahedral mesh")
    np.testing.assert_allclose(np.array(volume.GetBounds()).reshape(3, 2),
                               np.column_stack((lo, hi)), atol=1e-12, rtol=0)
    plane = vtk.vtkPlane()
    plane.SetNormal(0, 0, 1)
    cutter = vtk.vtkCutter()
    cutter.SetCutFunction(plane)
    cutter.SetInputConnection(reader.GetOutputPort())
    cutter.GenerateTrianglesOn()
    cutter.SetOutputPointsPrecision(vtk.vtkAlgorithm.DOUBLE_PRECISION)
    windows_font = Path("/mnt/c/Windows/Fonts/times.ttf")
    if windows_font.is_file():
        font_manager.fontManager.addfont(windows_font)
    font_manager.findfont("Times New Roman", fallback_to_default=False)
    plt.rcParams.update({"font.family": "Times New Roman", "pdf.fonttype": 42})
    section_color = "#e19aa7"
    fig = plt.figure(figsize=(3.52, 2.23))
    maps = fig.add_gridspec(1, 3, left=.121, right=.966, bottom=.52, top=.92, wspace=.19)
    # The original profile measured 214.22 by 74.11 points at column width.
    profile_width = 214.22 * .8 / (72 * fig.get_figwidth())
    profile_height = 74.11 * .8 * .8 / (72 * fig.get_figheight())
    profile_left = (maps.left + maps.right - profile_width) / 2
    profile = fig.add_axes((profile_left, .10, profile_width, profile_height))
    picks = [len(times)//10, len(times)//2, 9*len(times)//10]
    areas = []
    field_percent = 100 * target.mean(axis=(1, 2))
    for i, time in enumerate(times):
        triangles, area = mesh_section(cutter, plane, time)
        areas.append(100 * area / np.prod(hi[:2] - lo[:2]))
        if i in picks:
            ax = fig.add_subplot(maps[0, picks.index(i)])
            ax.add_collection(PolyCollection(triangles, facecolors=section_color, edgecolors="none",
                                             antialiaseds=False, rasterized=True))
            ax.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), aspect="equal", xticks=[], yticks=[])
            ax.set_title(f"t = {time:.2f}", fontsize=8, pad=3)
            for spine in ax.spines.values():
                spine.set_color("#888888")
    profile.plot(times, areas, color=section_color, linewidth=1.5, label="Tetrahedral section")
    profile.plot(times, field_percent, color="#a34c15", marker=".", markersize=4.5,
                 linestyle="none", label="Field samples")
    for i, offset in zip(picks, [(10, -16), (0, 15), (-6, 15)]):
        profile.annotate(f"t = {times[i]:.2f}", xy=(times[i], areas[i]),
                         xytext=offset, textcoords="offset points", ha="center", va="center",
                         fontsize=7, arrowprops=dict(arrowstyle="->", lw=.65, shrinkB=1.5))
    profile.set(xlim=(lo[2], hi[2]), xticks=[], xlabel="Time", ylabel="Area selected (%)")
    profile.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.05),
                   ncol=2, borderaxespad=0, fontsize=6.5)
    profile.spines[["top", "right"]].set_visible(False)
    for base, tip in [((1, 0), (1.035, 0)), ((0, 1), (0, 1.12))]:
        profile.annotate("", xy=tip, xytext=base, xycoords="axes fraction", annotation_clip=False,
                         arrowprops=dict(arrowstyle="-|>", color="black", lw=.8, mutation_scale=8,
                                         shrinkA=0, shrinkB=0))
    profile.tick_params(labelsize=7)
    for axis in (profile.xaxis, profile.yaxis):
        axis.label.set_size(8)
    fig.savefig(args.output, dpi=320)
    stats["sections"] = [dict(t=float(times[i]), mesh_area_percent=areas[i],
                              field_sample_percent=field_percent[i]) for i in range(len(times))]
    stats["shown_indices"] = picks
    stats["volume_tetrahedra"] = volume.GetNumberOfCells()
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("grid", "repaired", "ttk", "volume", "output"):
        parser.add_argument(name, type=Path)
    main(parser.parse_args())
