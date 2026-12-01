"""Extract the local Isabel TTK reference and compare the pocket before and after subdivision."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from evaluate_curved_prism import components, save_polydata
from join_isabel_refinements import read_ply
from ttk_geometry import ttk_triangle_mesh
from ttk_hurricane_isabel import NAMES, sampled_image

LOW = np.array([323.5, 351.5, 42.25])
HIGH = np.array([326.5, 354.5, 43.25])
DIMS = (97, 97, 33)
QUERY = np.array([[-25., -19.], [165., -22.], [165., -15.]])
Z = 42.65


def ttk_pocket(samples):
    image, _ = sampled_image(samples, DIMS, LOW, HIGH)
    # TTK stores point coordinates as floats. Use a local origin to preserve
    # the separation between nearby crossings, then restore model coordinates.
    image.SetOrigin(0., 0., 0.)
    mesh = ttk_triangle_mesh(image, NAMES, QUERY, threads=3, range_octree=False, merge_distance=1e-6)
    if not mesh.GetNumberOfPolys():
        raise ValueError("TTK returned an empty pocket")
    # TTK supplies the triangulation. Make the winding consistent for integration.
    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(mesh)
    normals.SplittingOff()
    normals.ConsistencyOn()
    normals.AutoOrientNormalsOn()
    normals.ComputePointNormalsOff()
    normals.ComputeCellNormalsOn()
    normals.Update()
    shell = normals.GetOutput()
    points = vtk_to_numpy(shell.GetPoints().GetData()).astype(float) + LOW
    if not ((points > LOW) & (points < HIGH)).all():
        raise ValueError("TTK surface touches the sample box")
    faces = vtk_to_numpy(shell.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    labels = vtk_to_numpy(shell.GetCellData().GetArray("EdgeIds")) + 1
    return points, faces, labels


def repaired_pocket(path):
    points, faces, _, _ = read_ply(path)
    inside = ((points > LOW) & (points < HIGH)).all(axis=1)[faces]
    if np.any(inside.any(axis=1) != inside.all(axis=1)):
        raise ValueError(f"The crop cuts through the shell in {path}")
    used, indices = np.unique(faces[inside.all(axis=1)], return_inverse=True)
    return points[used], indices.reshape(-1, 3)


def enclosed_volume(points, faces):
    if not len(faces) or components(faces, 2) != 1:
        raise ValueError("Expected a single pocket")
    edges = np.vstack([faces[:, [j, (j+1) % 3]] for j in range(3)])
    _, ids, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True,
                               return_inverse=True)
    balance = np.bincount(ids.ravel(), weights=np.sign(edges[:, 1] - edges[:, 0]))
    if np.any(counts != 2) or np.any(balance != 0):
        raise ValueError("Pocket is open, nonmanifold, or inconsistently oriented")
    a, b, c = (points[faces] - points.mean(axis=0)).transpose(1, 0, 2)
    cross = np.cross(b - a, c - a)
    if np.any(np.linalg.norm(cross, axis=1) == 0):
        raise ValueError("Pocket contains a degenerate face")
    return abs(float(np.einsum('ij,ij->', a, cross))) / 6


def section(points, faces):
    """Walk the cut segments in order, joining them by shared mesh-edge IDs."""
    dz = points[:, 2] - Z
    if np.any(dz == 0):
        raise ValueError("Cut goes through a vertex")
    above = dz[faces] > 0
    face, start = np.where(above != np.roll(above, -1, axis=1))
    edge_pairs = np.column_stack((faces[face, start], faces[face, (start+1) % 3]))
    edges, ids = np.unique(np.sort(edge_pairs, axis=1), axis=0, return_inverse=True)
    a, b = edges.T
    xy = points[a, :2] + (dz[a] / (dz[a] - dz[b]))[:, None] * (points[b, :2] - points[a, :2])
    neighbors = [[] for _ in xy]
    for a, b in ids.reshape(-1, 2):
        neighbors[a].append(b)
        neighbors[b].append(a)
    if not neighbors or any(len(adjacent) != 2 for adjacent in neighbors):
        raise ValueError("Expected a closed pocket section")
    order = [0]
    prev, cur = 0, neighbors[0][0]
    while cur != 0:
        order.append(cur)
        a, b = neighbors[cur]
        prev, cur = cur, b if a == prev else a
    if len(order) != len(xy):
        raise ValueError("Expected one pocket outline")
    return xy[order]


def compare_pocket(args):
    ref, triangles, side = ttk_pocket(args.samples)
    shells = {"ttk": (ref, triangles), "before": repaired_pocket(args.before),
              "after": repaired_pocket(args.after)}
    volumes = {name: enclosed_volume(*mesh) for name, mesh in shells.items()}
    curves = {name: section(*mesh) for name, mesh in shells.items()}
    save_polydata(args.samples / "pocket-ttk.vtp", ref, triangles, side, scalar_name="patch")
    stats = dict(reference="ttkFiberSurface", merge_distance=1e-6, query=QUERY.tolist(),
                 lower=LOW.tolist(), upper=HIGH.tolist(), dimensions=DIMS, section_z=Z,
                 reference_triangles=len(triangles), volumes=volumes,
                 volume_fractions={k: volumes[k]/volumes["ttk"] for k in ("before", "after")})
    (args.paper / "data/isabel-pocket-volumes.json").write_text(json.dumps(stats, indent=2) + "\n")
    with (args.paper / "data/isabel-shell-section.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["mesh", "z", "x", "y"])
        for name, xy in curves.items():
            writer.writerows((name, Z, f"{x:.9f}", f"{y:.9f}") for x, y in xy)

    plot_sections(curves, args.paper / "figure/isabel-shell-section.pdf")
    print(json.dumps(stats, indent=2))


def plot_sections(curves, output):
    # On WSL the Windows fonts are outside Matplotlib's search path.
    windows_font = Path("/mnt/c/Windows/Fonts/times.ttf")
    if windows_font.is_file():
        font_manager.fontManager.addfont(windows_font)
    font_manager.findfont("Times New Roman", fallback_to_default=False)
    plt.rcParams.update({"font.family": "Times New Roman", "pdf.fonttype": 42})

    panel_scale = 2 / 3
    panel_height = 1.55 * (.84 - .20) * panel_scale
    margin = .04  # inches above and below the panels
    height = panel_height + 2 * margin
    fig, axes = plt.subplots(1, 2, figsize=(3.5, height), sharex=True, sharey=True)
    for ax, state in zip(axes, ("before", "after")):
        for name, color, width, label in (("ttk", "#e09543", 2.8, "Local TTK section"),
                                          (state, "black", 1.1, "Mesh section")):
            xy = curves[name]
            ax.plot(*np.vstack([xy, xy[0]]).T, color=color, linewidth=width, label=label)
        ax.set_aspect("equal")
        ax.set_axis_off()
    fig.add_artist(FancyArrowPatch((.44 * panel_scale, .5), (.56 * panel_scale, .5), transform=fig.transFigure,
                                   arrowstyle="-|>", mutation_scale=9, linewidth=1, color="#333333"))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(panel_scale, .5),
               borderaxespad=0, frameon=False, handlelength=1.7, fontsize=7, ncol=1)
    fig.subplots_adjust(left=.01 * panel_scale, right=.99 * panel_scale,
                        top=1-margin/height, bottom=margin/height, wspace=.08)
    fig.savefig(output)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samples", type=Path, help="directory containing the two sampled MFA fields")
    parser.add_argument("before", type=Path, help="repaired mesh before subdivision (PLY)")
    parser.add_argument("after", type=Path, help="repaired mesh after subdivision and projection (PLY)")
    parser.add_argument("paper", type=Path, help="manuscript directory containing data/ and figure/")
    compare_pocket(parser.parse_args())
