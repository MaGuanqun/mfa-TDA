"""Remarch the three missed Gray–Scott box contacts with the native staged extractor."""
import argparse
import json
import os
from pathlib import Path
import subprocess
from typing import NamedTuple

import numpy as np
from scipy.spatial import cKDTree

from cap_field import run_parameters
from join_isabel_refinements import component_ids, read_ply, rim, write_ply


class Crop(NamedTuple):
    name: str
    side: int  # zero-based range edge
    low: tuple
    high: tuple
    step: float
    seeds: int  # starts on the shortest crop axis


# The native cap assembler located missing face contacts on xmin, xmax and
# ymin (the last also intersects tmin). Enclose each complete side component.
CROPS = (
    Crop("xmin", 1, (-1, -1, 0), (-.95, -.875, .82), .005, 5),
    Crop("xmax", 1, (.98, -.23, .045), (1, -.18, .10), .00125, 9),
    Crop("ymin-tmin", 2, (.28, -1, 0), (.375, -.98, .03), .0016, 9),
)


def coordinates(values):
    return ",".join(map(str, values))


def march(out, crop):
    cfg = run_parameters(out)
    run = out / "contacts" / crop.name
    run.mkdir(parents=True, exist_ok=True)
    binary = Path("build/src/fiber_surface")
    triangle = cfg["triangle"]
    polyline = ";".join(coordinates(q) for q in [*triangle, triangle[0]])
    subprocess.run([
        binary / "fiber_find_seeds", "--run-dir", run, "--model", "coordnet",
        "--first", cfg["models"][0], "--second", cfg["models"][1],
        "--domain-min", coordinates(cfg["domain_min"]), "--domain-max", coordinates(cfg["domain_max"]),
        "--polyline", polyline, "--min", coordinates(crop.low), "--max", coordinates(crop.high),
        "--step", str(crop.step), "--seed-grid", str(crop.seeds), "--spatial-tolerance", str(crop.step),
        "--residual-tolerance", "0.0001", "--surface-solve-tolerance", "1e-10",
        "--max-normal-angle", "85", "--max-triangles", "120000",
    ], check=True)
    subprocess.run([binary / "fiber_trace_endpoint_fibers", "--run-dir", run], check=True)
    for stage in ("fiber_march_surface", "fiber_stitch_surface"):
        subprocess.run([binary / stage, "--run-dir", run, "--segment", str(crop.side)], check=True)


def read_crop(out, crop, lower, upper):
    from vtk import vtkPolyDataReader
    from vtk.util.numpy_support import vtk_to_numpy

    run = out / "contacts" / crop.name / f"segment_{crop.side}"
    report = json.loads((run / "stitching_report.json").read_text())
    if report["unresolved"] or report["unfinished_fronts"] or report["fiber_components"] or not report["triangles"]:
        raise ValueError(f"{crop.name} needs a complete side patch with no corner fibers")
    reader = vtkPolyDataReader()
    reader.SetFileName(str(run / "stitching_mesh.vtk"))
    reader.Update()
    mesh = reader.GetOutput()
    if reader.GetErrorCode() or mesh.GetNumberOfPolys() != report["triangles"] or mesh.GetNumberOfPoints() != report["vertices"]:
        raise ValueError(f"{crop.name} mesh disagrees with the stitching checkpoint")
    points = vtk_to_numpy(mesh.GetPoints().GetData()).copy()
    # The stitched normals point into the selected range. Volume sides face out.
    faces = vtk_to_numpy(mesh.GetPolys().GetConnectivityArray()).reshape(-1, 3)[:, ::-1].copy()
    if (not np.isfinite(points).all() or np.any(points < crop.low) or np.any(points > crop.high)
            or np.any((points <= crop.low) & (lower < crop.low))
            or np.any((points >= crop.high) & (upper > crop.high))):
        raise ValueError(f"{crop.name} crosses an artificial crop face")
    edges = rim(faces, len(points))
    walls = np.column_stack([points == lower, points == upper])
    if not len(edges) or not walls[edges].all(axis=1).any(axis=1).all():
        raise ValueError(f"{crop.name} has an unfinished contact with the domain box")
    if len(np.unique(component_ids(points, faces)[faces])) != 1:
        raise ValueError(f"{crop.name} must isolate one connected side component")
    return points, faces


def merge(out):
    cfg = run_parameters(out)
    lower, upper = np.array(cfg["box_min"]), np.array(cfg["box_max"])
    points, faces, labels, corners = read_ply(out / "diagonal-fill.ply")
    if any(corners):
        raise ValueError("The Gray–Scott contact crops assume disjoint range sides")
    # Expose the sides of the partially capped native checkpoint.
    sides = labels <= 3
    faces, labels = faces[sides], labels[sides]
    retained = np.ones(len(faces), dtype=bool)
    point_sets, face_sets, label_sets = [points], [], []
    offset = len(points)
    records = []
    for crop in CROPS:
        vertices, triangles = read_crop(out, crop, lower, upper)
        candidates = np.flatnonzero(labels == crop.side + 1)
        xyz = points[faces[candidates]]
        overlap = ((xyz.max(1) >= crop.low) & (xyz.min(1) <= crop.high)).all(1)
        inside = ((xyz >= crop.low) & (xyz <= crop.high)).all(axis=(1, 2))
        if not np.array_equal(overlap, inside):
            raise ValueError(f"{crop.name} cuts through an existing side component")
        removed = candidates[inside]
        if len(removed):
            if not retained[removed].all():
                raise ValueError(f"{crop.name} overlaps a previous repair")
            old = points[np.unique(faces[removed])]
            if cKDTree(vertices).query(old)[0].max() > cfg["step"]:
                raise ValueError(f"{crop.name} loses part of the existing side")
        retained[removed] = False
        point_sets.append(vertices)
        face_sets.append(triangles + offset)
        label_sets.append(np.full(len(triangles), crop.side + 1))
        offset += len(vertices)
        records.append(dict(crop=crop.name, side=crop.side, step=crop.step,
                            removed=len(removed), marched=len(triangles)))
    write_ply(out / "recovered-sides.ply", np.vstack(point_sets), np.vstack([faces[retained], *face_sets]),
              np.concatenate([labels[retained], *label_sets]), corners)
    stats = dict(input_side_triangles=len(faces), retained_at_contact_repair=int(retained.sum()),
                 removed_at_contact_repair=int((~retained).sum()), native_contact_crops=records)
    (out / "contacts.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("march", "merge"))
    parser.add_argument("--crop", type=int, choices=range(len(CROPS)))
    args = parser.parse_args()
    out = Path(os.environ["GS_RUN"]).resolve()
    if args.stage == "march" and args.crop is not None:
        march(out, CROPS[args.crop])
    elif args.stage == "merge" and args.crop is None:
        merge(out)
    else:
        parser.error("Supply --crop for the march stage only")

