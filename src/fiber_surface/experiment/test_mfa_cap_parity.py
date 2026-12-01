"""Compare caps from identical quadratic MFA and CoordNet fields in a cropped box."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import torch

from join_isabel_refinements import read_ply, write_ply

scripts = Path(__file__).resolve().parent
bin_dir = scripts.parents[2] / "build/src/fiber_surface"


def run_case(root, model, model_args):
    run = root / model
    stages = run / "stages"
    subprocess.run([bin_dir/"fiber_find_seeds", "--run-dir", stages, "--model", model, *model_args,
                    "--min", "-0.25,-0.25,-0.5", "--max", "0.75,0.75,0.5",
                    "--polyline", "0.25,-3;0.25,3;-4,0;0.25,-3", "--seed-grid", "3",
                    "--step", ".18", "--spatial-tolerance", ".18", "--max-normal-angle", "85"],
                   check=True)
    # A partial AB sheet with a missing box-edge contact, plus a stale full top cap.
    y = np.array([-.1, .75, .75, -.25, -.25])
    z = np.array([-.5, -.5, .5, .5, -.35])
    p = np.column_stack([.25-.5*z*z, y, z])
    top = [[-.25,-.25,.5], [.75,-.25,.5], [.75,.75,.5], [-.25,.75,.5]]
    faces = [[0,1,2],[0,2,3],[0,3,4],[5,6,7],[5,7,8]]
    write_ply(run/"volume_boundary.ply", np.vstack([p,top]), np.array(faces), [1,1,1,9,9], (0,0,0))

    def script(name, *args):
        subprocess.run([sys.executable, scripts/name, run, *args, "--workers", "2"], check=True)

    script("repair_coordnet_caps.py", run/"grid.npy", "--sample", "10", "7", "6",
           "--repair-native-rims", "--output", run/"sides.ply")
    script("refine_coordnet_sides.py", run/"sides.ply", run/"refit.ply", "--repair")
    script("refine_coordnet_sides.py", run/"refit.ply", run/"rims.ply", "--rim-tolerance", ".0005")
    points, faces, labels, _ = read_ply(run/"rims.ply")
    assert len(faces) > len(read_ply(run/"refit.ply")[1])
    assert (labels == 1).all()
    np.testing.assert_allclose(points[:,0]+.5*points[:,2]**2, .25, atol=1e-9, rtol=0)
    mesh = run/"boundary.ply"
    subprocess.run([bin_dir/"fiber_grid_recovery", "cap-sides", stages, run/"rims.ply", run/"boundary"],
                   check=True)
    subprocess.run([bin_dir/"fiber_grid_recovery", "audit", stages, mesh, run/"audit", "--all-face-samples"],
                   check=True)
    report = json.loads((run/"audit.json").read_text())
    for key in ("boundary_edges", "intersections", "nonmanifold_edges", "nonmanifold_vertices"):
        assert f"{key}=0" in report["topology"], report
    assert report["intersections_checked"] and report["cap_sites_checked"] > 0
    assert report["cap_sites_projection_failed"] == report["cap_faces_off_plane"] == 0
    script("audit_coordnet_caps.py", mesh, run/"coverage.json", "--spacing", ".0625")
    coverage = json.loads((run/"coverage.json").read_text())
    # On the two y walls integrate x <= .25 - z²/2 from z=-.5 to z=.5.
    areas = [coverage[k]["cap_area"] for k in ("xmin","xmax","ymin","ymax","tmin","tmax")]
    np.testing.assert_allclose(areas, [1,0,11/24,11/24,3/8,3/8], atol=.0005, rtol=0)
    assert all(face["false_positive"] == face["false_negative"] == 0 for face in coverage.values())
    return np.load(run/"grid.npy"), areas


if __name__ == "__main__":
    fixture = bin_dir / "fiber_volume_mfa_fixture/curved-prism.mfa"
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        grid, areas = run_case(root, "mfa", ["--first", fixture, "--second", fixture, "--variable2", "1"])
        models = []
        for name, axis in (("x", 2), ("y", 1)):
            path = root / (name + ".pt")
            # The training box is [-1,1]^3, so (t,y,x) are physical coordinates.
            module = torch.jit.trace(lambda p: p[:,axis]+.5*p[:,0]**2, torch.zeros(3,3,dtype=torch.float64))
            module.save(str(path))
            models.append(path)
        other_grid, other_areas = run_case(root, "coordnet", ["--first", models[0], "--second", models[1],
                                            "--domain-min", "-1,-1,-1", "--domain-max", "1,1,1"])
        np.testing.assert_allclose(grid, other_grid, atol=1e-12, rtol=0)
        np.testing.assert_allclose(areas, other_areas, atol=.0005, rtol=0)
    print("MFA and CoordNet cap parity passed.")
