# Gray–Scott Bubbles diagonal-closure replay

This experiment reconstructs the closed `h=0.01` surface and its tetrahedral interior for trajectory 1, frames 2–65. Its starting checkpoint is the open, assembled surface from the original march and full-`h` stitching pass. The input archive includes this checkpoint, both fitted float64 TorchScript models, and both raw concentration arrays. It is sufficient to rerun every subsequent repair and measurement after the original build directories have been removed.

## Submit

From the repository root on the Slurm login host, run

```bash
bash src/fiber_surface/experiment/gray_scott_diagonal/submit
```

The launcher prints five job IDs and a new directory under `build/gray-scott-bubbles/diagonal-replay.*`. Preparation verifies the five archived input checksums and builds the native tools. Front repair, three local contact marches and membership-grid sampling then run concurrently. The final job assembles and validates the surface and volume. Each stage writes a log in the output directory. The three contact jobs write `contacts-<array>_<index>.log`.

The scripts use the cluster's `general-cpu` partition, Intel Cascade Lake for the saved front-repair sequence, and AMD EPYC Bergamo for the local marches and volume checks. Each local march uses eight allocated CPUs. The scripts source Spack and `load-env.sh`, build through the root CMake project using the Eigen headers bundled with MFA, and use TetGen from the active environment. Set `SPACK_SETUP` or `GS_PYTHON` to override the defaults. The Python environment needs NumPy, SciPy, Matplotlib, VTK and CPU-capable PyTorch.

## Reconstruction

1. Repair the checkpoint rims with the native boundary repair. Project eligible front tips onto their box face and the finite range edge, allowing at most `h` displacement. Keep moves passing the local triangle, projection and intersection checks.
2. Repair the 13 remaining near-wall fronts at `h/2 = 0.005`. Try a strip to the wall, then retriangulate the adjacent ring if the strip fails. Partial cap assembly exposes two four-edge interior CA loops.
3. Test both diagonals of each loop against the nearby mesh and fitted field. Choose the admissible diagonal with the smallest maximum normal deviation. During this final interior fill the normal deviation ranks admissible diagonals and has no rejection threshold. The 85° limit applies during advancing-front meshing. Each fill must pass the field projection, triangle shape, incidence and intersection checks. Check that closing the eight interior edges preserves the box edges.
4. Recover three missing box contacts with the same `fiber_find_seeds`, `fiber_trace_endpoint_fibers`, `fiber_march_surface` and `fiber_stitch_surface` tools used for MFA. The box-face search identified three neighborhoods. Each crop uses the fitted INR, its original normalization domain and the full range polygon. Stitching the selected side of that polygon enables the native corrector at the intersection of two box faces. Accept a complete component only when every exposed edge lies on a physical domain face and the crop encloses its entire coarse counterpart, if present. Refit the rim chords to a tolerance of 0.00001 and triangulate all six box caps.
5. Build the shell containment tree, fill each material region with TetGen, preserve the cavities, and read the VTK exports back. Audit seven sites per triangle, sample 20,000 area-weighted side points, and compare cap footprints on a 0.0025 lattice. Compute membership IoU against the fitted field on the 200 × 200 × 100 grid and against the simulation on its 128 × 128 × 64 grid. Both comparisons include points on the box caps.

The crop bounds and local steps are specific to this Gray–Scott query. The side at `xmin` stopped short of the full face contact. The other two components were absent from the coarse march. [Crop bounds and merge checks](native_contacts.py)

| Domain contact | Range side | Local marching step |
|---|---|---:|
| `xmin` | BC | 0.005 |
| `xmax` | BC | 0.00125 |
| `ymin` and `tmin` | CA | 0.0016 |

## Outputs and verification

| File in the new output directory | Contents |
|---|---|
| `contacts.json` | Local step and counts of replaced and marched triangles for each contact |
| `diagonal-fill.json` | Selected vertex pairs, triangle IDs, local angle and projection checks |
| `boundary.ply`, `fiber_surface.vtk` | Closed surface with side and cap labels |
| `fiber_volume.vtk` | Tetrahedra with material region IDs and boundary face labels |
| `metrics.csv`, `metrics.json` | Summary and full surface, cap, volume and membership measurements |
| `environment.json` | Git revision, Python packages, node and executable hashes |
| `verification.json` | Comparison against the recorded run, including any differences |

In ParaView, open `fiber_surface.vtk` and select the cell array `EdgeIds` under **Color By**. Values 0, 1 and 2 correspond to AB, BC and CA. Value 3 groups all six box caps. This run has no AB triangles. Use `Patch` for the original side labels (1–3) and individual box-face labels (4–9).

In `fiber_volume.vtk`, select **Color By → EdgeIds** for the same boundary colors. A tetrahedron with a single distinct exterior label gets that ID. A cell with no exterior face gets −1, and a cell touching multiple exterior labels gets −2. The four components of the integer cell array `FaceEdgeIds` give the exact labels in VTK tetrahedron face order, with −1 on each interior face. `RegionId` identifies the material region throughout the volume.

A successful replay ends with `"matches_reference": true`. The verifier checks SHA-256 equality of the diagonal-filled checkpoint and all three final mesh files. It compares every recorded count exactly and floating-point metrics with relative tolerance 1e-9 and absolute tolerance 1e-14. The reference has 435,710 surface triangles, zero open edges and self-intersections, 675,692 positive tetrahedra, and fitted/source IoUs of 0.9933526618 and 0.9364312971. Four diagonal faces exceed 85°, with a maximum of 100.4388°. The input checksums, reference metrics and raw-data provenance are in [input-sha256.txt](input-sha256.txt), [reference.json](reference.json) and [query.json](query.json).

## Origin of the open checkpoint

The repository base revision for this replay was `08ea4bb69309d087216f7f47438c96e20cadde96`. The two field models, box, three range corners, solver tolerances, step and seed settings are recorded in [run.conf.in](run.conf.in). The seed grid had 80 × 80 × 40 starts. The staged pipeline ran seed discovery, endpoint-fiber tracing, and surface marching for the three range sides. In a separate experimental build, the stitching pass set `repair_distance` to `options_.step` inside `Extractor::snap_box_slivers()`. The geometric change is recorded in [stitch-full-h.patch](stitch-full-h.patch). The experiment stitched segments 0, 1 and 2, then ran `fiber_volume_from_patches --stage surface` to obtain the archived `stitched.ply`. The replay starts at that PLY and uses the archived fitted weights directly.
