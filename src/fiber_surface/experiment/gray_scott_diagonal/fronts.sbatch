#!/bin/bash
#SBATCH --partition=general-cpu
#SBATCH --constraint=xeon_cascade_lake
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=01:30:00
#SBATCH --job-name=gs-local-fronts
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
source "${SPACK_SETUP:-$HOME/spack/share/spack/setup-env.sh}"
source ./load-env.sh
set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
pkg="$PWD/src/fiber_surface/experiment/gray_scott_diagonal"
exp="${pkg%/*}"
export PYTHONPATH="$exp"
export PATH="$TETGEN_PATH/bin:$PATH"
GS_RUN=$(realpath "${1:?Pass the sampled replay directory}")
export GS_RUN
out="$GS_RUN"
py=${GS_PYTHON:-$HOME/enter/envs/siren/bin/python}
bin="$PWD/build/src/fiber_surface"
echo "Slurm $SLURM_JOB_ID on $SLURMD_NODENAME"
"$bin/fiber_repair_boundary" "$out/stages" "$out/inputs/stitched.ply" "$out/rim" --repair
"$py" "$pkg/snap.py"
"$py" "$pkg/local_front.py"
# Four unresolved face contours are expected at this intermediate assembly.
rc=0
"$bin/fiber_grid_recovery" cap-sides "$out/stages" "$out/fronts/refined.ply" "$out/partial" || rc=$?
[[ $rc == 2 ]]
"$py" "$pkg/diagonals.py"
"$py" - "$pkg/reference.json" "$out/diagonal-fill.ply" <<'PYTHON'
import hashlib
import json
from pathlib import Path
import sys
reference, mesh = map(Path, sys.argv[1:])
expected = json.loads(reference.read_text())['starting_mesh_sha256']
actual = hashlib.sha256(mesh.read_bytes()).hexdigest()
if actual != expected:
    raise SystemExit(f'Diagonal-filled mesh checksum {actual} differs from {expected}')
print(f'Diagonal-filled checkpoint reproduced exactly: {actual}')
PYTHON
