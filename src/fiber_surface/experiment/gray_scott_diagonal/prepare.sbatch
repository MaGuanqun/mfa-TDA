#!/bin/bash
#SBATCH --partition=general-cpu
#SBATCH --constraint=epyc_bergamo
#SBATCH --cpus-per-task=3
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --job-name=gs-prepare
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
source "${SPACK_SETUP:-$HOME/spack/share/spack/setup-env.sh}"
source ./load-env.sh
set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
pkg="$PWD/src/fiber_surface/experiment/gray_scott_diagonal"
exp="${pkg%/*}"
out=$(realpath "${1:?Pass a new replay directory}")
py=${GS_PYTHON:-$HOME/enter/envs/siren/bin/python}
mkdir "$out/inputs" "$out/stages"
tar -xzf "$pkg/inputs.tar.gz" -C "$out/inputs"
(cd "$out/inputs" && sha256sum -c "$pkg/input-sha256.txt")
"$py" - "$pkg/run.conf.in" "$out" <<'PY'
from pathlib import Path
import sys
template, run = map(Path, sys.argv[1:])
config = template.read_text()
for field in ("A", "B"):
    config = config.replace(f"@MODEL_{field}@", str(run / "inputs" / f"model-{field}.pt"))
(run / "stages/run.conf").write_text(config)
PY
bin="$PWD/build/src/fiber_surface"
if [[ ! -x "$bin/fiber_grid_recovery" || ! -x "$bin/fiber_repair_boundary" ]]; then
    # Two fresh replays may encounter the same missing targets.
    mkdir -p build
    (
        flock 9
        if [[ ! -x "$bin/fiber_grid_recovery" || ! -x "$bin/fiber_repair_boundary" ]]; then
            source "$pkg/build-native.bash"
            build_gray_scott_tools "$PWD/build"
        fi
    ) 9>build/.gray-scott-native-build.lock
fi
