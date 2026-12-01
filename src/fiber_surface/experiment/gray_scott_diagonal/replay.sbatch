#!/bin/bash
#SBATCH --partition=general-cpu
#SBATCH --constraint=epyc_bergamo
#SBATCH --cpus-per-task=24
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --job-name=gs-diagonal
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
if [[ ! -x "$bin/fiber_grid_recovery" || ! -x "$bin/fiber_repair_boundary" ]]; then
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-flto=auto" -Dmfa_thread=tbb
    cmake --build build -j 3 --target fiber_grid_recovery fiber_repair_boundary
fi
test -s "$out/fine/grid.json"
echo "Slurm $SLURM_JOB_ID on $SLURMD_NODENAME"
"$py" "$pkg/provenance.py"
"$bin/fiber_repair_boundary" "$out/stages" "$out/inputs/stitched.ply" "$out/rim" --repair
"$py" "$pkg/snap.py"
"$py" "$pkg/local_front.py"
# Four unresolved face contours are expected at this intermediate assembly.
rc=0
"$bin/fiber_grid_recovery" cap-sides "$out/stages" "$out/fronts/refined.ply" "$out/partial" || rc=$?
[[ $rc == 2 ]]
"$py" "$pkg/diagonals.py"
ln -s diagonal-fill.ply "$out/volume_boundary.ply"
"$py" "$exp/repair_coordnet_caps.py" "$out" "$out/recovery-grid.npy" --repair-native-rims \
    --workers 20 --output "$out/recovered-sides.ply" | tee "$out/contacts.log"
"$py" "$pkg/check_sides.py"
"$py" "$exp/refine_coordnet_sides.py" "$out" "$out/contact-sides.ply" "$out/rims.ply" \
    --rim-tolerance 0.00001 --workers 24
"$bin/fiber_grid_recovery" cap-sides "$out/stages" "$out/rims.ply" "$out/boundary"
"$py" "$pkg/volume_prep.py"
"$py" "$pkg/shells.py" "$out/boundary.ply" "$out"
"$py" "$pkg/fill.py" "$out/boundary.ply" "$out"
"$py" "$pkg/export.py" "$out"
"$py" "$pkg/membership.py"
"$py" "$pkg/sites.py"
"$py" "$exp/audit_coordnet_caps.py" "$out" "$out/boundary.ply" "$out/coverage.json" --spacing .0025 --workers 16
"$bin/fiber_grid_recovery" audit "$out/stages" "$out/boundary.ply" "$out/audit"
"$py" "$pkg/collect.py"
"$py" "$pkg/verify.py"
echo "Verified results in $out"
