#!/bin/bash
#SBATCH --partition=general-cpu
#SBATCH --constraint=epyc_bergamo
#SBATCH --cpus-per-task=8
#SBATCH --array=0-2
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --job-name=gs-native-contacts
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
source "${SPACK_SETUP:-$HOME/spack/share/spack/setup-env.sh}"
source ./load-env.sh
set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
pkg="$PWD/src/fiber_surface/experiment/gray_scott_diagonal"
export PYTHONPATH="${pkg%/*}"
GS_RUN=$(realpath "${1:?Pass the prepared replay directory}")
export GS_RUN
"${GS_PYTHON:-$HOME/enter/envs/siren/bin/python}" "$pkg/native_contacts.py" march --crop "$SLURM_ARRAY_TASK_ID"
