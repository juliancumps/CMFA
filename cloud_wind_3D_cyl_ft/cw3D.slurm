#!/bin/bash -l
#SBATCH --job-name=bubble_simulation_3D
#SBATCH --account=r0838754
#SBATCH --partition=ivs-short
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=8
#SBATCH --hint=multithread
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --chdir=/home/r0838754/Documents/Documents/amrvac/tests/cloud_wind_3D_cyl_ft
#SBATCH --output=/home/r0838754/Documents/Documents/amrvac/tests/cloud_wind_3D_cyl_ft/CW3_ft1-%j.out
#SBATCH --error=/home/r0838754/Documents/Documents/amrvac/tests/cloud_wind_3D_cyl_ft/CW3_ft1-%j.err

set -euo pipefail

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Optional first argument: a different parameter file, e.g. isopre.par.
parfile="${1:-amrvac.par}"
test -x ./amrvac || { echo "Missing executable: $PWD/amrvac" >&2; exit 1; }
test -r "$parfile" || { echo "Cannot read parameter file: $parfile" >&2; exit 1; }

printf 'Job %s: %s MPI ranks on %s; parameters: %s\n' \
    "$SLURM_JOB_ID" "$SLURM_NTASKS" "$SLURM_JOB_NODELIST" "$parfile"

mpirun --bind-to core -np "$SLURM_NTASKS" ./amrvac -i "$parfile"
