#!/bin/bash
#SBATCH --account=pawsey1149
#SBATCH --partition=work
#SBATCH --job-name=colibre-nessie
#SBATCH --array=0-4
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=data/nessie-%A_%a.log

set -euo pipefail

root=${1:?Provide the COLIBRE Runs directory}
output=${2:?Provide the output directory}
variants=(
    L100_m6/HYBRID_AGN_m6
    L100_m6/THERMAL_AGN_m6
    L200_m6/THERMAL_AGN_m6
    L025_m5/HYBRID_AGN_m5
    L025_m5/THERMAL_AGN_m5
)
variant=${variants[SLURM_ARRAY_TASK_ID]}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAYON_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export PYTHONPATH="$PWD/src:$PWD/data/nessie-deps${PYTHONPATH:+:$PYTHONPATH}"
python3.11 -m icrar_codex_demo.nessie_groups \
    "$root/$variant/SOAP-HBT/halo_properties_0127.hdf5" "$output/$variant"
