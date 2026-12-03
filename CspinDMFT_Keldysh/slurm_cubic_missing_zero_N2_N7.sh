#!/usr/bin/env bash
# Missing cubic sweep outputs for zero field (N=2 and N=7, with N=7 beta < 4)
# and uniform field 0.5 (FM and AFM at N=2,4,7,8).
# Submit from CspinDMFT_Keldysh after creating logs/:
#   mkdir -p logs
#   sbatch slurm_cubic_missing_zero_N2_N7.sh
# Task IDs use the base sweep ordering. The dedicated sample plan uses 500000
# real-time samples per rank for N=2 zero field and base counts for uniform field.
#SBATCH --job-name=cluster_keldysh_missing
#SBATCH --array=19,22,37,43,46,61,67,70,76,85,91,94,100,103,109,115,118,124,127,133,135,136,139,142,147,148,151,154,156,157,159,160,163,166,169,171,172,175,180,181,183,184,187,190,193,196,199,202,205,208,211,214,219,223,226,229,232,235,238,241,244,247,250,253,256,259,262
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --mem-per-cpu=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/slurm_%x_%A_%a.out
#SBATCH --error=logs/slurm_%x_%A_%a.err

set -euo pipefail
# Slurm runs a spool copy, so locate the original script from the submit directory.
submit_dir="${SLURM_SUBMIT_DIR:?Submit this script with sbatch}"
if [[ -f "${submit_dir}/slurm_cubic_beta_sweep.sh" ]]; then
    sweep="${submit_dir}/slurm_cubic_beta_sweep.sh"
elif [[ -f "${submit_dir}/CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh" ]]; then
    sweep="${submit_dir}/CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh"
else
    echo "Cannot find slurm_cubic_beta_sweep.sh under ${submit_dir}." >&2
    exit 1
fi
export SAMPLE_PLAN="$(dirname "$sweep")/Timing/cubic_beta_sweep/sample_plan_missing_zero_N2_N7.tsv"
export KELDYSH_SAMPLING_STRATEGY=independent
exec bash "$sweep"
