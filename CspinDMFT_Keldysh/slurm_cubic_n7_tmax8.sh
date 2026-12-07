#!/usr/bin/env bash
# Two coupling signs, three field cases, and eleven beta values.
# Submit with bash CspinDMFT_Keldysh/slurm_cubic_n7_tmax8.sh --submit
#SBATCH --job-name=cluster_keldysh_cubic_pcn_N7_Tmax8
#SBATCH --array=0-65
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --mem-per-cpu=4G
#SBATCH --time=30:00:00
#SBATCH --output=logs/slurm_%x_%A_%a.out
#SBATCH --error=logs/slurm_%x_%A_%a.err

set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# Locate the shared launcher when Slurm runs this script from its spool.
if [[ ! -f "${script_dir}/slurm_cubic_beta_sweep.sh" ]]; then
    submit_dir="${SLURM_SUBMIT_DIR:?Submit with --submit or run from the project directory.}"
    if [[ -f "${submit_dir}/slurm_cubic_beta_sweep.sh" ]]; then
        script_dir="$submit_dir"
    else
        script_dir="${submit_dir}/CspinDMFT_Keldysh"
    fi
fi
sweep="${script_dir}/slurm_cubic_beta_sweep.sh"
[[ -f "$sweep" ]] || { echo "Cannot find the sweep launcher at $sweep." >&2; exit 1; }

if [[ "${1:-}" == --submit ]]; then
    shift
    mkdir -p "${script_dir}/logs"
    cd "$script_dir"
    exec sbatch "$@" "${script_dir}/slurm_cubic_n7_tmax8.sh"
fi

export SAMPLE_PLAN="${script_dir}/Timing/cubic_beta_sweep/sample_plan_pcn_n7_tmax8.tsv"
export KELDYSH_SAMPLING_STRATEGY=pcn KELDYSH_SWEEP_NAME=Cubic_beta_sweep_pcn_Tmax8
export KELDYSH_REAL_TIME_STEPS=120 KELDYSH_TMAX=8
exec bash "$sweep" "$@"
