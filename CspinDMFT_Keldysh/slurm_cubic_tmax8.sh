#!/usr/bin/env bash
# Tasks 0–65 cover N=7. Tasks 66–107 cover N=4 at beta > 1.5.
# Submit with bash CspinDMFT_Keldysh/slurm_cubic_tmax8.sh --submit
#SBATCH --job-name=cluster_keldysh_cubic_pcn_Tmax8
#SBATCH --array=0-107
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

first_n4_task=66
if [[ "${1:-}" == --submit ]]; then
    shift
    mkdir -p "${script_dir}/logs"
    cd "$script_dir"
    launcher="${script_dir}/slurm_cubic_tmax8.sh"
    for option in "$@"; do
        if [[ "$option" == --array || "$option" == --array=* || "$option" == -a* ]]; then
            exec sbatch "$@" "$launcher"
        fi
    done
    sbatch --array="0-$((first_n4_task - 1))" --time=30:00:00 \
        --job-name=cluster_keldysh_cubic_pcn_N7_Tmax8 "$@" "$launcher"
    exec sbatch --array="${first_n4_task}-107" --time=18:00:00 \
        --job-name=cluster_keldysh_cubic_pcn_N4_Tmax8 "$@" "$launcher"
fi

if [[ "${1:-}" == --dry-run ]]; then
    task_id="${2:?Usage: $0 --dry-run TASK_ID}"
else
    task_id="${SLURM_ARRAY_TASK_ID:?Use --submit or --dry-run TASK_ID}"
fi
[[ "$task_id" =~ ^[0-9]+$ ]] || { echo "Invalid task ID: $task_id." >&2; exit 1; }
if (( task_id < first_n4_task )); then
    exec bash "${script_dir}/slurm_cubic_n7_tmax8.sh" "$@"
fi

export SAMPLE_PLAN="${script_dir}/Timing/cubic_beta_sweep/sample_plan_pcn_n4_tmax8.tsv"
export KELDYSH_BETAS="2 2.5 3 3.5 4 4.5 5" KELDYSH_FIRST_TASK_ID="$first_n4_task"
export KELDYSH_SAMPLING_STRATEGY=pcn KELDYSH_SWEEP_NAME=Cubic_beta_sweep_pcn_Tmax8
export KELDYSH_REAL_TIME_STEPS=120 KELDYSH_TMAX=8
exec bash "$sweep" "$@"
