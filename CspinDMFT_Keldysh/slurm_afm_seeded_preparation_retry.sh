#!/usr/bin/env bash
# Submit with: bash CspinDMFT_Keldysh/slurm_afm_seeded_preparation_retry.sh --submit
# Array tasks 0–21 use step size 0.6. Tasks 22–43 use 0.9 in the same case order.
#SBATCH --job-name=afm_seeded_prep_retry
#SBATCH --array=0-43
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --mem-per-cpu=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/slurm_%x_%A_%a.out
#SBATCH --error=logs/slurm_%x_%A_%a.err

set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ ! -f "$script_dir/afm_seeded_sweep.py" ]]; then
    script_dir="${SLURM_SUBMIT_DIR:?Submit with --submit or from the project directory}"
    if [[ -f "$script_dir/CspinDMFT_Keldysh/afm_seeded_sweep.py" ]]; then
        script_dir="$script_dir/CspinDMFT_Keldysh"
    fi
fi

if [[ "${1:-}" == --submit ]]; then
    shift
    cd "$script_dir"
    mkdir -p logs
    exec sbatch "$@" "$script_dir/slurm_afm_seeded_preparation_retry.sh"
fi

# Original sweep task IDs with a __preparation_failed output in commit cd0758d.
failed_tasks=(8 10 12 14 15 16 17 18 19 20 22 23 24 26 28 30 32 34 36 38 40 42)
step_sizes=(0.6 0.9)
case_count=${#failed_tasks[@]}
args=(--ranks "${SLURM_NTASKS:-16}")
if [[ "${1:-}" == --dry-run ]]; then
    task="${2:?Provide array task ID}"
    args+=(--dry-run)
else
    task="${SLURM_ARRAY_TASK_ID:?}"
fi
if [[ ! "$task" =~ ^(0|[1-9][0-9]?)$ ]] || (( task >= case_count * ${#step_sizes[@]} )); then
    echo "Expected an array task ID in 0–$((case_count * ${#step_sizes[@]} - 1))." >&2
    exit 2
fi

exec python3 "$script_dir/afm_seeded_sweep.py" \
    --task "${failed_tasks[task % case_count]}" \
    --mh-step-size "${step_sizes[task / case_count]}" \
    "${args[@]}"
