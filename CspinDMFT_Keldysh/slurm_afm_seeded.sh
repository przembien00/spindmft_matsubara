#!/usr/bin/env bash
#SBATCH --job-name=afm_seeded
#SBATCH --array=0-43
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --mem-per-cpu=4G
#SBATCH --time=18:00:00
#SBATCH --output=logs/slurm_%x_%A_%a.out
#SBATCH --error=logs/slurm_%x_%A_%a.err
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ ! -f "$script_dir/afm_seeded_sweep.py" ]]; then
    script_dir="${SLURM_SUBMIT_DIR:?Submit from CspinDMFT_Keldysh}"
fi
if [[ "${1:-}" == --submit ]]; then
    shift
    cd "$script_dir"
    mkdir -p logs
    exec sbatch "$@" "$script_dir/slurm_afm_seeded.sh"
fi
if [[ "${1:-}" == --dry-run ]]; then
    exec python3 "$script_dir/afm_seeded_sweep.py" --task "${2:?Provide task ID}" --dry-run
fi
exec python3 "$script_dir/afm_seeded_sweep.py" --task "${SLURM_ARRAY_TASK_ID:?}" --ranks "${SLURM_NTASKS:-16}"
