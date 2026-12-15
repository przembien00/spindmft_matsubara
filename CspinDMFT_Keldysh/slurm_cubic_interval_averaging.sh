#!/usr/bin/env bash
# Submit from the cluster checkout with this script's --submit option.
#SBATCH --job-name=cluster_keldysh_cubic_intervals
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
if [[ ! -f "$script_dir/slurm_cubic_beta_sweep.sh" ]]; then
    script_dir="${SLURM_SUBMIT_DIR:?Submit with --submit or from CspinDMFT_Keldysh.}"
    if [[ -f "$script_dir/CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh" ]]; then
        script_dir="$script_dir/CspinDMFT_Keldysh"
    fi
fi
launcher="$script_dir/slurm_cubic_interval_averaging.sh"

if [[ "${1:-}" == --submit ]]; then
    shift
    cd "$script_dir"
    mkdir -p logs
    for option in "$@"; do
        if [[ "$option" == --array || "$option" == --array=* || "$option" == -a* ]]; then
            exec sbatch "$@" "$launcher"
        fi
    done
    sbatch --array=0-65 --time=30:00:00 --job-name=cubic_intervals_N7 "$@" "$launcher"
    exec sbatch --array=66-107 --time=18:00:00 --job-name=cubic_intervals_N4 "$@" "$launcher"
fi

dry_run=false
if [[ "${1:-}" == --dry-run ]]; then
    dry_run=true
    task_id="${2:?Usage: $0 --dry-run TASK_ID}"
else
    task_id="${SLURM_ARRAY_TASK_ID:?Use --submit or --dry-run TASK_ID.}"
fi
if [[ ! "$task_id" =~ ^(0|[1-9][0-9]{0,2})$ ]] || (( task_id > 107 )); then
    echo 'Expected a task ID in 0–107.' >&2
    exit 2
fi

betas=(0.2 0.5 1 1.5 2 2.5 3 3.5 4 4.5 5)
zero_steps=(0.8 0.8 0.8 0.8 0.75 0.75 0.7 0.7 0.65 0.65 0.6)
# Preserve the task order of the previous Tmax=8 launcher.
if (( task_id < 66 )); then
    size=7 first_task=0 first_beta=0
else
    size=4 first_task=66 first_beta=4
fi
case_index=$(( (task_id - first_task) % 6 ))
beta_index=$(( first_beta + (task_id - first_task) / 6 ))
beta="${betas[beta_index]}"

plan="$script_dir/Timing/cubic_beta_sweep/sample_plan_pcn_n${size}_tmax8.tsv"
row="$(awk -F '\t' -v size="$size" -v index_in_size="$case_index" '
    $1 ~ ("_N=" size "_") && count++ == index_in_size { print; exit }
' "$plan")"
IFS=$'\t' read -r config physical_case symmetry field amplitude samples prep_samples prep_limit \
    _ _ _ _ _ _ _ status burn_in real_limit <<< "${row%$'\r'}"
replicas=8
if [[ "$status" != ready || ! "$samples" =~ ^[1-9][0-9]*$ ]] ||
   (( samples % replicas != 0 || samples / replicas < 4 )); then
    echo "Missing or incompatible sample plan row for task $task_id in $plan." >&2
    exit 1
fi
if [[ ! -r "$script_dir/Configuration_Data/CubicLattice/$config.hdf5" ]]; then
    echo "Missing cubic lattice configuration: $config." >&2
    exit 1
fi

sign=AFM
[[ "$config" != *J=-* ]] || sign=FM
case_args=()
mh_step=0.7
case "$physical_case" in
    zero)
        mh_step="${zero_steps[beta_index]}"
        ;;
    hz0p5)
        case_args+=("--${field}=${amplitude}")
        if [[ "$sign" == AFM ]]; then
            symmetry=D
            case_args+=(--initialStaggeredMoment=0.005 --initialMomentAxis=x)
        fi
        ;;
    ordering)
        physical_case=seeded
        seed_type=Staggered
        [[ "$sign" != FM ]] || seed_type=Uniform
        case_args+=("--initial${seed_type}Moment=${amplitude}" --initialMomentAxis=z)
        ;;
    *)
        echo "Unknown sample plan case: $physical_case." >&2
        exit 1
        ;;
esac

ranks="${SLURM_NTASKS:-16}"
executable="${KELDYSH_EXECUTABLE:-$script_dir/executable_DOUBLE.out}"
if [[ "$ranks" != 16 ]]; then
    echo 'The inherited sample budgets are for 16 MPI ranks.' >&2
    exit 1
fi
[[ "$executable" == /* ]] || executable="$PWD/$executable"

project="Cubic_interval_averaging_Tmax8/${sign}/${physical_case}"
args=(
    --config="$config" --project=CubicLattice --dstproject="$project"
    --spinspinmodel=ISO --beta="$beta" --cstype="$symmetry"
    --numImagTimeSteps=50 --numRealTimeSteps=120 --Tmax=8
    --realTimeSubsteps=1 --timeTranslationInvariant=true
    --samplingStrategy=independent --preparationSamplingStrategy=pcn
    --mhStepSize="$mh_step" --mhBurnIn="$burn_in"
    --intervalCount=2 --intervalReplicas="$replicas" --intervalLambda=50
    --numSamplesPerSet=1 --numBlocks=32
    --numSamplesPerCore="$samples" --preparationSamplesPerCore="$prep_samples"
    --iterlimit="$real_limit" --preparationIterlimit="$prep_limit" --reliterror=5
    "${case_args[@]}"
)
if "$dry_run"; then
    printf '%q ' mpirun -n "$ranks" "$executable" "${args[@]}"
    printf '\n'
    exit 0
fi
[[ -x "$executable" ]] || { echo "Build the updated solver first: $executable." >&2; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLAZE_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
cd "$script_dir"

status=0
mpirun -n "$ranks" "$executable" "${args[@]}" || status=$?
if (( status == 3 )); then
    echo 'Saved unconverged real-time output (iteration limit or unstable estimate).'
    exit 0
elif (( status == 2 )); then
    echo 'Preparation failed to converge. Real-time sampling did not start.' >&2
fi
exit "$status"
