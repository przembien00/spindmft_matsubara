#!/usr/bin/env bash
# 6 configurations x 3 field cases x 11 beta values = 198 pCN jobs.
# Recommended submission (creates logs before Slurm opens its output files):
#   bash CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh --submit
# A single array uses the 30-hour limit so it can include seven-spin jobs.
# Inspect a command without running it:
#   bash CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh --dry-run 0
#SBATCH --job-name=cluster_keldysh_cubic_pcn
#SBATCH --array=0-197
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --partition=long
#SBATCH --mem-per-cpu=3G
#SBATCH --time=30:00:00
#SBATCH --output=logs/slurm_%x_%A_%a.out
#SBATCH --error=logs/slurm_%x_%A_%a.err

set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# Slurm executes a copy from its spool directory, not the original script path.
if [[ ! -f "${script_dir}/benchmark_cubic_sweep.py" && -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    if [[ -f "${SLURM_SUBMIT_DIR}/CspinDMFT_Keldysh/benchmark_cubic_sweep.py" ]]; then
        script_dir="${SLURM_SUBMIT_DIR}/CspinDMFT_Keldysh"
    elif [[ -f "${SLURM_SUBMIT_DIR}/benchmark_cubic_sweep.py" ]]; then
        script_dir="${SLURM_SUBMIT_DIR}"
    else
        echo "Cannot find CspinDMFT_Keldysh under ${SLURM_SUBMIT_DIR}." >&2
        exit 1
    fi
fi
sampling_strategy="${KELDYSH_SAMPLING_STRATEGY:-pcn}"
case "$sampling_strategy" in
    pcn)
        plan_name=sample_plan_pcn.tsv
        sweep_name=Cubic_beta_sweep_pcn
        sizes=(2 4 7)
        ;;
    independent)
        plan_name=sample_plan.tsv
        sweep_name=Cubic_beta_sweep
        sizes=(2 4 7 8)
        ;;
    *) echo "Unknown sampling strategy: $sampling_strategy" >&2; exit 1 ;;
esac
plan="${SAMPLE_PLAN:-${script_dir}/Timing/cubic_beta_sweep/${plan_name}}"
[[ "$plan" == /* ]] || plan="$PWD/$plan"
[[ -r "$plan" ]] || { echo "Missing sample plan: $plan" >&2; exit 1; }
total_cases=$(( $(wc -l < "$plan") - 1 ))
first_task_id="${KELDYSH_FIRST_TASK_ID:-0}"
betas=(0.2 0.5 1 1.5 2 2.5 3 3.5 4 4.5 5)
if [[ -n "${KELDYSH_BETAS:-}" ]]; then
    read -r -a betas <<< "$KELDYSH_BETAS"
fi
if [[ "${1:-}" == --submit ]]; then
    shift
    export SAMPLE_PLAN="$plan"
    mkdir -p "${script_dir}/logs"
    cd "${script_dir}"
    # Every size uses 4 GB/core; explicit subsets use the same directive.
    for option in "$@"; do
        if [[ "$option" == --array || "$option" == --array=* || "$option" == -a || "$option" == -a* ]]; then
            exec sbatch "$@" "${script_dir}/slurm_cubic_beta_sweep.sh"
        fi
    done
    for size in "${sizes[@]}"; do
        case_indices=()
        index=0
        while IFS=$'\t' read -r configuration rest; do
            [[ "$configuration" == config ]] && continue
            if [[ "$configuration" == *"_N=${size}_"* ]]; then
                case_indices+=("$index")
            fi
            index=$(( index + 1 ))
        done < "$plan"
        (( ${#case_indices[@]} )) || continue
        indices=()
        for beta_index in "${!betas[@]}"; do
            for case_index in "${case_indices[@]}"; do
                indices+=("$(( first_task_id + beta_index * total_cases + case_index ))")
            done
        done
        array_spec="$(IFS=,; echo "${indices[*]}")"
        time_limit=18:00:00
        if [[ "$sampling_strategy" == pcn && "$size" == 7 ]]; then
            time_limit=30:00:00
        fi
        sbatch --array="$array_spec" --time="$time_limit" --mem-per-cpu=4G \
            --job-name="cluster_keldysh_cubic_${sampling_strategy}_N${size}" "$@" \
            "${script_dir}/slurm_cubic_beta_sweep.sh"
    done
    exit 0
fi

dry_run=false
if [[ "${1:-}" == --dry-run ]]; then
    dry_run=true
    task_id="${2:?Usage: $0 --dry-run TASK_ID}"
else
    task_id="${SLURM_ARRAY_TASK_ID:?Use --submit or --dry-run TASK_ID}"
fi
last_task_id=$(( first_task_id + total_cases * ${#betas[@]} - 1 ))
[[ "$task_id" =~ ^[0-9]+$ ]] && (( task_id >= first_task_id && task_id <= last_task_id )) || {
    echo "Task ID must be an integer from $first_task_id through $last_task_id." >&2; exit 1;
}

plan_index=$(( task_id - first_task_id ))
beta="${betas[plan_index / total_cases]}"
row_index=$(( plan_index % total_cases + 2 ))
row="$(sed -n "${row_index}p" "$plan")"
IFS=$'\t' read -r config physical_case symmetry field amplitude samples prep_samples prep_limit estimate \
    _ _ _ _ _ _ status burn_in real_limit <<< "${row%$'\r'}"
if ! "$dry_run" && [[ "$status" != ready ]]; then
    echo "${config}/${physical_case}: sample plan status is '${status:-missing}'." >&2
    exit 1
fi
[[ "$samples" =~ ^[0-9]+$ && "$prep_samples" =~ ^[0-9]+$ && "$prep_limit" =~ ^[0-9]+$ ]] || {
    echo 'Invalid sample counts in plan.' >&2; exit 1;
}
[[ -f "${script_dir}/Configuration_Data/CubicLattice/${config}.hdf5" ]] || {
    echo "Missing configuration: $config" >&2; exit 1;
}
sign=AFM
[[ "$config" != *J=-* ]] || sign=FM
project="${KELDYSH_SWEEP_NAME:-$sweep_name}/${sign}/${physical_case}"
ranks="${SLURM_NTASKS:-16}"
executable="${KELDYSH_EXECUTABLE:-${script_dir}/executable_DOUBLE.out}"
[[ -x "$executable" ]] || { echo "Missing executable: $executable. Build the solver on the cluster first." >&2; exit 1; }
[[ "$ranks" -eq 16 ]] || { echo 'This plan is intended for 16 MPI ranks.' >&2; exit 1; }

# A sample count is PER RANK. Do not divide it by the number of ranks:
# all 16 ranks sample in parallel and jointly provide 16 times the statistics.
sampler_args=(--samplingStrategy="$sampling_strategy")
if [[ "$sampling_strategy" == pcn ]]; then
    [[ "$burn_in" =~ ^[0-9]+$ && "$real_limit" =~ ^[1-9][0-9]*$ ]] || {
        echo 'The pCN sample plan must specify burn-in and the real-time iteration limit.' >&2; exit 1;
    }
    sampler_args+=(--mhStepSize=0.3 --mhBurnIn="$burn_in")
else
    real_limit=10
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
export BLAZE_NUM_THREADS=1
args=(
    --config="$config" --project=CubicLattice --dstproject="$project"
    --spinspinmodel=ISO --beta="$beta" --cstype="$symmetry"
    --numImagTimeSteps=50 --numRealTimeSteps="${KELDYSH_REAL_TIME_STEPS:-150}" --Tmax="${KELDYSH_TMAX:-10}"
    --realTimeSubsteps=1 --timeTranslationInvariant=true
    "${sampler_args[@]}" --numSamplesPerSet=1 --numBlocks=32
    --numSamplesPerCore="$samples" --preparationSamplesPerCore="$prep_samples"
    --iterlimit="$real_limit" --preparationIterlimit="$prep_limit" --reliterror=5
)
# Match existing data names: no run suffix or redundant zero-field tag.
if [[ "$physical_case" != zero ]]; then
    args+=("--${field}=${amplitude}")
fi
echo "Task ${task_id}: ${config}, beta=${beta}, ${physical_case}; samples/rank=${samples}, preparation/rank=${prep_samples}"
echo "Timing estimate for up to ${prep_limit} preparation + ${real_limit} real-time iterations: ${estimate} seconds."
if "$dry_run"; then
    printf '%q ' mpirun -n "$ranks" "$executable" "${args[@]}"
    printf '\n'
    exit 0
fi
cd "$script_dir"
set +e
mpirun -n "$ranks" "$executable" "${args[@]}"
status=$?
set -e
if (( status == 3 )); then
    echo "Saved unconverged real-time output (iteration limit ${real_limit} or unstable estimate)."
    status=0
elif (( status == 2 )); then
    echo 'Preparation failed to converge; real-time stage was not started.' >&2
fi
exit "$status"
