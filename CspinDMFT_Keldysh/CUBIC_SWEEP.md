# Cubic-lattice beta sweep

From the repository root on the cluster, with the usual solver executable built:

```sh
bash CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh --submit
```

This creates the log directory before submission and submits three arrays of
66 jobs, one per cluster size. Each job uses 16 MPI ranks on one node in the
`long` partition, with one thread and 4 GB per rank. The wall-time limit is
18 hours for N=2 and N=4, and 30 hours for N=7.

The **198 jobs** cover N=2,4,7, both signs of J=1/sqrt(6), three field cases,
and beta=0.2,0.5,1,1.5,2,2.5,3,3.5,4,4.5,5.

Positive J is AFM. The selected configuration filenames round the coupling
to 0.40825, but the files contain the unrounded value. They are not modified.

| Case | Symmetry | FM field | AFM field |
|---|---|---|---|
| `zero` | A | uniform 0 | uniform 0 |
| `hz0p5` | C | uniform 0.5 | uniform 0.5 |
| `ordering` | C | uniform 0.005 | staggered 0.005 |

Both local and bath models are ISO. The real grid has 150 intervals up to
Tmax=10 (151 stored points); the imaginary grid has 50 intervals (51 points).
Evolution uses one staggered Strang step per real interval. Both stages use
joint Matsubara pCN with proposal step size 0.3. Burn-in runs after every field
update. The iteration convergence threshold is 5, and preparation must
converge before real time starts.

Results go to `Data/Cubic_beta_sweep_pcn/{FM,AFM}/{zero,hz0p5,ordering}`.
Filenames match the existing data: model, configuration, beta, and nonzero
field only, for example
`spinmodel=ISO__config=Cubic_3D_N=2_NN_J=-0.40825__beta=1.hdf5` or
`spinmodel=ISO__config=Cubic_3D_N=4_NN_J=0.40825__beta=1__stagfield=0.005.hdf5`.
Grid and sample counts remain in the HDF5 parameters. Reaching the real-time
iteration cap saves under `NOT_CONVERGED` and is treated as a completed batch
job. Preparation failure prevents real-time execution and exits with an error.

## Timings and sample counts

The [pCN sample plan](Timing/cubic_beta_sweep/sample_plan_pcn.tsv) budgets for
both stages reaching their iteration limits. Counts are per rank and per
iteration. All 16 ranks sample in parallel.

| Sites / symmetry | Real samples | Preparation samples | Burn-in steps | Preparation / real-time iteration caps | Estimated hours |
|---|---:|---:|---:|---:|---:|
| 2 / A | 252,288 | 25,216 | 100 | 20 / 10 | 12.0 |
| 2 / C | 83,776 | 8,320 | 100 | 20 / 10 | 12.0 |
| 4 / A | 19,840 | 1,984 | 100 | 20 / 10 | 12.0 |
| 4 / C | 8,064 | 768 | 100 | 20 / 10 | 12.0 |
| 7 / A | 88 | 8 | 100 | 20 / 10 | 19.1 |
| 7 / C | 40 | 8 | 100 | 20 / 10 | 19.8 |

The baseline comes from 179 previous independent-sampling cluster files under
`Data/Cubic_beta_sweep/` with the production grids and 16 ranks. For each stage,
the estimate divides each job's longest recorded iteration by its per-rank
sample count and takes the 90th percentile by size and symmetry. The real-time
estimate uses the 154 jobs that reached that stage. This baseline includes the
cluster's iteration setup and communication.

Paired one-rank laptop probes used the full grid at beta=0.2 and 5 for N=2/4,
and 50 imaginary intervals with a shorter real-time grid at beta=5 for N=7.
The real-time timing multipliers for A/C are 1.25/2.05 at N=2, 1.15/1.20 at
N=4, and 1.10/1.10 at N=7. The preparation rate adds 10% to the cluster
baseline. The plan adds burn-in and pCN row-space setup per iteration, plus a
one-time allowance.
Using the plan columns, each stage costs its iteration cap times the sum of
its sample count times its sample rate and its pCN overhead. Add
`initialization_seconds` once.

The N=7 sample counts leave considerable uncertainty in statistical accuracy.

The old independent sample plans and `benchmark_cubic_sweep.py` remain
available for reproducing the independent runs. The missing-output wrapper
continues to use its original independent plan.

## Inspection and subsets

```sh
bash CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh --dry-run 0
# All eighteen field/config cases at beta=0.2
bash CspinDMFT_Keldysh/slurm_cubic_beta_sweep.sh --submit --array=0-17
```

Jobs are ordered by beta, then by the eighteen rows of the sample plan.
Task 0 uses beta=0.2 and plan row 1. Task 18 uses beta=0.5 and plan row 1.
Task 197 uses beta=5 and plan row 18. An explicit array selection or direct
`sbatch` submission uses the 30-hour default so the same array can include
N=7 jobs. Slurm options such as `--time=18:00:00` for a smaller-cluster subset
may be passed after `--submit`. `KELDYSH_EXECUTABLE` optionally selects
another cluster-built executable.

## Sweep to Tmax=8

```sh
bash CspinDMFT_Keldysh/slurm_cubic_tmax8.sh --submit
bash CspinDMFT_Keldysh/slurm_cubic_tmax8.sh --dry-run 66
```

The launcher submits 108 pCN jobs across two Slurm arrays. Tasks 0–65 cover
N=7 at all eleven beta values and request 30 hours. Tasks 66–107 cover N=4
at beta=2,2.5,3,3.5,4,4.5,5 and request 18 hours. Each beta includes both
coupling signs and all three field cases. Both arrays use 120 real-time
intervals with step size `1/15` up to Tmax=8. Direct `sbatch` submission
or an explicit `--array` uses the 30-hour default, with `--time` available
as an override.

### Seven-spin runs

```sh
bash CspinDMFT_Keldysh/slurm_cubic_n7_tmax8.sh --submit
bash CspinDMFT_Keldysh/slurm_cubic_n7_tmax8.sh --dry-run 0
```

The array contains 66 jobs covering both signs, all three field cases, and
the eleven beta values. It requests 30 hours per job, with a real-time grid
of 120 intervals and 121 stored points up to Tmax=8. The step size is
`8/120 = 10/150 = 1/15`. Preparation uses 50 intervals and eight samples
per rank. Results go to
`Data/Cubic_beta_sweep_pcn_Tmax8/{FM,AFM}/{zero,hz0p5,ordering}`.

| Field case | Previous real samples per rank | Tmax=8 real samples per rank | Estimated hours at iteration limits |
|---|---:|---:|---:|
| Zero | 88 | 104 | 19.2 |
| Nonzero | 40 | 48 | 20.1 |

The [Tmax=8 sample plan](Timing/cubic_beta_sweep/sample_plan_pcn_n7_tmax8.tsv)
uses the original cluster timing budget. In matched one-rank FM pCN probes
at beta=0.2, the four-sample real-time sampling phase fell from 73.7 to
62.6 seconds at zero field and from 145.3 to 123.9 seconds at field 0.5.
These probes used zero burn-in to measure the cost of sampling. The plan
scales the original real-time sample rates by 0.85, rounds counts to
multiples of eight for pCN blocking, and retains the original preparation,
burn-in, and setup allowances. Actual cluster runtime also depends on how
many self-consistency iterations the run needs.

### Four-spin runs

| Field case | Previous real samples per rank | Tmax=8 real samples per rank | Preparation samples per rank | Estimated hours at iteration limits |
|---|---:|---:|---:|---:|
| Zero | 19,840 | 23,616 | 1,984 | 12.0 |
| Nonzero | 8,064 | 10,080 | 768 | 12.0 |

The [four-spin sample plan](Timing/cubic_beta_sweep/sample_plan_pcn_n4_tmax8.tsv)
uses matched one-rank pCN timings at beta=5. The 256-sample real-time phase
fell from 10.84 to 9.02 seconds in the serial zero-field pair. The uniform
and ordering-field pairs both took about 80% of their original sampling
time. The plan applies rate multipliers of 0.84 and 0.80, respectively, and
rounds the sample counts to multiples of 32 for pCN blocking. The estimates
retain the original preparation, burn-in, and setup allowances.

## Sweep with real-time interval averaging

Build the updated solver on the cluster, then run from the repository root.

```sh
bash CspinDMFT_Keldysh/slurm_cubic_interval_averaging.sh --dry-run 0
bash CspinDMFT_Keldysh/slurm_cubic_interval_averaging.sh --submit
```

The launcher repeats the N=4 and N=7 cases from the Tmax=8 cubic pCN sweep.
At each size and beta, it runs FM and AFM in unseeded zero field
(symmetry A), and in zero field with a `0.005` initial z moment
(symmetry C, uniform for FM and staggered for AFM). The uniform `h_z=0.5`
jobs use symmetry C for FM and symmetry D with a staggered initial x
moment of `0.005` for AFM.

| Tasks | Sites | Beta values | Jobs | Wall time | Real/preparation paths per rank, zero | Real/preparation paths per rank, field or seed |
|---|---:|---|---:|---:|---:|---:|
| 0–65 | 7 | All 11 | 66 | 30 h | 104 / 8 | 48 / 8 |
| 66–107 | 4 | 2, 2.5, 3, 3.5, 4, 4.5, 5 | 42 | 18 h | 23,616 / 1,984 | 10,080 / 768 |

All 11 denotes beta = 0.2, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5 and 5.
Each of the 108 jobs uses 16 MPI ranks, 50 imaginary-time intervals,
and 120 real-time intervals.
The iteration caps are 20 for preparation and 10 for real time.

Matsubara preparation uses pCN with 100 burn-in proposals per iteration.
The proposal step is 0.7 with an applied field or a seed. In unseeded zero
field it is 0.8 through beta=1.5, 0.75 at 2 and 2.5, 0.7 at 3 and 3.5,
0.65 at 4 and 4.5, and 0.6 at 5. Real time uses independent sampling
with two intervals, eight replicas per group and a penalty of 50.

The requested wall times and sample counts come from the original sweeps.
Actual runtimes for the new estimator on the cluster are unmeasured.
Explicit `--array` selections use the script's 30-hour default, which
can be overridden with `--time`. Output is stored in
`Data/Cubic_interval_averaging_Tmax8/{FM,AFM}/{zero,hz0p5,seeded}`.
