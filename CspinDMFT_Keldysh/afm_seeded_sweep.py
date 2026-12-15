#!/usr/bin/env python3
"""Benchmark and launch updated AFM configurations with staggered moment seeds."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import time

from benchmark_cubic_sweep import duration

ROOT = Path(__file__).resolve().parent
TIMING = ROOT / "Timing/afm_seeded"
BETAS = (.2, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5)
CASES = {"field_x": ("D", "x", .5), "zero_z": ("C", "z", 0.)}
DEFAULT_MH_STEP_SIZE = 0.3


def common(size, case, beta, mh_step_size=DEFAULT_MH_STEP_SIZE):
    symmetry, axis, field = CASES[case]
    return [
        f"--config=Cubic_3D_N={size}_NN_J=0.40825", "--project=CubicLattice",
        "--spinspinmodel=ISO", f"--cstype={symmetry}", f"--beta={beta}",
        f"--unifield={field}", "--initialStaggeredMoment=0.005",
        f"--initialMomentAxis={axis}", "--numImagTimeSteps=50",
        "--numRealTimeSteps=120", "--Tmax=8", "--realTimeSubsteps=1",
        "--timeTranslationInvariant=true", "--samplingStrategy=pcn",
        f"--mhStepSize={mh_step_size}", "--numSamplesPerSet=1", "--numBlocks=32",
    ]


def benchmark(executable):
    TIMING.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "BLAZE_NUM_THREADS"):
        env[key] = "1"
    fingerprint = hashlib.sha256(executable.read_bytes()).hexdigest()
    rows = []
    for size in (2, 4):
        config = ROOT / f"Configuration_Data/CubicLattice/Cubic_3D_N={size}_NN_J=0.40825.hdf5"
        config_hash = hashlib.sha256(config.read_bytes()).hexdigest()
        for case in CASES:
            measurements = []
            for samples in (4, 8):
                logpath = TIMING / f"N{size}_{case}_samples{samples}.log"
                command = [str(executable), *common(size, case, 5), "--noselfcons",
                           "--mhBurnIn=4", f"--numSamplesPerCore={samples}",
                           f"--preparationSamplesPerCore={samples}", "--seed=613",
                           "--dstproject=Timing_afm_seeded",
                           f"--fileext=_N{size}_{case}_samples{samples}"]
                print(f"Benchmark N={size} {case}, samples={samples}", flush=True)
                start = time.monotonic()
                with logpath.open("w") as stream:
                    subprocess.run(command, cwd=ROOT, env=env, stdout=stream,
                                   stderr=subprocess.STDOUT, check=True, timeout=1800)
                log = logpath.read_text()
                measurements.append({
                    "samples": samples, "elapsed": time.monotonic() - start,
                    "initialization": duration(log, "initialization"),
                    "real": duration(log, "mixed real-time sampling"),
                    "prep": duration(log, "Matsubara sampling"),
                    "real_setup": duration(log, "joint field distribution"),
                    "prep_setup": duration(log, "Matsubara field distribution"),
                    "command": command,
                })
            row = {"size": size, "case": case, "executable_sha256": fingerprint,
                   "config_sha256": config_hash, "measurements": measurements}
            rows.append(row)
            (TIMING / "measurements.json").write_text(json.dumps(rows, indent=2) + "\n")
    make_plan(rows)


def make_plan(rows):
    plan = []
    for row in rows:
        a, b = row["measurements"]
        size = row["size"]
        # Match the previous 18-hour allocations, factor-two timing allowance,
        # 20% wall-time reserve, and preparation count near one tenth of production.
        hours = 18
        budget = .8 * hours * 3600
        costs = {}
        for stage in ("real", "prep"):
            slope = max((b[stage] - a[stage]) / 4, b[stage] / 12)
            overhead = max(0., a[stage] - 4 * slope, b[stage] - 8 * slope)
            # Four measured burn-in proposals extrapolated to 100 in production.
            costs[stage] = (2 * slope, 2 * overhead * 25)
        init = 2 * max(a["initialization"], b["initialization"])
        rs = 2 * max(a["real_setup"], b["real_setup"]) + costs["real"][1]
        ps = 2 * max(a["prep_setup"], b["prep_setup"]) + costs["prep"][1]

        def prep_count(count):
            return max(64, count // 10 // 32 * 32)

        def estimate(count):
            return init + 10 * (rs + costs["real"][0] * count) + 20 * (ps + costs["prep"][0] * prep_count(count))

        lo, hi = 2, max(2, math.ceil(budget / max(costs["real"][0], 1e-9) / 32))
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if estimate(mid * 32) <= budget:
                lo = mid
            else:
                hi = mid - 1
        count = lo * 32
        plan.append({"size": size, "case": row["case"], "samples": count,
                     "preparation_samples": prep_count(count), "hours": hours,
                     "estimated_seconds": round(estimate(count), 2),
                     "real_sample_seconds": costs["real"][0] / 2,
                     "preparation_sample_seconds": costs["prep"][0] / 2,
                     "status": "ready" if estimate(count) <= budget else "over_budget"})
    with (TIMING / "sample_plan.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, list(plan[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(plan)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", action="store_true")
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--task", type=int)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--ranks", type=int, default=16)
    parser.add_argument("--mh-step-size", type=float, default=DEFAULT_MH_STEP_SIZE,
                        help="pCN proposal step size for a sweep task (default: %(default)s)")
    parser.add_argument("--executable", type=Path, default=ROOT / "executable_DOUBLE.out")
    args = parser.parse_args()
    executable = args.executable.resolve()
    if args.plan_only:
        make_plan(json.loads((TIMING / "measurements.json").read_text()))
        return
    if args.benchmark:
        benchmark(executable)
        return
    if args.task is None or not 0 <= args.task < 44:
        parser.error("--task must be in 0..43 (11 betas times four configurations)")
    rows = list(csv.DictReader((TIMING / "sample_plan.tsv").open(), delimiter="\t"))
    if len(rows) != 4:
        raise RuntimeError("Expected four N=2,4 seeded AFM configurations in sample plan")
    row = rows[args.task % 4]
    if row["status"] != "ready":
        raise RuntimeError(f"Timing plan is {row['status']}")
    if args.ranks < 1:
        parser.error("--ranks must be positive")
    if not 0 < args.mh_step_size <= 1:
        parser.error("--mh-step-size must be in (0, 1]")
    size, case = int(row["size"]), row["case"]
    destination = "Cubic_AFM_seeded_Tmax8"
    if args.mh_step_size != DEFAULT_MH_STEP_SIZE:
        destination += f"_mh{args.mh_step_size}"
    command = ["mpirun", "-n", str(args.ranks), str(executable),
               *common(size, case, BETAS[args.task // 4], args.mh_step_size), "--mhBurnIn=100",
               f"--numSamplesPerCore={row['samples']}",
               f"--preparationSamplesPerCore={row['preparation_samples']}",
               "--iterlimit=10", "--preparationIterlimit=20", "--reliterror=5",
               f"--dstproject={destination}/N{size}/{case}"]
    print(" ".join(shlex.quote(argument) for argument in command), flush=True)
    if not args.dry_run:
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "BLAZE_NUM_THREADS"):
            os.environ[key] = "1"
        result = subprocess.run(command, cwd=ROOT)
        raise SystemExit(result.returncode)


if __name__ == "__main__":
    main()
