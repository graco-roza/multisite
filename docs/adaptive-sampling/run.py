"""Run the EPA sampling benchmark with independent processes and OS peak RSS."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path
import subprocess
import sys
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("--workers", type=int, default=3)
parser.add_argument("--plan-only", action="store_true")
parser.add_argument("--fit-only", action="store_true")
parser.add_argument("--retry-only", action="store_true", help="rerun only failed fit jobs")
parser.add_argument("--smoke", action="store_true")
args = parser.parse_args()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=True)
script = Path(__file__).with_name("epa.R")
splits = [1] if args.smoke else range(1, 6)
if not hasattr(os, "wait4"):
    parser.error("This benchmark requires POSIX wait4() for process peak memory.")
if args.retry_only and args.plan_only:
    parser.error("--retry-only applies to model fitting.")


def run(job):
    stage, split, *rest = job
    key = "-".join(str(part) for part in job)
    status_path = out / (key + ".resources.csv")
    if status_path.exists():
        with status_path.open() as handle:
            if next(csv.DictReader(handle))["exit_status"] == "0":
                return 0
    start = time.monotonic()
    with (out / (key + ".log")).open("w") as log:
        proc = subprocess.Popen(
            ["Rscript", str(script), stage, str(out), str(split), *map(str, rest)],
            stdout=log, stderr=subprocess.STDOUT
        )
        _, status, usage = os.wait4(proc.pid, 0)
        code = os.waitstatus_to_exitcode(status)
        proc.returncode = code
    byte_factor = 1 if sys.platform == "darwin" else 1024
    with status_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["job", "elapsed_seconds", "peak_rss_bytes", "exit_status"])
        writer.writerow([key, time.monotonic() - start, usage.ru_maxrss * byte_factor, code])
    print(f"{key} finished with status {code}", flush=True)
    return code


with ThreadPoolExecutor(args.workers) as pool:
    if not (args.fit_only or args.retry_only):
        plans = list(pool.map(run, [("plan", rep) for rep in splits]))
        if any(plans):
            sys.exit("A selection stage failed. See the worker logs.")
    if not args.plan_only:
        tasks = set()
        for split in splits:
            for order in (2, 3, 5, 8):
                with (out / f"plan-{split}-{order}.csv").open() as handle:
                    for case in csv.DictReader(handle):
                        if not args.smoke or case["case"] == "fixed_3000":
                            tasks.add(("fit", split, order, int(float(case["size"])), case["engine"]))
        if args.retry_only:
            def failed_status(job):
                key = "-".join(str(part) for part in job)
                status_file = out / (key + ".resources.csv")
                if not status_file.exists():
                    return False
                with status_file.open() as handle:
                    return next(csv.DictReader(handle))["exit_status"] != "0"
            tasks = {job for job in tasks if failed_status(job)}
        # Start larger jobs first and keep resource usage bounded by --workers.
        failures = list(pool.map(run, sorted(tasks, key=lambda x: (-x[3], x[1], x[2], x[4]))))
        if any(failures):
            sys.exit(f"{sum(bool(code) for code in failures)} model jobs failed. See the worker logs.")
