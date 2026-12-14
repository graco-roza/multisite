"""Fit profiled conditions, keeping at most one higher-order condition active."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("store", type=Path)
parser.add_argument("cohort", choices=("calibration", "validation", "empirical"))
parser.add_argument("--workers", type=int, choices=(1, 2), default=1)
parser.add_argument("--lane", choices=("all", "lower", "higher"), default="all")
args = parser.parse_args()
root = Path(__file__).parent
store = args.store.resolve()
if args.cohort != "calibration" and not (store / "frozen.rds").is_file():
    parser.error("Freeze a calibration before running an independent cohort.")
subprocess.run(["Rscript", str(root / "inventory.R"), str(store), args.cohort], check=True)
with (store / f"jobs-{args.cohort}.csv").open() as job_file:
    jobs = list(csv.DictReader(job_file))
if args.lane == "lower":
    jobs = [job for job in jobs if int(job["order"]) <= 3]
elif args.lane == "higher":
    jobs = sorted((job for job in jobs if int(job["order"]) > 3),
                  key=lambda job: int(job["order"]))
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1")


def fit(job):
    key = f'{job["community"]}-k{job["order"]}'
    if (store / "results" / f"{key}.rds").exists():
        return
    stdout = store / "condition-logs"
    stdout.mkdir(parents=True, exist_ok=True)
    tag = store / "fits" / key / "active"
    tag.unlink(missing_ok=True)
    peak = {}
    start = time.monotonic()
    with (stdout / f"{key}.log").open("a") as log:
        proc = subprocess.Popen(
            ["Rscript", str(root / "fit.R"), str(store), job["community"], job["order"]],
            stdout=log, stderr=subprocess.STDOUT, env=env,
        )
        while proc.poll() is None:
            try:
                line = tag.read_text().strip()
                rss = subprocess.check_output(
                    ["ps", "-o", "rss=", "-p", str(proc.pid)], text=True,
                    stderr=subprocess.DEVNULL,
                )
                if line and rss.strip():
                    task, budget = line.split(",")
                    peak[(task, budget)] = max(peak.get((task, budget), 0), int(rss) / 1024)
            except (FileNotFoundError, subprocess.CalledProcessError, ValueError):
                pass
            time.sleep(.5)
    with (stdout / f"{key}-rss.csv").open("a") as output:
        writer = csv.writer(output)
        if output.tell() == 0:
            writer.writerow(("task", "budget", "peak_sampled_rss_MiB"))
        writer.writerows((task, budget, mem) for (task, budget), mem in peak.items())
    print(f"{key},{proc.returncode},{time.monotonic() - start:.2f}", flush=True)
    if proc.returncode:
        with (stdout / "failed-conditions.csv").open("a") as output:
            csv.writer(output).writerow((key, proc.returncode))


def lane(items):
    for job in items:
        fit(job)


if args.workers == 1:
    lane(jobs)
else:
    with ThreadPoolExecutor(max_workers=2) as pool:
        lower = pool.submit(lane, [job for job in jobs if int(job["order"]) <= 3])
        higher = pool.submit(lane, [job for job in jobs if int(job["order"]) > 3])
        lower.result()
        higher.result()
