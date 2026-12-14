"""Run checkpointed conditions from the repository root with up to two R workers."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("store", type=Path)
parser.add_argument("cohort", choices=("development", "validation", "empirical"))
parser.add_argument("--workers", type=int, choices=(1, 2), default=1)
args = parser.parse_args()
root = Path(__file__).parent
store = args.store.resolve()
if args.cohort != "development" and not (store / "frozen.rds").is_file():
    parser.error("Freeze a development calibration before running validation.")
with (store / f"jobs-{args.cohort}.csv").open() as job_file:
    jobs = list(csv.DictReader(job_file))
jobs.sort(key=lambda job: (int(job["order"]), min(float(job["cost"]), float(job["total"]))))

env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1")

def run(job):
    condition = job["id"]
    if (store / f"{condition}.rds").exists():
        return
    active = store / f"{condition}.active"
    active.unlink(missing_ok=True)
    rss_peak = {}
    start = time.monotonic()
    with (store / f"{condition}.log").open("a") as log:
        process = subprocess.Popen(
            ["Rscript", str(root / "condition.R"), str(store), args.cohort, condition],
            stdout=log, stderr=subprocess.STDOUT, env=env,
        )
        while process.poll() is None:
            try:
                profile = active.read_text().strip()
                rss = subprocess.check_output(
                    ["ps", "-o", "rss=", "-p", str(process.pid)], text=True,
                    stderr=subprocess.DEVNULL,
                )
                if profile and rss.strip():
                    tag, budget = profile.split(",")
                    key = (tag, budget)
                    rss_peak[key] = max(rss_peak.get(key, 0), int(rss) / 1024)
            except (FileNotFoundError, subprocess.CalledProcessError, ValueError):
                pass
            time.sleep(.25)
    with (store / f"{condition}-rss.csv").open("a") as profile_file:
        writer = csv.writer(profile_file)
        if profile_file.tell() == 0:
            writer.writerow(("task", "budget", "peak_sampled_rss_MiB"))
        writer.writerows((tag, budget, peak) for (tag, budget), peak in rss_peak.items())
    print(f"{condition},{process.returncode},{time.monotonic() - start:.2f}", flush=True)

if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for _ in pool.map(run, jobs):
            pass
