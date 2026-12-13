"""Run from the repository root with the revised multisite installed."""
import concurrent.futures
import csv
import os
from pathlib import Path
import re
import subprocess

root = Path(__file__).resolve().parent
budgets = [10000, 50000, 100000, 500000, 1000000]
dimensions = [7, 17, 39]
methods = ["Whole-sample exact", "Streaming exact", "Streaming exact with incumbents",
           "Streaming radius", "PCA 3", "PCA 5", "PCA 8"]

def run(cell):
    method, dimension, budget = cell
    mac = os.uname().sysname == "Darwin"
    cmd = ["/usr/bin/time", "-l" if mac else "-v", "Rscript",
           str(root / "updates.R"), method, str(dimension), str(budget)]
    env = dict(os.environ, VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    proc = subprocess.run(cmd, check=True, text=True, capture_output=True, env=env)
    seconds, indicators, distances = proc.stdout.rstrip("\n").split("\t")
    if mac:
        mem = re.search(r"(\d+)\s+maximum resident set size", proc.stderr)
    else:
        mem = re.search(r"Maximum resident set size \(kbytes\):\s+(\d+)", proc.stderr)
    mb = int(mem[1]) / (1024 ** (2 if mac else 1))
    print(method, dimension, budget, seconds, round(mb), flush=True)
    return dict(method=method, dimensions=dimension, budget=budget, seconds=float(seconds),
                peak_memory_mb=round(mb, 3)), indicators, [
                    float(x) for x in distances.split(",")] if distances else []

cells = [(m, d, b) for d in dimensions for b in budgets for m in methods]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    results = list(pool.map(run, cells))
for start in range(0, len(results), len(methods)):
    block = results[start:start+len(methods)]
    assert all(x[1] == block[0][1] for x in block), block[0][0]
    for candidate in block[1:3]:
        assert max(abs(x-y) for x,y in zip(block[0][2], candidate[2])) < 1e-10
with (root / "benchmark-results.csv").open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(results[0][0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(x[0] for x in results)
