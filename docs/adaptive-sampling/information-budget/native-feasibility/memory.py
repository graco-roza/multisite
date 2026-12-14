"""Measure public MS-GDUM fit peak RSS through the operating system."""
import csv
import os
import platform
from pathlib import Path
import re
import subprocess
import sys

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
root = Path(__file__).parent
mac = platform.system() == "Darwin"
time_flag = "-l" if mac else "-v"
rss_pattern = (r"^\s*(\d+)\s+maximum resident set size" if mac else
               r"Maximum resident set size \(kbytes\):\s*(\d+)")
factor = 1 if mac else 1024
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1")
cases = [
    (80, 2, 3, 0, "baseline"),
    (80, 2, 3, 20000, "random"),
    (80, 2, 3, 82160, "exact"),
    (180, 10, 3, 0, "baseline"),
    (180, 10, 3, 20000, "random"),
    (180, 10, 3, 100000, "random"),
    (180, 10, 3, 1000000, "random"),
    (180, 10, 8, 100000, "random"),
    (180, 10, 8, 1000000, "random"),
]
header = [
    "sites", "predictors", "order", "requested_sets", "sampling", "replicate",
    "actual_sets", "compact", "converged", "fit_seconds", "peak_rss_bytes",
]
with (out / "fit-memory.csv").open("w") as stream:
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(header)
    for case in cases:
        for repetition in (1, 2):
            key = "-".join(map(str, (*case, repetition)))
            proc = subprocess.run(
                ["/usr/bin/time", time_flag, "Rscript", str(root / "memory-fit.R"),
                 *map(str, (*case, repetition))],
                env=env, text=True, capture_output=True,
            )
            (out / f"{key}.log").write_text(proc.stdout + proc.stderr)
            if proc.returncode:
                raise RuntimeError(f"{key} failed. See {out / (key + '.log')}")
            rss = re.search(rss_pattern, proc.stderr, re.MULTILINE)
            if rss is None:
                raise RuntimeError(f"No process RSS in {key}.")
            values = next(csv.reader([proc.stdout.strip()]))
            writer.writerow([*values, int(rss[1]) * factor])
            stream.flush()
            print(key, rss[1], flush=True)
