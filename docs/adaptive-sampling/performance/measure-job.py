"""Measure simultaneous peak RSS for an R command and its worker processes."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

destination = Path(sys.argv[1])
command = sys.argv[2:]
env = dict(os.environ, VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           OMP_NUM_THREADS="1")
start = time.monotonic()
peak = parent_peak = workers_peak = 0
log_path = destination.with_suffix(".log")
worker_pids = set()
offset = 0
with log_path.open("w") as log, log_path.open() as monitor:
    job = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
    while job.poll() is None:
        snapshot = subprocess.check_output(["ps", "-ax", "-o", "pid=,ppid=,rss="], text=True)
        processes = [tuple(map(int, row.split())) for row in snapshot.splitlines()]
        # Some PSOCK launches become children of init instead of R.
        monitor.seek(offset)
        for line in monitor:
            worker_pids.update(int(p) for p in re.findall(r"starting worker pid=(\d+)", line))
        offset = monitor.tell()
        family = {job.pid, *worker_pids}
        while True:
            new = {pid for pid, ppid, _ in processes if ppid in family} - family
            if not new:
                break
            family.update(new)
        parent = sum(rss for pid, _, rss in processes if pid == job.pid)
        workers = sum(rss for pid, _, rss in processes if pid in family and pid != job.pid)
        peak = max(peak, parent + workers)
        parent_peak = max(parent_peak, parent)
        workers_peak = max(workers_peak, workers)
        time.sleep(0.5)
result = dict(seconds=time.monotonic() - start, peak_family_MiB=peak / 1024,
              peak_parent_MiB=parent_peak / 1024, peak_workers_MiB=workers_peak / 1024,
              exit_code=job.returncode)
destination.with_suffix(".json").write_text(json.dumps(result, indent=2) + "\n")
sys.exit(job.returncode)
