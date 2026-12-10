"""Run the EPA adaptive cross-validation benchmark on POSIX and measure process-tree RSS."""
import argparse
import csv
from pathlib import Path
import subprocess
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("--cores", type=int, default=6)
args = parser.parse_args()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=True)
script = Path(__file__).with_name("epa.R")


def tree_rss(root):
    processes = subprocess.check_output(["ps", "-axo", "pid=,ppid=,pgid=,rss="], text=True)
    by_parent = {}
    memory = {}
    members = {root}
    for row in processes.splitlines():
        pid, parent, group, rss = map(int, row.split())
        by_parent.setdefault(parent, []).append(pid)
        memory[pid] = rss
        if group == root:
            members.add(pid)
    stack = list(members)
    while stack:
        for child in by_parent.get(stack.pop(), []):
            if child not in members:
                members.add(child)
                stack.append(child)
    return sum(memory.get(pid, 0) for pid in members) * 1024


peak = 0
with (out / "benchmark.log").open("w") as log:
    proc = subprocess.Popen(
        ["Rscript", str(script), str(out), str(args.cores)],
        stdout=log, stderr=subprocess.STDOUT, start_new_session=True
    )
    start = time.monotonic()
    while proc.poll() is None:
        peak = max(peak, tree_rss(proc.pid))
        time.sleep(0.5)
    elapsed = time.monotonic() - start
    code = proc.wait()
with (out / "resources.csv").open("w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["cores", "elapsed_seconds", "peak_process_tree_rss_bytes", "exit_status"])
    writer.writerow([args.cores, round(elapsed, 2), peak, code])
raise SystemExit(code)
