#!/bin/sh
set -eu

root=docs/adaptive-sampling/information-budget/independent-validation
store=$1
cohort=$2
output=$3
workers=${4:-2}

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1

Rscript "$root/profile.R" "$store" "$cohort"
python3 "$root/run.py" "$store" "$cohort" --workers "$workers"
Rscript "$root/report.R" "$store" "$cohort" "$output"
