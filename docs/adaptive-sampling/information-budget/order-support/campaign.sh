#!/bin/sh
set -eu

root=docs/adaptive-sampling/information-budget/order-support
store=$1
cohort=$2
output=$3
mkdir -p "$store"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1

Rscript "$root/run.R" "$store" "$cohort" pilot
for pilot in "$store"/"$cohort"-*-pilot.rds; do
  case_id=${pilot##*/}
  case_id=${case_id%-pilot.rds}
  if [ -f "$store/$case_id-result.rds" ]; then
    continue
  fi
  if ! Rscript "$root/run.R" "$store" "$cohort" "$case_id"; then
    printf '%s\n' "$case_id" >> "$store/$cohort-failed-processes.txt"
  fi
done
Rscript "$root/report.R" "$store" "$cohort" "$output"
