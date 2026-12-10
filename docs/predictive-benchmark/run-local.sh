#!/bin/sh
# From the package root. The result folder and package library can be external.
set -eu
dataset=$1
out=$2
workers=${3:-1}
cores=${4:-1}
mkdir -p "$out"
orders="2 3 5 8"
if [ "$dataset" = dune ]; then orders="2 3 5"; fi
for order in $orders; do
  Rscript -e 'source("docs/predictive-benchmark/run.R")' "$dataset" "$out" "$order" 30 "$workers" "$cores" \
    > "$out/$dataset-order-$order.log" 2>&1
done
