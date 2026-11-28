#!/usr/bin/env bash
set -euo pipefail
phase=docs/experimental/spatiotemporal/phase6_validation
for stage in 01_screen 02_main 03_reference 04_orders 05_legacy 05_selection 06_lakes 07_figures 08_diagnostics 09_cancellation_baseline 10_checks; do
  Rscript "$phase/scripts/$stage.R"
done
