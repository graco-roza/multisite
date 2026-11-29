#!/usr/bin/env bash
set -euo pipefail
phase=docs/experimental/spatiotemporal/phase8_dynamic_zeta
for stage in 01_math 02_screen 03_simulations 04_fish 05_empirical 06_budget 07_joint_reference 08_summaries 09_figures 10_checks; do
  Rscript "$phase/scripts/$stage.R"
done
