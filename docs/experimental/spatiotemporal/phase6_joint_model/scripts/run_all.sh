#!/usr/bin/env bash
set -euo pipefail
phase=docs/experimental/spatiotemporal/phase6_joint_model
for stage in 01_tests 02_sim_joint 03_sim_irregular 04_sim_orders 05_sim_process 06_empirical 07_summaries 08_figures; do
  Rscript "$phase/scripts/$stage.R"
done
