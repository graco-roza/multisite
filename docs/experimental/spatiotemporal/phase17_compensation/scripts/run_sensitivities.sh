#!/bin/bash
# Predeclared sensitivities at q = 2 (run after the primary q = 2 and q = 4 runs). Paths come from the environment.
cd "$ST_REPO" || exit 1
while pgrep -f "scripts/03_env.R" > /dev/null; do sleep 15; done
R="Rscript docs/experimental/spatiotemporal/phase17_compensation/scripts/03_env.R"
P17_Q=2 P17_BUDGET=1500 P17_TAG=q2_b1500 P17_WORKERS=5 $R > "$ST_LOG/sens_b1500.log" 2>&1
P17_Q=2 P17_GEO=0 P17_TAG=q2_nogeo P17_WORKERS=5 $R > "$ST_LOG/sens_nogeo.log" 2>&1
P17_Q=2 P17_EFFORT=1 P17_TAG=q2_effort P17_WORKERS=5 $R > "$ST_LOG/sens_effort.log" 2>&1
P17_Q=2 P17_METHOD=spatial P17_TAG=q2_spatial P17_WORKERS=5 $R > "$ST_LOG/sens_spatial.log" 2>&1
P17_Q=2 P17_LAGS=all P17_TAG=q2_alllags P17_WORKERS=5 $R > "$ST_LOG/sens_alllags.log" 2>&1
echo finished > "$ST_LOG/sens_done.txt"
