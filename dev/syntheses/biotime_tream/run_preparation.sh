#!/bin/bash
# Full preparation in order. Extractions are checkpointed, so rerunning after an interruption resumes them. Run from the repository root.
set -e; S=dev/syntheses/biotime_tream; L=$S/prepared/logs; mkdir -p $L
Rscript $S/01_tream_prepare.R > $L/01.log 2>&1
Rscript $S/02_tream_summary.R > $L/02t.log 2>&1
Rscript $S/02_biotime_prepare.R > $L/02b.log 2>&1
Rscript $S/03_extract_terraclimate.R tream > $L/03t.log 2>&1 &
Rscript $S/04_extract_landcover.R tream > $L/04t.log 2>&1 &
wait
Rscript $S/03_extract_terraclimate.R biotime > $L/03b.log 2>&1 &
Rscript $S/04_extract_landcover.R biotime > $L/04b.log 2>&1 &
wait
Rscript $S/05_summary.R > $L/05.log 2>&1
Rscript $S/06_finalise.R > $L/06.log 2>&1
echo "preparation done"
