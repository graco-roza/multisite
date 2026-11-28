#!/bin/zsh
# resumable: a configuration is skipped when its held-out table already exists
cd "$(dirname $0)/.."
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NCORES=2
for cfg in balanced:4000 random:6000 balanced:6000 balanced:16000; do s=${cfg%%:*}; c=${cfg##*:}
  [[ -f revision_final6/tables/${s}_C${c}/fig6_splits_heldout.csv ]] && continue
  SAMPLER=$s CSIZE=$c Rscript revision_final6/30_splits_tagged.R > revision_final6/logs/splits_${s}_${c}.log 2>&1; done
