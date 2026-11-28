#!/bin/zsh
# resumable: a pool is skipped when its validation table already exists
cd "$(dirname $0)/.."
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NCORES=1
for p in shared full; do [[ -f revision_final5/tables/rv5m_validation_splits_$p.csv ]] && continue; POOL=$p Rscript revision_final5/50m_spatial_matched.R > revision_final5/logs/spatial_$p.log 2>&1; done
