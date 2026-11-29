#!/usr/bin/env bash
# Downloads each yearly FMI file, extracts the breeding-season values and deletes the file (about 1.1 GB each).
set -euo pipefail
here=$(dirname "$0"); work=${1:-fmi_work}; mkdir -p "$work"; base=https://fmi-gridded-obs-daily-1km.s3-eu-west-1.amazonaws.com/Netcdf
for var in Tday RRday; do for y in $(seq 2007 2026); do lv=$(echo "$var" | tr "[:upper:]" "[:lower:]"); f="$work/${lv}_$y.nc"
  curl -sf -m 1800 -o "$f" "$base/$var/${lv}_$y.nc"; Rscript "$here/00c_fmi_extract.R" "$f" "$var" "$here/../data/finland_route_centroids.csv" "$work/fmi_breeding.csv"; rm -f "$f"; done; done
