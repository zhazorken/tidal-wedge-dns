#!/bin/bash -l
# postprocess.sh — run ON CASPER (login node or a small job) to make the diagnostics PNGs +
# collect the (L+, f) CSV rows from the run outputs, WHERE THE DATA LIVES.
#
#   ./postprocess.sh                       # all three cases from $WEDGE_OUTDIR
#   ./postprocess.sh W4                     # a single run
#   WEDGE_OUTDIR=/glade/derecho/scratch/$USER/wedge_runs ./postprocess.sh
#
# Needs Python with xarray/netCDF4/matplotlib. NCAR provides these via conda:
set -u
cd "$(dirname "$0")"
OUT="${WEDGE_OUTDIR:-/glade/work/$USER/wedge_runs}"

module load conda 2>/dev/null && conda activate npl 2>/dev/null || \
    echo "(couldn't load conda/npl — assuming python w/ xarray,matplotlib is already on PATH)"
PY="${PY:-python}"

RUNS=("$@"); [ ${#RUNS[@]} -eq 0 ] && RUNS=(W4 W5 W7)
for tag in "${RUNS[@]}"; do
    echo "=== $tag ==="
    $PY plot_wedge.py "$tag" --dir "$OUT" || echo "  (diagnostics skipped for $tag)"
done
echo "Done. Per-run PNGs and wedge_diagnostics.csv are in $OUT (fetch with fetch_results.sh)."
