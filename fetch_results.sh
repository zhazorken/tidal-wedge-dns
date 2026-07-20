#!/bin/bash
# fetch_results.sh — run ON YOUR LAPTOP to pull the wedge results from Casper into ./output:
# the interface/profiles NetCDF (small), the diagnostics PNGs, and the CSV. The wedge box is
# small so everything is light; the checkpoints (*.jld2) stay on GLADE.
#
#   ./fetch_results.sh
#   REMOTE=kenzhao@data-access.ucar.edu:/glade/work/kenzhao/wedge_runs ./fetch_results.sh
set -u
REMOTE="${REMOTE:-kenzhao@data-access.ucar.edu:/glade/work/kenzhao/wedge_runs}"
DEST="${DEST:-output}"
mkdir -p "$DEST"

rsync -avh --progress \
  --include='wedge_*_interface.nc' --include='wedge_*_profiles.nc' \
  --include='wedge_*_diagnostics.png' --include='wedge_diagnostics.csv' \
  --exclude='checkpoint_*' --exclude='*' \
  "$REMOTE/" "$DEST/"

echo "Pulled wedge outputs to $DEST/. Re-plot locally with:  python3 plot_wedge.py W4 --dir $DEST"
