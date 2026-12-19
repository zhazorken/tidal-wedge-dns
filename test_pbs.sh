#!/bin/bash -l
#PBS -A UGIT0046
#PBS -N wedge_gpucheck
#PBS -o logs/gpucheck.log
#PBS -j oe
#PBS -l walltime=01:00:00
#PBS -q casper
#PBS -l select=1:ncpus=4:mem=40gb:ngpus=1:gpu_type=a100
#PBS -M kenzhao@unc.edu
#PBS -m ae
#PBS -r n
#
# Quick GPU + startup test: 2 s of sim on the minimal box. By default runs WITHOUT
# --pkgimages=no, to see if the cached package images (built by setup_casper.sh) give a fast
# startup on the wedge config. The log will show the time to the first `iter 0` line and
# Oceananigans' own "initialization complete (NN seconds)" / "initial time step (NN seconds)".
#
#   qsub -v JULIA=/glade/u/home/$USER/.juliaup/bin/julia test_pbs.sh          # the experiment
#   qsub -v JULIA=...,NOPKGIMAGES=1 test_pbs.sh    # fall back to --pkgimages=no if it crashes on load

cd "$PBS_O_WORKDIR" || exit 1
mkdir -p logs

export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-/glade/work/$USER/.julia}"
JULIA="${JULIA:-julia}"

# --pkgimages toggle: default ON (fast path); set NOPKGIMAGES=1 to disable images (the old flag).
if [ "${NOPKGIMAGES:-0}" = "1" ]; then PKG="--pkgimages=no"; else PKG=""; fi

export WEDGE_TAG=gpucheck
export WEDGE_STOP=2
export WEDGE_OUTDIR="${WEDGE_OUTDIR:-/glade/work/$USER/wedge_runs}"
mkdir -p "$WEDGE_OUTDIR"

echo "start $(date '+%T')  julia=$($JULIA --version 2>/dev/null)  pkgimages flag: '${PKG:-<on>}'"
time $JULIA --project $PKG wedge_dns.jl 2>&1 | tee logs/gpucheck.out
echo "end   $(date '+%T')"
