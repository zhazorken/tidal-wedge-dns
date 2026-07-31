#!/bin/bash -l
# setup_casper.sh — one-time environment setup on Casper (NCAR), run from the repo directory.
# Resolves + precompiles the Oceananigans 0.109 Julia environment for the GPU runs.
#
#   git clone <your-repo-url> tidal-wedge-dns && cd tidal-wedge-dns
#   JULIA=/path/to/julia ./setup_casper.sh
#   bash submit_sweep.sh          # or a single case: qsub -v WEDGE_TAG=W4,... submit_pbs.sh
set -e
cd "$(dirname "$0")"

# Instantiating Julia packages needs NO HPC modules (CUDA.jl bundles its own toolkit; the GPU
# driver is only needed at run time), so this just needs a working `julia`.
# If `which julia` is empty, get one first:
#   module spider julia                         # is there an NCAR Julia module? if so, load it
#   # else install juliaup into /glade/work (keeps it off the small $HOME quota):
#   curl -fsSL https://install.julialang.org | sh -s -- --yes && source ~/.bashrc

# Keep the package depot on /glade/work ($HOME quota is small).
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-/glade/work/$USER/.julia}"
JULIA="${JULIA:-julia}"                                   # or a full path to your julia binary
command -v "$JULIA" >/dev/null 2>&1 || { echo "ERROR: '$JULIA' not found — install Julia (see notes above) then re-run."; exit 1; }
echo "Julia:  $($JULIA --version)   depot: $JULIA_DEPOT_PATH"

# Resolve + build the env (no Manifest is shipped, so this resolves 0.109.x fresh for the cluster).
$JULIA --project -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

echo
echo "Environment ready. Quick GPU sanity check (~2 s of sim; needs a GPU node):"
echo "    WEDGE_TAG=gpucheck WEDGE_STOP=2 $JULIA --project --pkgimages=no wedge_dns.jl"
echo "Then submit the 3-case sweep (edit account/walltime in submit_pbs.sh first if needed):"
echo "    bash submit_sweep.sh"
