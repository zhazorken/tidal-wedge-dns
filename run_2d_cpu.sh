#!/usr/bin/env bash
# ---------------------------------------------------------------------
# 2D CPU smoke test of the wedge DNS.
# NOT a science run — validates the grid, boundary conditions (incl. the
# three-equation melt BC), forcing, and that turbulence trips, before you
# spend GPU time on the 3D sweep.
#
# On CPU the model auto-selects a small 2D grid (Ny=1), so you do NOT set
# the resolution here — only the physical/sweep knobs.
# ---------------------------------------------------------------------
set -euo pipefail

export CUDA_VISIBLE_DEVICES=""     # force CPU even on a GPU machine

# Julia environment. Default "." = this folder's own Project.toml/Manifest.toml.
# Set it up once by copying a working Oceananigans env in and adding NCDatasets:
#   cp /path/to/your/working-env/{Project,Manifest}.toml .
#   julia +1.10 --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.add("NCDatasets")'
WEDGE_PROJECT="${WEDGE_PROJECT:-.}"

# Julia launcher — match the version the env was resolved under.
JULIA="${JULIA:-julia +1.10}"

export WEDGE_TAG=test2d
export WEDGE_STOP=20               # seconds of sim; lower for a quicker first look
export WEDGE_USTAR=4.69e-3         # ~10 cm/s drive (a mid-range case, ≈ W5)
export WEDGE_DT=1.0                # thermal driving [°C]
export WEDGE_N2=0.0                # background stratification [s^-2]

$JULIA --project="$WEDGE_PROJECT" wedge_dns.jl
echo "Smoke test finished -> wedge_test2d_interface.nc / _profiles.nc / _energetics.nc"
