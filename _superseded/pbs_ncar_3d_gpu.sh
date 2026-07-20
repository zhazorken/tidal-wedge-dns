#!/usr/bin/env bash
# ---------------------------------------------------------------------
# 3D production run of the wedge DNS on one NCAR Derecho GPU (PBS Pro).
# One job = one (U, ΔT, N²) case = one point on the L⁺ / f curve.
#
# >>> ADJUST to match your IGStalk26 / NCAR conventions:
#     - the project account (-A), queue, walltime, and module loads.
# Pass the case via qsub -v, e.g.:
#   qsub -v WEDGE_TAG=W5,WEDGE_USTAR=4.69e-3,WEDGE_DT=1.0,WEDGE_N2=0.0 \
#        pbs_ncar_3d_gpu.sh
# ---------------------------------------------------------------------
#PBS -N wedge_dns
#PBS -A PXXXXXXXX
#PBS -q main
#PBS -l select=1:ncpus=64:ngpus=1:mem=200GB
#PBS -l walltime=06:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

# --- environment (edit to match your NCAR Julia + CUDA setup) ---------
module load cuda 2>/dev/null || true
# module load julia            # or point JULIA to your own install:
# export PATH=$HOME/julia/bin:$PATH
export JULIA_CUDA_MEMORY_POOL=none
export JULIA_NUM_THREADS=1

# --- 3D production defaults (override any via qsub -v) ----------------
export WEDGE_DIM=3
export WEDGE_TAG="${WEDGE_TAG:-W5}"
export WEDGE_NX="${WEDGE_NX:-384}"
export WEDGE_NY="${WEDGE_NY:-192}"
export WEDGE_NZ="${WEDGE_NZ:-512}"
export WEDGE_STOP="${WEDGE_STOP:-1200}"     # seconds; extend for statistics
export WEDGE_USTAR="${WEDGE_USTAR:-4.69e-3}"
export WEDGE_DT="${WEDGE_DT:-1.0}"
export WEDGE_N2="${WEDGE_N2:-0.0}"

# Julia environment with Oceananigans/Oceanostics/CUDA (set to your NCAR project env)
WEDGE_PROJECT="${WEDGE_PROJECT:-.}"
# Julia launcher — match the version your env/Manifest was resolved under
# (locally that was 1.12; on NCAR use your module-loaded julia).
JULIA="${JULIA:-julia}"

echo "Running wedge DNS 3D  tag=$WEDGE_TAG  u*=$WEDGE_USTAR  dT=$WEDGE_DT  N2=$WEDGE_N2"
$JULIA --project="$WEDGE_PROJECT" wedge_dns.jl
echo "Done -> wedge_${WEDGE_TAG}_*.nc"
