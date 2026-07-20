#!/bin/bash -l
#PBS -A UGIT0046
#PBS -N wedge_dns
#PBS -o logs/wedge_dns.log
#PBS -j oe
#PBS -l walltime=11:59:00
#PBS -q casper
#PBS -l select=1:ncpus=4:mem=60gb:ngpus=1:gpu_type=a100
#PBS -M kenzhao@unc.edu
#PBS -m ae
#PBS -r n
# mem=60gb is HOST RAM (not GPU): GPU→host staging for the NetCDF output + the state checkpoint.
# The wedge box (~9 M cells) is far smaller than the plume LES, so this is generous — 20gb is
# plenty; kept at 60gb to match the working plume setup. A100-80GB nodes have the RAM to spare.

# PBS starts the job in $HOME, so cd to the submission dir (where wedge_dns.jl, Project.toml, logs/
# live). logs/ must exist — PBS writes its -o file there; a missing logs/ makes the job requeue.
cd "$PBS_O_WORKDIR" || exit 1
mkdir -p logs

# No HPC modules are required: CUDA.jl bundles its own CUDA toolkit and uses the GPU node's driver
# (libcuda). If CUDA.jl ever can't find the driver, `module load cuda` (check `module avail cuda`
# first) — but do NOT force-purge / load a fixed ncarenv, which on current Casper pulls a broken
# openmpi.

# Run ./setup_casper.sh once on the cluster first (resolves + precompiles the env; no Manifest is
# shipped — it resolves Oceananigans 0.109 fresh). Keep the depot on /glade/work ($HOME quota is
# small). Point JULIA at your Julia (juliaup: $HOME/.juliaup/bin/julia).
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-/glade/work/$USER/.julia}"
JULIA="${JULIA:-julia}"
echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES ; Julia: $($JULIA --version 2>/dev/null)"

# One job = one wedge case. Pass the case via qsub -v (see submit_sweep.sh), e.g.:
#   qsub -v WEDGE_TAG=W4,WEDGE_USTAR=2.35e-3,WEDGE_DT=1.0 submit_pbs.sh
# Production 3D box (near-ice z resolution preserved ~12 µm; horizontal trimmed to a minimal box).
export WEDGE_TAG="${WEDGE_TAG:-W5}"
export WEDGE_USTAR="${WEDGE_USTAR:-4.69e-3}"
export WEDGE_DT="${WEDGE_DT:-1.0}"
export WEDGE_N2="${WEDGE_N2:-0.0}"
export WEDGE_LX="${WEDGE_LX:-0.15}"  WEDGE_LY="${WEDGE_LY:-0.075}"
export WEDGE_NX="${WEDGE_NX:-192}"   WEDGE_NY="${WEDGE_NY:-48}"   WEDGE_NZ="${WEDGE_NZ:-512}"
export WEDGE_STOP="${WEDGE_STOP:-120}"
# Stop + checkpoint ~30 min before the 11:59 PBS walltime so the job exits cleanly and
# `pickup=true` resumes on resubmit (rather than a mid-step PBS SIGKILL).
export WEDGE_WALLLIMIT="${WEDGE_WALLLIMIT:-41400}"

# Outputs + checkpoints go here (OFF the git repo). Override to scratch with
#   qsub -v ...,WEDGE_OUTDIR=/glade/derecho/scratch/$USER/wedge_runs submit_pbs.sh
export WEDGE_OUTDIR="${WEDGE_OUTDIR:-/glade/work/$USER/wedge_runs}"
mkdir -p "$WEDGE_OUTDIR"

# --pkgimages=no avoids a known cluster precompile issue. Auto-resumes from a checkpoint if the job
# is re-submitted (run!(...; pickup=true)).
time $JULIA --project --pkgimages=no wedge_dns.jl 2>&1 | tee "logs/${WEDGE_TAG}.out"

qstat -f $PBS_JOBID >> logs/wedge_dns.log
