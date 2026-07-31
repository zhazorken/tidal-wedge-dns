#!/usr/bin/env bash
# ---------------------------------------------------------------------
# Minimum-viable L⁺ sweep — 3 cases bracketing the regime, in a small 3D box.
# Enough to establish the first-order points for Fig 6(b):
#   suppressed (realistic wedge)  ->  stratified transition  ->  well-mixed (f->1).
#
# Each is one single-GPU job. The Checkpointer (pickup=true) lets you EXTEND a
# run for more statistics by simply resubmitting the same tag. The full W1–W8
# set is in run_matrix.md if you later want the whole f(L⁺) curve.
# ---------------------------------------------------------------------
set -euo pipefail

# Trimmed 3D box: near-ice z resolution preserved (~12 µm, the physics you
# cannot cheapen at Sc=2500); horizontal domain reduced to a minimal turbulent
# box (~1 gap streamwise, 0.5 gap spanwise). Sanity-check two-point correlations
# on the first run; enlarge Lx/Ly if structures fill the box.
BOX="WEDGE_LX=0.15,WEDGE_LY=0.075,WEDGE_NX=192,WEDGE_NY=48,WEDGE_NZ=512,WEDGE_STOP=120,WEDGE_N2=0.0"

#        tag   USTAR      DT      (expected L+ ; regime)
runs=(
  "W4   2.35e-3   1.0"   #  ~450     suppressed   (U≈5 cm/s, realistic wedge)
  "W5   4.69e-3   1.0"   #  ~3600    stratified transition
  "W7   9.38e-3   0.3"   #  ~96000   well-mixed   (f -> 1 anchor)
)

for r in "${runs[@]}"; do
  read -r tag ustar dt <<< "$r"
  echo "submitting $tag  (u*=$ustar, dT=$dt)"
  qsub -N "wedge_$tag" \
       -v "WEDGE_TAG=$tag,WEDGE_USTAR=$ustar,WEDGE_DT=$dt,$BOX${JULIA:+,JULIA=$JULIA}" \
       submit_pbs.sh
done
echo "submitted ${#runs[@]} jobs (W4 suppressed, W5 transition, W7 well-mixed)"
