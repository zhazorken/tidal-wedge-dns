#!/bin/bash -l
#PBS -A UGIT0046
#PBS -N wedge_stab
#PBS -o logs/stability_sweep.log
#PBS -j oe
#PBS -l walltime=01:00:00
#PBS -q casper
#PBS -l select=1:ncpus=4:mem=40gb:ngpus=1:gpu_type=a100
#PBS -M kenzhao@unc.edu
#PBS -m ae
#PBS -r n
# =====================================================================
# Hands-off stability sweep. Runs several candidate configs back-to-back on ONE GPU,
# each for a fixed number of steps, then prints a STABLE/UNSTABLE table at the end.
# You submit once and walk away; the verdict is at the bottom of logs/stability_sweep.log.
#
#   qsub -v JULIA=/glade/u/home/$USER/.juliaup/bin/julia stability_sweep.sh
#   tail -f logs/stability_sweep.log     # summary block is printed last
#
# All configs use the REAL setup (melt on) at the W4 drive (U~5 cm/s). We vary only the
# numerics we suspect: timestepper (RK3 vs AB2), CFL, IC noise, a hard Δt cap, and grid
# fineness. STABLE = peak |u| stayed < 0.5 m/s over the test (physical drive is ~cm/s).
# =====================================================================
cd "$PBS_O_WORKDIR" || exit 1
mkdir -p logs
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-/glade/work/$USER/.julia}"
JULIA="${JULIA:-julia}"
OUT="${WEDGE_OUTDIR:-/glade/work/$USER/wedge_runs}"
mkdir -p "$OUT"

NSTEP="${NSTEP:-1000}"          # steps per config (enough to trigger the blow-up, which starts ~iter 200-300)
USTAR="${USTAR:-2.35e-3}"       # W4 realistic wedge drive unless overridden

echo "stability sweep start $(date '+%T')  julia=$($JULIA --version 2>/dev/null)  NSTEP=$NSTEP  U*=$USTAR"

#   name           | WEDGE_* overrides for this config
configs=(
  "rk3             WEDGE_TIMESTEPPER=RungeKutta3          WEDGE_CFL=0.3  WEDGE_NOISE=1e-3"
  "rk3_lowcfl      WEDGE_TIMESTEPPER=RungeKutta3          WEDGE_CFL=0.15 WEDGE_NOISE=1e-3"
  "rk3_nonoise     WEDGE_TIMESTEPPER=RungeKutta3          WEDGE_CFL=0.3  WEDGE_NOISE=0"
  "rk3_nonoise_lc  WEDGE_TIMESTEPPER=RungeKutta3          WEDGE_CFL=0.15 WEDGE_NOISE=0"
  "rk3_coarse      WEDGE_TIMESTEPPER=RungeKutta3          WEDGE_CFL=0.3  WEDGE_NOISE=0 WEDGE_NZ=256"
  "ab2_cap         WEDGE_TIMESTEPPER=QuasiAdamsBashforth2 WEDGE_CFL=0.2 WEDGE_MAXDT=2e-6 WEDGE_NOISE=1e-3"
  "rk3_cap_nonoise WEDGE_TIMESTEPPER=RungeKutta3          WEDGE_CFL=0.3  WEDGE_MAXDT=2e-6 WEDGE_NOISE=0"
)

declare -A verdict; declare -A peaku
for cfg in "${configs[@]}"; do
  name=$(echo "$cfg"  | awk '{print $1}')
  envs=$(echo "$cfg"  | cut -d' ' -f2-)
  log="logs/sweep_${name}.out"
  echo ""; echo "==== $name : $envs ===="
  rm -f "$OUT"/*sweep_${name}*                         # avoid stale-file append crash
  env $envs WEDGE_TAG="sweep_${name}" WEDGE_USTAR="$USTAR" WEDGE_STOPITER="$NSTEP" \
      WEDGE_STOP=9999 WEDGE_OUTDIR="$OUT" \
      "$JULIA" --project wedge_dns.jl > "$log" 2>&1

  if grep -qE 'max\|u\| = NaN|NaN found in field' "$log"; then   # real NaN in iteration lines, NOT the banner's "NaN days"
    verdict[$name]="UNSTABLE(NaN)"; peaku[$name]="NaN"
  else
    peak=$(grep -oE 'max\|u\| = [0-9.eE+-]+' "$log" | awk '{print $3}' | sort -g | tail -1)
    peaku[$name]="${peak:-none}"
    verdict[$name]=$(awk -v p="$peak" 'BEGIN{print (p!="" && p+0<0.5)?"STABLE":"UNSTABLE"}')
  fi
  echo "---- $name -> ${verdict[$name]}  (peak max|u| = ${peaku[$name]} m/s) ----"
done

echo ""
echo "==================== STABILITY SWEEP SUMMARY ===================="
printf "%-17s %-16s %s\n" "config" "verdict" "peak max|u| (m/s)"
printf "%-17s %-16s %s\n" "------" "-------" "-----------------"
for cfg in "${configs[@]}"; do
  name=$(echo "$cfg" | awk '{print $1}')
  printf "%-17s %-16s %s\n" "$name" "${verdict[$name]}" "${peaku[$name]}"
done
echo "================================================================"
echo "STABLE = peak |u| < 0.5 m/s over $NSTEP steps (physical drive ~cm/s). Full logs: logs/sweep_<name>.out"
echo "stability sweep end $(date '+%T')"
