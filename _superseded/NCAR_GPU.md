# Running the wedge DNS on NCAR GPU (Derecho / Casper)

Step-by-step for the 3D sweep. The 2D CPU run only validated the mechanics;
the physics (turbulent transfer, stratification suppression) needs these 3D
GPU runs.

## 0. Get the code onto NCAR

Either clone the private repo (after you've pushed it — see README):
```bash
git clone git@github.com:zhazorken/tidal-wedge-dns.git
cd tidal-wedge-dns
```
or copy the folder over:
```bash
scp -r ~/Desktop/TidalPumping26/TidalPumping/dns  derecho.hpc.ucar.edu:~/tidal-wedge-dns
```

## 1. Build the Julia + GPU environment

**Keep the SAME Oceananigans version as your laptop**, so the API fixes we
made (BuoyancyForce, positional grid, NetCDFWriter) still hold. The `Manifest.toml`
you copied in pins those versions; instantiate it on NCAR so it fetches the
Linux + CUDA artifacts:

```bash
module load julia          # or use your own juliaup/julia (match julia 1.10)
module load cuda           # driver; CUDA.jl brings its own toolkit
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using CUDA; CUDA.versioninfo()'   # confirm the GPU is visible
```

> If NCAR forces a different Oceananigans than the laptop, you may hit one or
> two more API renames — do the interactive test in step 2 first so you catch
> them before spending queue time. Do NOT point `--project` at an unrelated
> older NCAR env; a version mismatch reintroduces the drift we just fixed.

## 2. Interactive GPU smoke test (do this before the sweep)

Grab one GPU interactively and run a short case to confirm it builds on GPU,
detects `arch = GPU()`, and steps:

```bash
# Derecho GPU (adjust account/walltime):
qsub -I -A PXXXXXXXX -q main -l select=1:ncpus=64:ngpus=1 -l walltime=00:30:00
# then on the node:
module load cuda
WEDGE_TAG=test3d WEDGE_STOP=5 \
WEDGE_LX=0.15 WEDGE_LY=0.075 WEDGE_NX=192 WEDGE_NY=96 WEDGE_NZ=512 \
WEDGE_USTAR=4.69e-3 WEDGE_DT=1.0 \
  julia --project=. wedge_dns.jl
```
Look for: the `Model` log line, `arch = GPU()`, and the `iter … max|u| …`
progress lines. `max|u|` should grow past the seed and, unlike the 2D run,
start fluctuating (3D turbulence). Then exit the interactive node.

## 3. Edit `pbs_ncar_3d_gpu.sh`

Set, to match your allocation and the interactive settings that worked:
- `#PBS -A PXXXXXXXX`  — your project account
- `#PBS -q main` and `-l select=1:ncpus=64:ngpus=1` — Derecho GPU (or a Casper
  equivalent, `-q casper -l select=1:ncpus=…:ngpus=1:gpu_type=…`)
- `-l walltime=…` — start ~06:00:00; each case is a multi-hour job
- the module loads and, if needed, `JULIA=` / `WEDGE_PROJECT=.`

## 4. Submit the 3-case sweep

```bash
bash submit_sweep.sh      # qsubs W4 (suppressed), W5 (transition), W7 (well-mixed)
qstat -u $USER            # monitor
```
Each writes `wedge_W#_interface.nc`, `wedge_W#_profiles.nc`, and checkpoints.
`WEDGE_STOP=120` s is the target; if a run needs more statistics just resubmit
the same tag — `run!(…; pickup=true)` continues from the last checkpoint.

## 5. Post-process → Fig 6(b)

On NCAR (if python+xarray available) or after pulling the `.nc` files back:
```bash
python plot_wedge.py W4
python plot_wedge.py W5
python plot_wedge.py W7
```
Each writes a diagnostics PNG and appends an (L⁺, f) row to
`wedge_diagnostics.csv`. Those three points overlay onto the Rosevear (2022)
curve in Figure 6(b) — that's the whole §4 result.

## Sanity checks on the first run

- `arch = GPU()` in the log (not CPU).
- `max|u|` grows and then fluctuates (turbulent), does not go NaN or decay to 0.
- On the first profiles output, check a two-point correlation in x and y; if
  structures fill the box, enlarge `WEDGE_LX`/`WEDGE_LY` in `submit_sweep.sh`.
- `plot_wedge.py` melt rate should settle to O(1–10 m/yr), not the nonsense you
  get from an undeveloped run.
