# Running the wedge DNS on Casper (NCAR) via GitHub

Same workflow as the plume LES: a small GitHub repo is the transfer, and the environment
resolves fresh on the cluster (no Manifest committed, so laptop/cluster Julia versions don't
clash). Files mirror `newLES_cg`: `setup_casper.sh`, `submit_pbs.sh`, `submit_sweep.sh`,
`postprocess.sh`, `fetch_results.sh`.

## 1. Create the repo and push (from your laptop, in this folder)

```bash
cd ~/Desktop/TidalPumping26/TidalPumping/dns
rm -rf .git                      # start clean (.gitignore already excludes Manifest.toml, outputs)
git init && git add -A && git commit -m "Tidal wedge DNS (Oceananigans 0.109)"
git branch -M main
gh repo create tidal-wedge-dns --private --source=. --push
# or: git remote add origin git@github.com:<you>/tidal-wedge-dns.git && git push -u origin main
```

## 2. On Casper: clone and set up the environment (once)

```bash
cd /glade/work/$USER              # keep code + Julia depot on /glade/work (big, writable)
git clone git@github.com:<you>/tidal-wedge-dns.git
cd tidal-wedge-dns

# point JULIA at your Julia (juliaup install, or a build you have), then:
JULIA=/path/to/julia ./setup_casper.sh      # Pkg.instantiate + precompile (resolves 0.109 fresh)
```

Do this on a login node — it needs network for `Pkg`.

## 3. Quick GPU sanity check (before the sweep)

Grab one GPU and run ~2 s to confirm it builds on GPU (`arch = GPU()`) and steps. This catches
any Oceananigans API drift on the cluster before you spend queue time on three jobs:

```bash
qsub -I -A UGIT0046 -q casper -l select=1:ncpus=4:ngpus=1:gpu_type=a100 -l walltime=00:30:00
# on the node:
export JULIA_DEPOT_PATH=/glade/work/$USER/.julia
WEDGE_TAG=gpucheck WEDGE_STOP=2 /path/to/julia --project --pkgimages=no wedge_dns.jl
```
`max|u|` should grow and start fluctuating (3D turbulence). Then exit.

## 4. Submit the 3-case sweep

```bash
bash submit_sweep.sh          # qsubs W4 (suppressed), W5 (transition), W7 (well-mixed)
qstat -u $USER                # monitor
```
Each is one A100 job with the minimal 3D box (0.15 × 0.075 m, 192×96×512, ~9 M cells, ~12 µm at
the ice). Runs to `WEDGE_STOP=120` s or the 11.5 h wall limit, and **auto-resumes from a
checkpoint** if re-submitted with the same tag. Watch `logs/<TAG>.out`.

To submit a single case:
```bash
qsub -v WEDGE_TAG=W4,WEDGE_USTAR=2.35e-3,WEDGE_DT=1.0,JULIA=/path/to/julia submit_pbs.sh
```

## 5. Post-process and get results back

Outputs + checkpoints land in **`/glade/work/$USER/wedge_runs/`** (set by `WEDGE_OUTDIR`, off the
git repo). Everything is light for this box, so plotting on Casper then pulling the PNGs/CSV is
simplest:

```bash
# on Casper, where the data lives:
./postprocess.sh                          # runs plot_wedge.py on W4/W5/W7 -> PNGs + wedge_diagnostics.csv

# on your laptop:
./fetch_results.sh                        # rsyncs the light outputs into ./output
python3 plot_wedge.py W4 --dir output
```
The three (L⁺, f) rows in `wedge_diagnostics.csv` are what you overlay on the Rosevear curve in
Figure 6(b).

## Notes / gotchas

- **Julia**: NCAR doesn't always provide a Julia module; installing via
  [juliaup](https://github.com/JuliaLang/juliaup) into `/glade/work/$USER` is simplest. Julia ≥ 1.10.
- **Depot on /glade/work**: `$HOME` quota is small; `setup_casper.sh`/`submit_pbs.sh` default
  `JULIA_DEPOT_PATH=/glade/work/$USER/.julia`.
- **No modules / don't purge ncarenv**: CUDA.jl bundles its toolkit; forcing a fixed ncarenv pulls
  a broken openmpi on current Casper.
- **`--pkgimages=no`** in `submit_pbs.sh` avoids a known cluster precompile issue.
- **Memory**: the wedge box is ~9 M cells (small); `mem=60gb` host RAM is generous — drop to 20gb
  if you want.
- **Reproducibility**: `Manifest.toml` is gitignored so laptop (macOS) / cluster (Linux) Julia
  don't clash; the `Oceananigans = "0.109"` compat pin in `Project.toml` keeps the API consistent
  across both. If you want an exact pin, commit the cluster-resolved Manifest on a branch.
