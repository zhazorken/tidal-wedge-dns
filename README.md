# tidal-wedge-dns

Direct numerical simulations of the tidally pumped grounding-zone **wedge** as a
confined, melting planar channel (Poiseuille / squeezing flow). Companion to
Section 4 of the *Tidal Wedge Pumping* manuscript; adapted from the vertical-face
ice–ocean DNS (Zhao et al., *Ice-Ocean Boundary Turbulence*, Oceananigans.jl).

The goal is to diagnose the turbulent transfer coefficients Γ_T, Γ_S — and hence
the stratification-suppression factor **f = Γ_T/Γ_T⁰** — as a function of the
boundary-layer stability parameter **L⁺**, replacing the schematic Rosevear (2022)
curve in Figure 6(b) with DNS points.

## Layout

```
wedge_dns.jl            # the model (2D or 3D via env vars)
Project.toml            # Julia environment (reuse your iceplume Manifest)
run_2d_cpu.sh           # 2D smoke test on CPU
pbs_ncar_3d_gpu.sh      # 3D production job (NCAR Derecho GPU, PBS)
submit_sweep.sh         # submit the W1–W8 L⁺ sweep on NCAR
run_matrix.md           # the sweep table + diagnostics
DNS_setup_notes.md      # what changed from the vertical-face DNS; what to port
```

## Environment

Reuse the Julia environment that already works for your `iceplume` DNS (the
`Project.toml`/`Manifest.toml` from that project), so the Oceananigans version
matches the API this script targets (`WENO5()`, `IsotropicDiffusivity`,
`TimeStepWizard`). Otherwise:

```bash
julia --project -e 'using Pkg; Pkg.instantiate()'
```

## 1) 2D smoke test on CPU (do this first)

This is **not** a science run — it is a single small 2D case to confirm the
grid, boundary conditions, forcing sign, and that turbulence trips, before you
spend GPU time. It forces CPU (no GPU needed) and a coarse x–z grid.

```bash
bash run_2d_cpu.sh
# equivalently:
WEDGE_DIM=2 WEDGE_TAG=test2d WEDGE_NX=96 WEDGE_NZ=128 WEDGE_STOP=20 \
  julia --project wedge_dns.jl
```

Check: it prints the grid, `Δz at ice ≈ … μm`, runs without error, and writes
`wedge_2d_test2d.nc`. Confirm the near-ice Δz is small enough (≈10 μm) and that
`max|u|` grows then saturates.

## 2) 3D production on GPU (NCAR)

Each science run is one 3D case on one GPU. Edit `pbs_ncar_3d_gpu.sh` to match
your NCAR project account and your `IGStalk26` conventions (queue, walltime,
module loads), then either submit a single run:

```bash
qsub -v WEDGE_TAG=W5,WEDGE_USTAR=4.69e-3,WEDGE_DT=1.0,WEDGE_N2=0.0 \
     pbs_ncar_3d_gpu.sh
```

or submit the whole L⁺ sweep at once:

```bash
bash submit_sweep.sh      # qsubs W1…W8
```

## Which parameter sweep is this?

**You are sweeping the boundary-layer stability parameter L⁺**, in order to
trace out the suppression factor f(L⁺) for Figure 6(b). L⁺ is *diagnosed* from
each run (it depends on the resolved wall stress `u*` and interfacial buoyancy
flux `B₀`); you move along the L⁺ axis by varying two knobs:

- **`WEDGE_USTAR` (U / friction velocity)** — the drive amplitude. This is the
  **tidal-phase proxy**: slack tide = low U = low L⁺ = strong suppression;
  peak flush = high U = high L⁺ = well mixed.
- **`WEDGE_DT` (ΔT, thermal driving)** — more melt → more freshwater → larger
  stabilizing `B₀` → lower L⁺. So warmer forcing pushes you *toward*
  suppression at fixed U.

The eight runs `W1…W8` (see `run_matrix.md`) span L⁺ ≈ 0 (diffusive-convective,
strongly suppressed) through the stratified transition (L⁺ ~ 10³–10⁴, where the
Rosevear fit lives) to well-mixed (L⁺ ≳ 10⁵, f → 1):

| run | U (cm/s) | `WEDGE_USTAR` | ΔT (°C) | est. L⁺ | regime |
|-----|---------:|--------------:|--------:|--------:|--------|
| W1  | 0.5  | 2.35e-4 | 1.0 | ~0     | diffusive-convective |
| W2  | 1.0  | 4.69e-4 | 1.0 | 4      | diffusive-convective |
| W3  | 2.0  | 9.38e-4 | 1.0 | 29     | diffusive-convective |
| W4  | 5.0  | 2.35e-3 | 1.0 | 451    | diffusive-convective |
| W5  | 10.0 | 4.69e-3 | 1.0 | 3 600  | stratified |
| W6  | 10.0 | 4.69e-3 | 0.3 | 12 000 | stratified |
| W7  | 20.0 | 9.38e-3 | 0.3 | 96 000 | well-mixed |
| W8  | 20.0 | 9.38e-3 | 0.1 | 290 000| well-mixed |

Each run yields one point (L⁺, f). Optionally add a column varying
`WEDGE_N2 ∈ {0, 5e-5, 1e-4, 2e-4}` to separate meltwater-driven from ambient
stratification. **Headline physics:** at the wedge's low velocities the boundary
layer sits mostly in the suppressed regime and only reaches well-mixed near peak
flush — i.e. melt is reduced but not extinguished (§4).

## Diagnostics → Fig 6(b)

Post-process the `.nc` output for the interfacial gradients (`∂zT`, `∂zS`, `∂zu`)
saved by the run:

```
Q_T = ρw cw κT ⟨∂zT⟩_ice ; Q_S = ρw κS ⟨∂zS⟩_ice ; m = Q_S/(ρi S_b)
u*  = sqrt(ν ⟨|∂zu|⟩_ice) ; B0 = g(αT Q_T/(ρ0 cw) − βS Q_S/ρ0)
Γ_T = Q_T/(ρw cw U ΔT) ; Γ_S = Q_S/(ρw U ΔS) ; L⁺ = −u*⁴/(ν κ_vk B0)
f   = Γ_T/Γ_T⁰ , Γ_T⁰ = 0.0113 , κ_vk = 0.41
```

(A `postprocess` script can be added to turn the `.nc` files directly into the
(L⁺, f) scatter for Figure 6(b).)

## Create this as a private GitHub repo

`gh` is authenticated on your laptop, so from this folder:

```bash
git init
git add .
git commit -m "Initial commit: tidal wedge DNS setup"
gh repo create tidal-wedge-dns --private --source=. --remote=origin --push
```

Then on NCAR:

```bash
git clone git@github.com:zhazorken/tidal-wedge-dns.git
cd tidal-wedge-dns
# adjust pbs_ncar_3d_gpu.sh to your project account, then: bash submit_sweep.sh
```
