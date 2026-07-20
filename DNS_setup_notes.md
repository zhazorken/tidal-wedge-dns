# Wedge DNS — setup notes

These files set up the Section 4 direct numerical simulations: the tidally
pumped grounding-zone wedge as a **confined, melting planar channel**, adapted
from your vertical-face ice–ocean DNS (Zhao et al., *Direct Numerical
Simulations of Ice-Ocean Boundary Turbulence*, Oceananigans.jl).

`wedge_dns.jl` is now built directly on your meter-scale DNS (`iceplume 2.jl`):
same Oceananigans API — `WENO(order=5)`, `ScalarDiffusivity(VerticallyImplicit
TimeDiscretization(), ν, κ=(T,S))`, `Buoyancy(model=SeawaterBuoyancy(...),
gravity_unit_vector)`, `QuasiAdamsBashforth2`, `minimum_zspacing`,
`SingleLineProgressMessenger`, `Checkpointer` with `run!(...; pickup=true)` — and
the **exact three-equation melt BC** (`get_T0`/`get_S0`) applied as a Dirichlet
condition at the ice (`top`), verbatim from your code. The one-sided `refinement
= 100`, `stretching = 12` z-grid (clustering toward the ice) is also reused.

```
dns/
├── wedge_dns.jl          # Oceananigans.jl configuration (edit + run)
├── Project.toml          # Julia environment (reuse your iceplume Manifest)
├── run_2d_cpu.sh         # 2D CPU smoke test
├── pbs_ncar_3d_gpu.sh    # 3D GPU production job (NCAR, PBS)
├── submit_sweep.sh       # submit the W1–W8 L⁺ sweep
├── run_matrix.md         # parameter sweep + L⁺ mapping + diagnostics
├── README.md             # run + repo instructions
└── DNS_setup_notes.md
```

## What changed from the vertical-face DNS

| aspect            | vertical-face DNS (existing)             | wedge DNS (this setup) |
|-------------------|------------------------------------------|------------------------|
| geometry          | one ice wall at x=0, deep open domain, sponge far field | confined gap: ice at **top** (z=Lz), no-slip **bed** at bottom (z=0), thickness D ≈ 0.15 m |
| driving           | buoyancy-driven convection (+ uniform v∞) | mean or **oscillatory (tidal) streamwise body force** → planar Poiseuille / squeezing flow |
| horizontal BCs    | bounded x, periodic y                    | **periodic x and y** (streamwise + spanwise) |
| far-field closure | Rayleigh sponge                          | none — confinement sets the outer scale |
| what you vary     | slope θ, v∞, N²                          | **U (tidal phase), ΔT, N²** to sweep L⁺ |
| far-field supply  | sponge to ambient T∞,S∞                  | **near-bed restoring** of T,S (holds ΔT; proxy for tidal warm-water supply) |
| melt BC           | three-equation, Sc = 2500                | **identical** — `get_T0`/`get_S0` embedded verbatim |
| solver / physics  | Oceananigans `WENO(order=5)`, Pr=14, Sc=2500 | unchanged |

## To do before the first production run

1. **Melt BC — done.** The exact `get_T0`/`get_S0` three-equation BC from
   `iceplume 2.jl` is now embedded at the ice (`top`). Nothing to port. Note it
   uses the reduced freezing relation `T_b = a_s S_b` (no λ₂/λ₃), so the
   far-field reference temperature is set consistently as `T∞ = a_s S0 + ΔT0`.

2. **Verify the two wedge-specific additions** (not in your vertical-face DNS):
   (a) the **streamwise body force** `drive_u` (mean Poiseuille, or tidal if
   `WEDGE_TIDAL=true`), amplitude set by `WEDGE_USTAR`; and (b) the **near-bed
   restoring** (`restore_T`/`restore_S`, rate `WEDGE_RESTORE`) that holds the
   thermal driving ΔT by relaxing T,S toward the reference away from the ice —
   this stands in for the warm water the tidal flush supplies, and keeps Γ_T,Γ_S
   from drifting as the gap melts. Tune `WEDGE_RESTORE` (default 1/300 s⁻¹) so it
   holds the bulk without touching the near-ice gradients.

3. **Orientation.** `θ` (deg from horizontal, default 0 = flat, ice on top,
   gravity −z) sets `gravity_unit_vector`. θ=0 gives the pure shear +
   stratification-suppression regime the wedge lives in; set it to the actual
   wedge slope if you want the buoyancy-driven component.

4. **Grid.** The z-stretch clusters toward the ice only; the **bed** viscous
   sublayer is comparatively coarse. If bed friction matters for u\*, switch to a
   two-sided stretch or raise `Nz`.
5. **Check near-wall resolution.** On startup the script prints Δz at the ice,
   Δz mid-gap, and Δx. Confirm Δz_ice is fine enough (≈10 μm) to resolve the
   ≈0.4 mm salt sublayer; raise `Nz`/`refinement` if not.
6. **Smoke test on CPU** first (`run_2d_cpu.sh` — auto Ny=1, short `stop_time`)
   to verify the BCs, forcing sign, and that turbulence trips, before GPU runs.
7. **Set the tidal period** `WEDGE_TAU` to your Thwaites value if you use the
   oscillatory drive (`WEDGE_TIDAL=true`); otherwise the steady drive gives one
   fixed tidal phase (one L⁺ point) per run.

## How this feeds Section 4

- Each run yields a point (L⁺, f) — replaces the schematic Rosevear curve in
  Figure 6(b) with DNS diagnostics.
- The tidally averaged `f` and the % melt reduction fill the two `\note[CL]`
  placeholders in the §4 text.
- The confirmed suppression justifies the multiplicative factor `f(Ri) ≤ 1` in
  the reduced closure, Eq. (17).

## Open modelling choices worth deciding

- **Meltwater stratification vs imposed N².** With `N2 = 0` the stratification
  is generated self-consistently by melt (cleanest test of the wedge mechanism);
  imposed `N² > 0` adds an ambient component. Consider one column of each.
- **Steady vs oscillatory drive.** Steady runs give clean (L⁺, f) points;
  a single oscillatory run additionally shows the *within-cycle* trajectory
  through L⁺ space (nice for a figure, but the diagnostics are phase-dependent).
- **Bed roughness.** The 1-D model's roughness `D_R` is not represented by a
  flat bed; if the bed roughness matters for u\*, add roughness elements or a
  drag parameterization at z=0 (a second-order refinement).
