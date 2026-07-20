# Wedge DNS — run matrix and L⁺ mapping

Goal: map the effective turbulent transfer coefficients Γ_T, Γ_S (and hence the
suppression factor **f = Γ_T/Γ_T⁰**) as a function of the boundary-layer
stability parameter **L⁺ = −u\*⁴ / (ν κ_vk B₀)**, so that Figure 6(b) of the
manuscript can be replaced with DNS-diagnosed points instead of the Rosevear
(2022) fit.

## Strategy

`L⁺` is **diagnosed, not prescribed** — it emerges from the resolved wall
stress (`u*`) and interfacial buoyancy flux (`B₀`). We therefore sweep the two
knobs that move the boundary layer along the L⁺ axis:

- **U** (drive amplitude, `Ustar_target` in `wedge_dns.jl`): higher velocity →
  larger `u*` → higher L⁺ → less suppression. This is the tidal-phase proxy
  (slack → flush).
- **ΔT** (thermal driving, `ΔT0`): more melt → more freshwater → larger
  stabilizing `B₀` → lower L⁺ → more suppression.

Optionally also vary the imposed background stratification `N2 ∈ {0, 5e-5, 1e-4,
2e-4}` s⁻² (same values as the vertical-face paper) to separate ambient from
meltwater-driven stratification.

## Proposed runs (D = 0.15 m, S₀ = 34.4 psu)

Pre-estimates use m ∝ U ΔT and a law-of-the-wall u\* = √C_d · U (C_d = 0.0022)
purely to design the sweep; the DNS returns the self-consistent values.

| run | U (cm/s) | ΔT (°C) | u\* (mm/s) | m (m/yr) | est. L⁺ | regime (expected) |
|-----|---------:|--------:|-----------:|---------:|--------:|-------------------|
| W1  | 0.5      | 1.0     | 0.23       | 1.1      | ~0      | diffusive-convective |
| W2  | 1.0      | 1.0     | 0.47       | 2.2      | 4       | diffusive-convective |
| W3  | 2.0      | 1.0     | 0.94       | 4.3      | 29      | diffusive-convective |
| W4  | 5.0      | 1.0     | 2.35       | 11       | 451     | diffusive-convective |
| W5  | 10.0     | 1.0     | 4.69       | 22       | 3 600   | stratified |
| W6  | 10.0     | 0.3     | 4.69       | 6.5      | 12 000  | stratified |
| W7  | 20.0     | 0.3     | 9.38       | 13       | 96 000  | well-mixed |
| W8  | 20.0     | 0.1     | 9.38       | 4.3      | 290 000 | well-mixed |

This brackets the full transition: W1–W4 sit in the strongly suppressed
regime, W5–W6 in the stratified transition where the Rosevear fit is valid
(L⁺ > 2500), and W7–W8 recover the well-mixed limit (f → 1).

**Minimum-viable subset (what `submit_sweep.sh` runs).** For the first-order
points in §4 you do not need all eight. Three cases in a trimmed 3D box are
enough to show suppression, its regime dependence, and a magnitude for f:
**W4** (L⁺ ~ 450, suppressed, realistic wedge U ≈ 5 cm/s), **W5** (L⁺ ~ 3600,
transition), and **W7** (L⁺ ~ 9.6×10⁴, well-mixed anchor, f → 1). Overlay these
three points on the Rosevear (2022) curve in Fig. 6(b). Add W2/W3 later only if
you want to pin the deeply-suppressed tail, or the full set for a quantitative
fit. The box is trimmed to L_x = 0.15 m, L_y = 0.075 m, 192×48×512 (~4.7×10⁶
cells) with the ~3 µm near-ice spacing preserved. Spanwise is Δy⁺≈2–8 across
the sweep (resolved for wall-bounded DNS), matching the ~1 mm horizontal
spacing of the vertical-face DNS; this halves the cost versus Ny=96.

**Physical headline for the paper:** at the wedge's low velocities and strong
meltwater stratification, the boundary layer sits *mostly in the suppressed
regime* except near peak flush — direct support for "melt reduced but not
extinguished," and the reason the constant-coefficient closure is an upper bound.

## Diagnostics to compute per run (time-averaged over the final statistically steady window)

```
Q_T  = ρw cw κT ⟨∂T/∂z⟩_ice            # interfacial heat flux   [W m⁻²]
Q_S  = ρw    κS ⟨∂S/∂z⟩_ice            # interfacial salt flux
m    = Q_S / (ρi S_b)                   # melt rate               [m s⁻¹]
u*   = sqrt(ν ⟨|∂u/∂z|⟩_ice)            # friction velocity       [m s⁻¹]
B0   = g( αT Q_T/(ρ0 cw) − βS Q_S/ρ0 )  # interfacial buoyancy flux [m² s⁻³]
Γ_T  = Q_T / (ρw cw U ΔT)               # heat transfer coefficient
Γ_S  = Q_S / (ρw    U ΔS)               # salt transfer coefficient
L⁺   = − u*⁴ / (ν κ_vk B0)  ,  κ_vk = 0.41
f    = Γ_T / Γ_T⁰ ,   Γ_T⁰ = 0.0113
```

Plot `f` vs `L⁺` (log x) and overlay the Rosevear (2022) fit currently drawn in
Figure 6(b); the DNS points replace the schematic curve. Report the tidally
averaged `f` (weight the phase distribution of U over a tidal cycle) and the
resulting % reduction in mean melt — the two numbers flagged in §4.

## Resolution / cost notes

- Near-ice spacing must resolve the salt (Batchelor) sublayer, δ_S ≈ 0.4 mm; the
  stretched grid targets Δz ≈ 10 μm at the ice (printed at startup — confirm).
- Reference grid 384 × 192 × 512 ≈ 3.8×10⁷ cells; a GPU (Oceananigans) run.
  Start with a coarse CPU smoke test (`arch = CPU()`, Nz = 128) to validate the
  BCs and forcing before committing GPU time.
- Run each case to statistical steady state, then average over the final window
  (the vertical-face paper used the last 200 s); confirm convergence of Q_T, Q_S.
