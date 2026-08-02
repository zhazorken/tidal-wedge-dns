# =====================================================================
#  wedge_dns.jl
#  DNS of the tidally pumped grounding-zone WEDGE as a confined, melting
#  planar channel (Poiseuille / squeezing flow).  Section 4 companion.
#
#  Derived from your meter-scale ice-ocean DNS (iceplume 2.jl): SAME
#  Oceananigans API, SAME three-equation melt BC (get_T0/get_S0 verbatim),
#  SAME molecular closure (Pr≈14, Sc≈2500), progress/checkpoint pattern.
#
#  ADAPTED to the confined wedge:
#    - ice melt BC at the TOP (z→0), no-slip INSULATING BED at the bottom;
#    - streamwise (x) and spanwise (y) PERIODIC;
#    - driven by a mean or oscillatory (tidal) streamwise body force,
#      instead of a vertical-face buoyant plume;
#    - a near-bed restoring holds the thermal driving ΔT (the "warm-water
#      reservoir" the tidal flush supplies) so Γ_T, Γ_S reach steady state.
#
#  Runs 2D on CPU (auto small grid, Ny=1) for a smoke test, and 3D on GPU
#  for production.  Sweep parameters come from ENV (see README/run scripts).
# =====================================================================

using Oceananigans
using Oceananigans.Units
using Oceananigans.Solvers: ConjugateGradientPoissonSolver
using Oceananigans.Fields: interior
using Printf
using CUDA: has_cuda_gpu, @allowscalar
using Statistics: mean
using NCDatasets            # NetCDF backend for NetCDFWriter

#+++ Preamble
rundir = @__DIR__
getf(k,d) = parse(Float64, get(ENV, k, string(d)))
geti(k,d) = parse(Int,     get(ENV, k, string(d)))
getb(k,d) = parse(Bool,    get(ENV, k, string(d)))
#---

#+++ High level options
const TIDAL = getb("WEDGE_TIDAL", false)     # steady Poiseuille vs oscillatory drive
const RUNTAG = get(ENV, "WEDGE_TAG", "test2d")
if has_cuda_gpu()
    arch = GPU()
else
    arch = CPU()
end
#---

#+++ Grid: confined wedge (ice at top, no-slip bed at bottom)
params = (; Lx = getf("WEDGE_LX", 0.15),      # along-wedge (streamwise) [m] — minimal box
            Ly = getf("WEDGE_LY", 0.075),     # spanwise [m]
            Lz = getf("WEDGE_D",  0.15),      # gap thickness = water-column thickness [m]
            Nx = geti("WEDGE_NX", 192),
            Ny = geti("WEDGE_NY", 48),        # Δy⁺≈2–8 across the sweep — resolved; halves cost vs 96
            Nz = geti("WEDGE_NZ", 512),
          )
if arch == CPU()                              # laptop / login-node smoke test -> 2D
    params = (; params..., Nx = 96, Ny = 1, Nz = 128)
end
const Lx = params.Lx
const Lz = params.Lz
Nz = params.Nz

# Stretch faces toward the ICE (top), as in iceplume 2.jl (resolves the
# ~0.4 mm salt sublayer at Sc=2500). z runs from -Lz (bed) to 0 (ice).
refinement = 100
stretching = 12
h(k) = (k - 1) / params.Nz
ζ₀(k) = 1 + (h(k) - 1) / refinement
Σ(k)  = (1 - exp(-stretching * h(k))) / (1 - exp(-stretching))
z_faces(k) = params.Lz * (ζ₀(k) * Σ(k) - 1)

# Advection is selected HERE (not at model build) so the grid halo can be sized for it:
# WENO(order=n) needs halo (n+1)/2; Centered needs <=2; default 3. WEDGE_WENO_ORDER = 5|7|9.
const ADV = lowercase(get(ENV, "WEDGE_ADVECTION", "weno"))
const WENO_ORDER = geti("WEDGE_WENO_ORDER", 5)
hreq = startswith(ADV, "centered") ? 3 : max(3, div(WENO_ORDER + 1, 2))

grid = RectilinearGrid(arch,
                       size = (params.Nx, params.Ny, params.Nz),
                       halo = (hreq, hreq, hreq),                  # <- wide enough for WENO_ORDER
                       x = (0, params.Lx),
                       y = (-params.Ly/2, +params.Ly/2),
                       z = z_faces,
                       topology = (Periodic, Periodic, Bounded))   # <- streamwise periodic
@info "Grid" grid
let zf = [z_faces(k) for k in 1:Nz+1]
    @info @sprintf("Δz at ice ≈ %.1f μm ; Δz mid ≈ %.2f mm ; Δx = %.2f mm",
                   1e6*(zf[end]-zf[end-1]), 1e3*(zf[Nz÷2+1]-zf[Nz÷2]), 1e3*params.Lx/params.Nx)
end
#---

#+++ Sweep + physical parameters (ENV-overridable knobs set L⁺ — see run_matrix.md)
const a_s = -5.73e-2        # freezing-point slope [°C/psu]  (T_b = a_s S_b)
params = (; params...,
          S0  = getf("WEDGE_S0", 34.4),                 # far-field salinity [psu]
          ΔT0 = getf("WEDGE_DT", 1.0),                  # thermal driving [°C]
          N²  = getf("WEDGE_N2", 0.0),                  # background strat. [s⁻²]
          u★  = getf("WEDGE_USTAR", 4.0e-3),            # target friction velocity [m/s]
          τtide = getf("WEDGE_TAU", 44700.0),           # tidal period [s]
          σr  = getf("WEDGE_RESTORE", 1/300.0),         # near-bed T,S restoring rate [1/s]
          )
const T∞ = a_s*params.S0 + params.ΔT0                    # far-field temperature [°C]
params = (; params...,
          T∞ = T∞, S∞ = params.S0,
          Gx = 2 * 1027.0 * params.u★^2 / params.Lz,     # mean streamwise pressure gradient
          )
#---

#+++ Streamwise drive (Poiseuille) or tidal squeeze  +  near-bed reservoir restoring
@inline drive_u(x, y, z, t, p) = TIDAL ? (p.Gx/1027.0)*sin(2π*t/p.τtide) : p.Gx/1027.0
# mask ≈ 1 near the bed (z → -Lz), → 0 within a boundary layer of the ice (z → 0),
# so the near-ice gradients used for Γ_T,Γ_S stay clean.
@inline bed_mask(z) = clamp(-z/Lz, 0.0, 1.0)
@inline restore_T(x, y, z, t, T, p) = -bed_mask(z) * p.σr * (T - p.T∞)
@inline restore_S(x, y, z, t, S, p) = -bed_mask(z) * p.σr * (S - p.S∞)

# WEDGE_UBULK>0 -> hold the volume-mean streamwise velocity at UBULK (constant mass flux): a
# dynamically-adjusted UNIFORM body force — an emulated full-domain pressure gradient — imposed by a
# callback each step, with emergent no-slip shear layers at ice and bed. Gives a controlled STEADY
# flow at a chosen Reynolds number instead of the freely-accelerating fixed-pressure-gradient drive.
# WEDGE_UBULK=0 (default) -> the fixed pressure-gradient body force (Gx = 2 ρ u*^2 / Lz), as before.
const UBULK  = getf("WEDGE_UBULK", 0.0)
const FIXEDU = UBULK > 0

Fu = Forcing(drive_u, parameters = params)
FT = Forcing(restore_T, field_dependencies = :T, parameters = params)
FS = Forcing(restore_S, field_dependencies = :S, parameters = params)

# ROUGHNESS: a FIXED near-ice corrugation (scallop-like) the flow trips over → sheds vortices and
# forces transition, mimicking the rough/channelized real ice base. WEDGE_ROUGH = amplitude as a
# fraction of the drive speed (0 = smooth ice); WEDGE_ROUGHL = corrugation wavelength [m]. Applied to
# w, localized within ~3 mm of the ice (exp(z/δr), z≤0).
const ROUGH  = getf("WEDGE_ROUGH", 0.0)
const ROUGHL = getf("WEDGE_ROUGHL", 0.02)
Uref   = FIXEDU ? UBULK : 6*params.u★
rparams = (; Arough = ROUGH*Uref, kr = 2π/ROUGHL, δr = 0.003)
@inline rough_w(x, y, z, t, p) = p.Arough * exp(z/p.δr) * sin(p.kr*x) * cos(p.kr*y)
Fw_rough = Forcing(rough_w, parameters = rparams)

forcing = FIXEDU ? (T = FT, S = FS) : (u = Fu, T = FT, S = FS)
if ROUGH > 0
    forcing = (; forcing..., w = Fw_rough)
    @info "ROUGHNESS ON — near-ice corrugation" ROUGH ROUGHL
end
#---

# ===================================================================
#+++ MELT BC — three-equation ice–ocean thermodynamics (verbatim, iceplume 2.jl)
const L = 3.35e5
const c_w = 3974
const kappa_S = 7.2e-10
const kappa_T = 1.3e-7
# (no dz needed: the top-cell spacing cancels between the heat and salt balances)

function get_T0(x, y, t, T, S)
    bb = -T - L*kappa_S/(kappa_T*c_w)
    cc = L*kappa_S*a_s*S / (kappa_T*c_w)
    # GUARD the discriminant: WENO overshoots can transiently push a near-interface
    # cell's (T,S) unphysical, driving bb²-4cc < 0 -> sqrt throws a DomainError inside
    # the GPU kernel (the crash we were mis-attributing to the pressure solver). Clamp to
    # 0 (the degenerate/freezing vertex); only ever active on unphysical overshoot cells.
    disc = bb^2 - 4*cc
    return (-bb - sqrt(max(disc, zero(disc))))/2
end
function get_S0(x, y, t, T, S)
    T0 = get_T0(x, y, t, T, S)
    return T0/a_s
end

# WEDGE_MELT=true -> the three-equation melt Value BC at the ice (production).
# WEDGE_MELT=false -> insulating (no-flux) top: removes the sharp interface so we can test whether
#                     the base numerics (pressure solve + advection) are stable on their own.
const MELT = getb("WEDGE_MELT", true)
if MELT
    T_bcs = FieldBoundaryConditions(top = ValueBoundaryCondition(get_T0, field_dependencies=(:T, :S)))
    S_bcs = FieldBoundaryConditions(top = ValueBoundaryCondition(get_S0, field_dependencies=(:T, :S)))
else
    T_bcs = FieldBoundaryConditions()   # default: no-flux top+bottom
    S_bcs = FieldBoundaryConditions()
end
# bottom (bed) defaults to no-flux -> insulating.  no-slip velocity walls:
u_bcs = FieldBoundaryConditions(top = ValueBoundaryCondition(0), bottom = ValueBoundaryCondition(0))
v_bcs = FieldBoundaryConditions(top = ValueBoundaryCondition(0), bottom = ValueBoundaryCondition(0))
boundary_conditions = (u=u_bcs, v=v_bcs, T=T_bcs, S=S_bcs)
# ===================================================================

#+++ Construct model
closure = ScalarDiffusivity(VerticallyImplicitTimeDiscretization(), ν=1.8e-6, κ=(T=1.3e-7, S=7.2e-10))

# The wedge is ~horizontal (ice on top, gravity −z), so standard SeawaterBuoyancy.
# For a SLOPED wedge, wrap with tilted gravity — verify the BuoyancyForce signature
# for your Oceananigans version, which takes the formulation positionally:
#   θ = getf("WEDGE_THETA", 0.0)
#   buoyancy = BuoyancyForce(SeawaterBuoyancy(...); gravity_unit_vector=(-sind(θ),0,-cosd(θ)))
buoyancy = SeawaterBuoyancy(equation_of_state=
               LinearEquationOfState(thermal_expansion=3.87e-5, haline_contraction=7.86e-4))

# Pressure solver — WEDGE_SOLVER = "fourier" (default) | "cg".
# Our grid is (Periodic, Periodic, Bounded) with a STRETCHED z. The FFT-based / Fourier-tridiagonal
# (FACR) solver is the EXACT, standard, and far cheaper (compile + per-step) choice for exactly this
# geometry — Oceananigans auto-selects it when no pressure_solver is passed. CG is only needed for an
# immersed boundary or >1 stretched direction (your plume). The earlier DomainError was NOT this
# solver — it was the unguarded sqrt in the melt BC above (now clamped), so we can use the fast solver.
const SOLVER = lowercase(get(ENV, "WEDGE_SOLVER", "fourier"))
@info "Pressure solver" SOLVER

# Timestepper: WEDGE_TIMESTEPPER = QuasiAdamsBashforth2 (default) | RungeKutta3.
# RK3 has a much larger stability region than AB2, so it typically tolerates a several-times-larger
# Δt before the grid-scale blow-up seen here — worth a try to lift the ~6.5e-6 stability ceiling.
const TIMESTEPPER = Symbol(get(ENV, "WEDGE_TIMESTEPPER", "QuasiAdamsBashforth2"))
@info "Timestepper" TIMESTEPPER
# Advection: WEDGE_ADVECTION = weno (default; upwind, some numerical dissipation, implicit LES) |
# centered4 | centered2. Centered is non-dissipative in principle but blows up on this anisotropic
# grid (dx=0.78mm vs dz=12um at ice; the 2dx mode is undamped) -- see UB20D. Prefer higher-order
# WENO: WEDGE_WENO_ORDER = 5 (default) | 7 | 9. ADV/WENO_ORDER/hreq are defined up at the grid.
advection_scheme = ADV in ("centered4","centered") ? Centered(order=4) :
                   ADV == "centered2"              ? Centered(order=2) : WENO(order=WENO_ORDER)
@info "Advection scheme" ADV WENO_ORDER hreq
_model_kwargs = (; advection = advection_scheme,       # <- grid is POSITIONAL in this Oceananigans
                   timestepper = TIMESTEPPER,
                   tracers = (:T, :S),
                   buoyancy = buoyancy,
                   closure = closure,
                   forcing = forcing,
                   boundary_conditions = boundary_conditions)

model = if SOLVER == "cg"
    NonhydrostaticModel(grid; pressure_solver = ConjugateGradientPoissonSolver(grid), _model_kwargs...)
else                                                    # "fourier"/"fft": let Oceananigans build the
    NonhydrostaticModel(grid; _model_kwargs...)         # FACR/Fourier-tridiagonal solver for stretched z
end
@info "Model" model
#---

#+++ Simulation (plain progress printer — no Oceanostics dependency)
# Timestep control. Vertical diffusion is IMPLICIT (VerticallyImplicitTimeDiscretization), so the
# wizard is driven by the ADVECTIVE CFL only. Enabling diffusive_cfl fought the implicit treatment
# and pinned Δt to the ~1 µs explicit-diffusion limit of the 3 µm near-ice cells. And the old
# min_Δt=1e-5 sat ABOVE the ~1e-6 safe start, so the wizard clamped Δt UP 10× on step 1 -> NaN.
# Now: start at the diffusive estimate, floor far below it, ramp up under the advective limit,
# cap max_Δt so an early (near-zero-velocity) step can't jump to a value that blows up once w grows.
Δt₀     = getf("WEDGE_DT0",    0.2 * minimum_zspacing(grid)^2 / 1.8e-6)
cfl     = getf("WEDGE_CFL",    0.3)
maxdt   = getf("WEDGE_MAXDT",  1e-3)
mindt   = getf("WEDGE_MINDT",  1e-9)
fixeddt = getf("WEDGE_FIXEDDT", 0.0)     # >0 -> constant Δt, NO wizard (stability debug knob)

stopiter = haskey(ENV,"WEDGE_STOPITER") ? geti("WEDGE_STOPITER",0) : typemax(Int)  # bound short stability tests
simulation = Simulation(model, Δt = (fixeddt > 0 ? fixeddt : Δt₀),
                        stop_time = getf("WEDGE_STOP", 10.0)seconds,        # short default; run scripts set it
                        stop_iteration = stopiter,                          # WEDGE_STOPITER=N -> stop after N steps
                        wall_time_limit = getf("WEDGE_WALLLIMIT", Inf))     # secs of wall-clock; stop+checkpoint before PBS kills

if fixeddt <= 0
    wizard = TimeStepWizard(cfl=cfl, max_change=1.05, min_change=0.2, max_Δt=maxdt, min_Δt=mindt)
    simulation.callbacks[:wizard] = Callback(wizard, IterationInterval(5))
end

# Constant-mass-flux controller: hold the volume-mean ⟨u⟩ at UBULK by a uniform shift each step,
# i.e. the impulse of a dynamically-adjusted, spatially-uniform pressure gradient. The uniform shift
# has zero gradient (leaves tendencies unchanged); the no-slip walls keep the emergent shear layers.
if FIXEDU
    ubar_op = Field(Average(model.velocities.u, dims=(1,2,3)))   # volume-weighted mean streamwise velocity
    Gx_eff  = Ref(0.0)                             # emulated mean pressure gradient (diagnostic)
    function fix_massflux!(sim)
        compute!(ubar_op)
        Δu = UBULK - @allowscalar(ubar_op[1, 1, 1])
        interior(sim.model.velocities.u) .+= Δu
        Gx_eff[] = Δu / sim.Δt
        return nothing
    end
    simulation.callbacks[:massflux] = Callback(fix_massflux!, IterationInterval(1))
    @info "Drive: constant mass flux — holding ⟨u⟩ (m/s)" UBULK
else
    @info "Drive: fixed pressure gradient — Gx (Pa/m)" params.Gx
end

start_time = time_ns() * 1e-9
function progress(sim)
    umax = maximum(abs, sim.model.velocities.u)
    @info @sprintf("iter %d  t = %.3f s  Δt = %.2e s  max|u| = %.3e m/s  wall = %.1f s",
                   iteration(sim), time(sim), sim.Δt, umax, time_ns()*1e-9 - start_time)
end
simulation.callbacks[:progress] = Callback(progress, IterationInterval(20))
@info "Simulation" simulation
#---

#+++ Initial conditions: uniform T∞, S0 (+ optional strat), Poiseuille seed + noise
u, v, w = model.velocities
T = model.tracers.T; S = model.tracers.S
Sic(x, y, z) = params.S0 + (params.N² * 1027.0 / (9.81 * 7.86e-4)) * z   # z<0; fresher toward ice if N²>0
Tic(x, y, z) = params.T∞
# Trip to turbulence: broadband perturbation on ALL velocity components, scaled to the peak
# Poiseuille speed. WEDGE_NOISE is now the FRACTIONAL amplitude (0.1 = 10% of peak). A weak
# u-only seed (the old 1e-3 m/s) decays and never excites the subcritical transition.
# Seed the velocity near the TURBULENT centerline (U_c ≈ 18 u* for Re_τ~400), not 6u*: the driven
# spin-up from a low seed to the real ~17 cm/s takes minutes, and a low seed sits subcritical and
# relaminarizes. WEDGE_USEED sets the seed as a multiple of u* (18 ≈ turbulent centerline).
# FIXEDU: seed the parabola so its volume mean ≈ UBULK (U_c = 1.5·UBULK) — no initial jolt for the
# mass-flux controller. PG mode: seed near the turbulent centerline (USEED·u*).
Upeak = FIXEDU ? 1.5*UBULK : getf("WEDGE_USEED", 18.0) * params.u★
amp   = getf("WEDGE_NOISE", 0.10) * Upeak
uic(x, y, z) = Upeak * (1 - (z/(Lz/2) + 1)^2) + amp*randn()
vic(x, y, z) = amp*randn()
wic(x, y, z) = amp*randn()
set!(model, u=uic, v=vic, w=wic, T=Tic, S=Sic)
#---

#+++ Outputs (interface slice + y-averaged profiles/fluxes for Γ_T, Γ_S, u*, L⁺)
# WEDGE_OUTDIR sends outputs + checkpoints off the repo (e.g. /glade/work/$USER/wedge_runs).
outdir = get(ENV, "WEDGE_OUTDIR", ".")
mkpath(outdir)
checkpointer_prefix = "checkpoint_wedge_$(RUNTAG)"
overwrite_existing = !any(startswith("$(checkpointer_prefix)_iteration"),
                          isdir(outdir) ? readdir(outdir) : String[])

# interface (ice) slice: interface T,S -> melt rate and interface state
simulation.output_writers[:interface] =
    NetCDFWriter(model, (; T, S), filename=joinpath(outdir, "wedge_$(RUNTAG)_interface.nc"),
                       schedule=TimeInterval(1.0), indices=(:, :, grid.Nz),
                       overwrite_existing=overwrite_existing)

# y-averaged profiles and turbulent fluxes for the transfer coefficients
wT = Field((@at (Center, Center, Center) w*T))
wS = Field((@at (Center, Center, Center) w*S))
uw = Field((@at (Center, Center, Center) u*w))
T_yavg = Average(T, dims=2); S_yavg = Average(S, dims=2); u_yavg = Average(u, dims=2)
wT_yavg = Average(wT, dims=2); wS_yavg = Average(wS, dims=2); uw_yavg = Average(uw, dims=2)
simulation.output_writers[:profiles] =
    NetCDFWriter(model, (; T_yavg, S_yavg, u_yavg, wT_yavg, wS_yavg, uw_yavg),
                       filename=joinpath(outdir, "wedge_$(RUNTAG)_profiles.nc"),
                       schedule=AveragedTimeInterval(2seconds, window=2seconds),
                       overwrite_existing=overwrite_existing)

# WEDGE_SLICES=true -> full-field 2D slices for turbulence-structure / vorticity movies:
#   x–z slice at mid-span, y–z slice at mid-stream, plus spanwise vorticity ω_y = ∂u/∂z − ∂w/∂x.
# This is the instantaneous 3D structure (NOT y-averaged) — what shows streamwise breakdown to turbulence.
if getb("WEDGE_SLICES", false)
    # Interpolate everything to cell CENTERS so the sliced NetCDF fields share one grid location.
    uc = Field(@at (Center, Center, Center) u)
    wc = Field(@at (Center, Center, Center) w)
    ωy = Field(@at (Center, Center, Center) (∂z(u) - ∂x(w)))   # spanwise vorticity ω_y
    jmid = max(1, grid.Ny ÷ 2); imid = max(1, grid.Nx ÷ 2)
    slicedt = getf("WEDGE_SLICEDT", 0.5)
    @info "SLICES ON — writing x–z & y–z slices + ω_y" slicedt jmid imid
    simulation.output_writers[:xz] =
        NetCDFWriter(model, (; u=uc, w=wc, S, ωy), filename=joinpath(outdir, "wedge_$(RUNTAG)_xz.nc"),
                     schedule=TimeInterval(slicedt), indices=(:, jmid, :),
                     overwrite_existing=overwrite_existing)
    simulation.output_writers[:yz] =
        NetCDFWriter(model, (; u=uc, w=wc, S), filename=joinpath(outdir, "wedge_$(RUNTAG)_yz.nc"),
                     schedule=TimeInterval(slicedt), indices=(imid, :, :),
                     overwrite_existing=overwrite_existing)
end

# energetics (Oceanostics) — OPTIONAL turbulence diagnostics. Re-enable once the
# core run works, matching the Oceanostics API in your iceplume 2.jl:
#   using Oceanostics
#   ε = KineticEnergyDissipationRate(model); TKE = TurbulentKineticEnergy(model)
#   simulation.output_writers[:energetics] =
#       NetCDFWriter(model, (; ε_yavg=Average(ε, dims=2), TKE_yavg=Average(TKE, dims=2)),
#                          filename="wedge_$(RUNTAG)_energetics.nc",
#                          schedule=TimeInterval(2seconds), overwrite_existing=overwrite_existing)

simulation.output_writers[:checkpointer] =
    Checkpointer(model, schedule=TimeInterval(getf("WEDGE_CHECKPT",120.0)seconds), dir=outdir,
                 prefix=checkpointer_prefix, cleanup=true)
#---

#+++ Go (pickup=true resumes from a checkpoint if present)
run!(simulation; pickup=true)
@info "Done" RUNTAG
#---
