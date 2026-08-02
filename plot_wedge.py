#!/usr/bin/env python3
"""
plot_wedge.py — standard diagnostics for a wedge DNS run.

Reads   wedge_<TAG>_interface.nc   (ice-cell T,S time series)
        wedge_<TAG>_profiles.nc    (y-averaged T,S,u and fluxes, time-avg windows)
and produces
  (a) interface melt rate vs time,
  (b) boundary-layer profiles T(z), S(z),
  (c) velocity profile u(z) with u*,
  (d) a diagnostics panel: Γ_T, Γ_S, u*, B0, L+, f,
plus a one-line (L+, f) record appended to wedge_diagnostics.csv so the
W4/W5/W7 points can be collected and dropped onto Fig. 6(b).

Usage:
  python plot_wedge.py TAG [--dir .] [--avg 3]
    TAG    run tag, e.g. W4  (files wedge_W4_interface.nc / _profiles.nc)
    --dir  folder containing the .nc files (default: current dir)
    --avg  number of trailing profile time-records to average (default 3)

Diagnostic conventions follow Rosevear et al. (2022): the transfer
coefficients are defined on the friction velocity,
    F_T = Γ_T u* ΔT ,  F_S = Γ_S u* ΔS ,
so Γ_T = F_T/(u* ΔT).  L+ = -u*^4/(ν κ_vk B0),  f = Γ_T/Γ_T0.
"""
import os, sys, argparse
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- physical constants (match wedge_dns.jl) -------------------------
ν, κT, κS = 1.8e-6, 1.3e-7, 7.2e-10
ρw, ρi, cw, Lf = 1027.0, 917.0, 3974.0, 3.35e5
α, β, g = 3.87e-5, 7.86e-4, 9.81
a_s = -5.73e-2
κvk, ΓT0, ΓS0 = 0.41, 0.0113, 3.8e-4
SECS_PER_YR = 3.15e7


def get_T0(T, S):
    """Interface temperature from the 3-equation BC (matches wedge_dns.jl)."""
    bb = -T - Lf * κS / (κT * cw)
    cc = Lf * κS * a_s * S / (κT * cw)
    return (-bb - np.sqrt(bb**2 - 4 * cc)) / 2


def hdims(da):
    """horizontal dims (x/y) to average over, leaving z + time."""
    return [d for d in da.dims if d[0] in ("x", "y")]


def zname(ds):
    for c in ("z_aac", "zC", "z"):
        if c in ds.coords or c in ds.dims:
            return c
    raise KeyError("no z coordinate found")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--dir", default=".")
    ap.add_argument("--avg", type=int, default=3)
    args = ap.parse_args()

    ip = os.path.join(args.dir, f"wedge_{args.tag}_interface.nc")
    pp = os.path.join(args.dir, f"wedge_{args.tag}_profiles.nc")
    di = xr.open_dataset(ip)
    dp = xr.open_dataset(pp)

    # ---------- (a) melt-rate time series from the ice-cell T,S ----------
    ti = di["time"].values
    Tc = di["T"].mean(dim=hdims(di["T"])).values.squeeze()   # ice-cell T(t)
    Sc = di["S"].mean(dim=hdims(di["S"])).values.squeeze()
    zc_i = float(di[zname(di)].values.reshape(-1)[-1])         # ice-cell height (<0)
    dz_i = abs(zc_i)                                           # dist. to interface (z=0)
    T0t = get_T0(Tc, Sc)                                       # interface T(t)
    FT_t = κT * (Tc - T0t) / dz_i                              # ocean->ice heat flux (>0 = melting)
    mdot_t = ρw * cw * FT_t / (ρi * Lf) * SECS_PER_YR          # melt rate [m/yr]

    # ---------- profiles: time-average the last N windows ----------
    zc = dp[zname(dp)].values
    n = min(args.avg, dp.sizes["time"])
    def pavg(name):
        return dp[name].isel(time=slice(-n, None)).mean("time").mean(dim=hdims(dp[name])).values.squeeze()
    Tz, Sz, uz = pavg("T_yavg"), pavg("S_yavg"), pavg("u_yavg")
    wT = pavg("wT_yavg") if "wT_yavg" in dp else None
    wS = pavg("wS_yavg") if "wS_yavg" in dp else None

    # orient so index -1 is the ICE (max z), 0 is the BED (min z)
    if zc[0] > zc[-1]:
        zc, Tz, Sz, uz = zc[::-1], Tz[::-1], Sz[::-1], uz[::-1]
        if wT is not None: wT = wT[::-1]
        if wS is not None: wS = wS[::-1]

    # ---------- wall gradients & diagnostics at the ice ----------
    T_top, S_top, u_top = Tz[-1], Sz[-1], uz[-1]
    dz_top = abs(zc[-1])                       # ice cell -> interface (z=0)
    T0 = get_T0(T_top, S_top); S0 = T0 / a_s   # interface state
    FT = κT * (T_top - T0) / dz_top            # ocean->ice heat flux [K m/s], >0 = melting
    FS = κS * (S_top - S0) / dz_top            # ocean->ice salt flux [psu m/s], >0 = melting
    dudz = abs(u_top) / dz_top                 # no-slip ice wall
    ustar = np.sqrt(ν * dudz)
    B0 = g * (α * FT - β * FS)                 # interfacial buoyancy flux [m^2/s^3]

    # far-field (bed side) reference and driving
    T_far, S_far = Tz[0], Sz[0]
    dT = T_far - T0
    dS = S_far - S0
    U = np.nanmean(np.abs(uz))                 # bulk speed

    mdot = ρw * cw * FT / (ρi * Lf) * SECS_PER_YR
    ΓT = FT / (ustar * dT) if (ustar > 0 and dT != 0) else np.nan
    ΓS = FS / (ustar * dS) if (ustar > 0 and dS != 0) else np.nan
    Lplus = -ustar**4 / (ν * κvk * B0) if B0 != 0 else np.nan
    f = ΓT / ΓT0

    # ---------- print + append CSV ----------
    print(f"[{args.tag}]  u*={ustar:.3e} m/s  ΔT={dT:.3f}°C  ΔS={dS:.3f}psu")
    print(f"          mdot={mdot:.2f} m/yr  B0={B0:.3e}  L+={Lplus:.1f}")
    print(f"          Γ_T={ΓT:.3e}  Γ_S={ΓS:.3e}  f=Γ_T/Γ_T0={f:.3f}")
    csv = os.path.join(args.dir, "wedge_diagnostics.csv")
    newfile = not os.path.exists(csv)
    with open(csv, "a") as fh:
        if newfile:
            fh.write("tag,ustar,dT,dS,mdot_m_per_yr,B0,Lplus,GammaT,GammaS,f\n")
        fh.write(f"{args.tag},{ustar:.4e},{dT:.4f},{dS:.4f},{mdot:.4f},"
                 f"{B0:.4e},{Lplus:.3f},{ΓT:.4e},{ΓS:.4e},{f:.4f}\n")

    # ---------- figure ----------
    fig, ax = plt.subplots(1, 4, figsize=(15, 4.0))
    ax[0].plot(ti, mdot_t, "-o", color="#b03a2e", ms=3)
    ax[0].set_xlabel("time (s)"); ax[0].set_ylabel("melt rate (m/yr)")
    ax[0].set_title("(a) interface melt rate", weight="bold", loc="left", fontsize=11)
    ax[0].grid(alpha=0.25)

    axb = ax[1].twiny()
    ax[1].plot(Tz, zc, color="#b03a2e", lw=1.8); axb.plot(Sz, zc, color="#1f4e6b", lw=1.8)
    ax[1].set_xlabel("T (°C)", color="#b03a2e"); axb.set_xlabel("S (psu)", color="#1f4e6b")
    ax[1].set_ylabel("z (m)")
    ax[1].set_title("(b) T, S boundary layer", weight="bold", loc="left", fontsize=11)
    ax[1].grid(alpha=0.25)

    ax[2].plot(uz * 100, zc, color="#1f4e6b", lw=1.8)
    ax[2].set_xlabel("u (cm/s)"); ax[2].set_ylabel("z (m)")
    ax[2].set_title("(c) velocity profile", weight="bold", loc="left", fontsize=11)
    ax[2].grid(alpha=0.25)

    ax[3].axis("off")
    txt = (f"RUN  {args.tag}\n"
           f"────────────\n"
           f"u*     = {ustar:.3e} m/s\n"
           f"ΔT     = {dT:.3f} °C\n"
           f"ΔS     = {dS:.3f} psu\n"
           f"melt   = {mdot:.2f} m/yr\n"
           f"B0     = {B0:.2e} m²/s³\n"
           f"L+     = {Lplus:.0f}\n"
           f"Γ_T    = {ΓT:.2e}\n"
           f"Γ_S    = {ΓS:.2e}\n"
           f"f      = {f:.3f}\n"
           f"(Γ_T0  = {ΓT0})")
    ax[3].text(0.02, 0.98, txt, va="top", ha="left", family="monospace", fontsize=11)
    ax[3].set_title("(d) diagnostics", weight="bold", loc="left", fontsize=11)

    fig.suptitle(f"wedge DNS diagnostics — {args.tag}  (avg of last {n} window(s))", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(args.dir, f"wedge_{args.tag}_diagnostics.png")
    fig.savefig(out, dpi=160, bbox_inches="tight", facecolor="white")
    print(f"wrote {out}  and appended to {csv}")
    di.close(); dp.close()


if __name__ == "__main__":
    main()
