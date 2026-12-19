#!/usr/bin/env python3
"""
plot_sweep_vort.py: late-time spanwise vorticity for the velocity sweep
(manuscript Fig. 6), drawn at true 1:1 aspect ratio in x and z.

Reads sweep_export.npz (keys <TAG>_omf, <TAG>_omft, x, z) and writes a 2x2
panel figure. The vertical grid is stretched toward the ice, so the fields
are drawn with pcolormesh on the real cell edges rather than imshow.

Usage:
  python plot_sweep_vort.py [--npz path/to/sweep_export.npz] [--out sweep_vort_final.png]
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASES = [("UB05", 5), ("UB10", 10), ("UB15", 15), ("UB20W9b", 20)]
VMAX = 10.0          # color saturation (1/s); strongly saturated to show interior eddies
LX, D = 0.30, 0.15   # domain length and gap thickness (m)
ZBOT = -0.10         # lower plot limit (m); only the top 10 cm below the ice is shown


def edges_from_centers(c, lo, hi):
    """Cell edges from cell centers, with the outer edges fixed at lo and hi."""
    mid = 0.5 * (c[1:] + c[:-1])
    return np.concatenate(([lo], mid, [hi]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", default="sweep_export.npz")
    ap.add_argument("--out", default="sweep_vort_final.png")
    a = ap.parse_args()

    d = np.load(a.npz)
    x, z = d["x"], d["z"]
    if z[0] > z[-1]:
        raise ValueError("expected z increasing from bed to ice")
    xe = edges_from_centers(x, 0.0, LX) * 100   # cm
    ze = edges_from_centers(z, -D, 0.0) * 100   # cm, ice at z = 0

    fig, axs = plt.subplots(2, 2, figsize=(7.0, 3.0), sharex=True, sharey=True,
                            constrained_layout=True)
    for k, (ax, (tag, U)) in enumerate(zip(axs.flat, CASES)):
        om = d[tag + "_omf"][-1]       # last saved snapshot, shape (nz, nx)
        t = d[tag + "_omft"][-1]
        pc = ax.pcolormesh(xe, ze, om, cmap="RdBu_r", vmin=-VMAX, vmax=VMAX,
                           shading="flat", rasterized=True)
        ax.set_ylim(ZBOT * 100, 0)
        ax.set_aspect("equal")
        ax.set_title("(%s) $U$ = %d cm s$^{-1}$, $t$ = %g s" % ("abcd"[k], U, t),
                     loc="left", fontsize=9)
        ax.tick_params(labelsize=8)
        if k >= 2:
            ax.set_xlabel("$x$ (cm)", fontsize=9)
        if k % 2 == 0:
            ax.set_ylabel("$z$ (cm)", fontsize=9)
    cb = fig.colorbar(pc, ax=axs, shrink=0.8, extend="both", pad=0.02)
    cb.set_label(r"$\omega_y$ (s$^{-1}$)", fontsize=9)
    cb.set_ticks([-10, -5, 0, 5, 10])
    cb.ax.tick_params(labelsize=8)
    fig.savefig(a.out, dpi=300, facecolor="white")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
