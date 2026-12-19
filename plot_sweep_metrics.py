#!/usr/bin/env python3
"""
plot_sweep_metrics.py: transition diagnostics for the velocity sweep
(manuscript Fig. 7), read from sweep_export.npz.

Panels: (a) RMS of the x-varying part of omega_y, (b) maximum speed,
(c) late-time mean velocity profile scaled by the bulk speed,
(d) RMS of the spanwise velocity fluctuation.

Usage:
  python plot_sweep_metrics.py [--npz sweep_export.npz] [--out sweep_transition_metrics.png]
"""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASES = [("UB05", 5, "#2b5ca8"), ("UB10", 10, "#2a9d8f"),
         ("UB15", 15, "#e08e1b"), ("UB20W9b", 20, "#c0392b")]
LX = 0.30  # domain length (m)

plt.rcParams.update({"font.size": 11, "axes.labelsize": 12, "legend.fontsize": 10,
                     "xtick.labelsize": 10, "ytick.labelsize": 10})


def label(ax, s):
    ax.set_title(s, loc="left", fontsize=12, fontweight="bold")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", default="sweep_export.npz")
    ap.add_argument("--out", default="sweep_transition_metrics.png")
    a = ap.parse_args()
    d = np.load(a.npz)
    z = d["z"] * 100  # cm, ice at 0

    fig, axs = plt.subplots(2, 2, figsize=(9.0, 6.6), constrained_layout=True)
    (ax1, ax2), (ax3, ax4) = axs
    for tag, U, c in CASES:
        t = d[tag + "_t"] * (U / 100) / LX            # flow-through times
        lab = "%d cm s$^{-1}$" % U
        ax1.semilogy(t, d[tag + "_vfrms"], color=c, lw=1.5, label=lab)
        ax2.plot(t, d[tag + "_umax"] * 100, color=c, lw=1.5, label=lab)
        ax3.plot(d[tag + "_uprof"] / (U / 100), z, color=c, lw=1.8, label=lab)
        ax4.plot(t, d[tag + "_su"] * 100, color=c, lw=1.2, label=lab)

    ax1.set_ylabel(r"$\omega_y'$ RMS (s$^{-1}$)")
    ax1.set_ylim(1e-4, 2e3)
    ax2.set_ylabel(r"max $|u|$ (cm s$^{-1}$)")
    ax4.set_ylabel(r"$v'$ RMS (cm s$^{-1}$)")
    for ax in (ax1, ax2, ax4):
        ax.set_xlabel(r"$tU/L_x$")
        ax.set_xlim(0, 100)
    ax3.axvline(1.5, color="0.5", ls=":", lw=1)
    ax3.text(1.47, -0.9, "laminar peak", ha="right", fontsize=10, color="0.4")
    ax3.set_xlabel(r"$\langle u\rangle / U$")
    ax3.set_ylabel(r"$z$ (cm)")
    ax3.set_ylim(-15, 0)
    for ax, s in zip(axs.flat, "abcd"):
        ax.grid(alpha=0.25)
        label(ax, "(%s)" % s)
    ax2.legend(loc="lower right", bbox_to_anchor=(1.0, 0.12), frameon=False)
    fig.savefig(a.out, dpi=300, facecolor="white")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
