#!/usr/bin/env python3
"""
make_slice_movie.py TAG [--dir DIR] [--outdir DIR] [--fps N] [--stride N]

Reads  <DIR>/wedge_<TAG>_xz.nc  (streamwise-vertical slice; fields u, w, S, and
y-vorticity on center points) and writes, into --outdir (default = --dir):
  <TAG>_vort_movie.gif      animated y-vorticity  omega_y(x,z) over time
  <TAG>_uw_movie.gif        animated streamwise velocity  u(x,z) over time
  <TAG>_slices_montage.png  static montage: u / omega_y / S at a few times
and prints a stability/turbulence summary (max|u|(t), NaN check, vorticity RMS
first-vs-last -- decaying = laminar, growing = transition).

Pure ASCII, no xarray needed on the reader side is NOT true -- this uses netCDF4
via a tiny loader that falls back to xarray. Works with either installed.
Runs fine on a Casper login node; it's a couple minutes of matplotlib.

  module load conda && conda activate npl      # or your python w/ netCDF4+matplotlib
  python make_slice_movie.py UB20W9b --dir wedge_out --fps 8 --stride 1
"""
import os, sys, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def open_nc(path):
    """Return (varnames, getter(name)->ndarray, dims(name)->tuple, coord(name)->ndarray)."""
    try:
        import netCDF4
        ds = netCDF4.Dataset(path)
        names = list(ds.variables.keys())
        def get(n):  return np.asarray(ds.variables[n][:])
        def dims(n): return tuple(ds.variables[n].dimensions)
        def coord(n):return np.asarray(ds.variables[n][:])
        return names, get, dims, coord, ds
    except ImportError:
        import xarray as xr
        ds = xr.open_dataset(path)
        names = list(ds.variables.keys())
        def get(n):  return np.asarray(ds[n].values)
        def dims(n): return tuple(ds[n].dims)
        def coord(n):return np.asarray(ds[n].values)
        return names, get, dims, coord, ds


def save_gif(frames, out, fps):
    dur = 1.0 / fps
    try:
        import imageio.v2 as imageio
        imageio.mimsave(out, frames, duration=dur, loop=0)
    except Exception:
        from PIL import Image
        ims = [Image.fromarray(f) for f in frames]
        ims[0].save(out, save_all=True, append_images=ims[1:],
                    duration=int(dur * 1000), loop=0, optimize=False)
    print("wrote", out, "(%d frames)" % len(frames))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--dir", default=".")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--fps", type=float, default=8)
    ap.add_argument("--stride", type=int, default=1, help="use every Nth time frame (speed)")
    a = ap.parse_args()
    outdir = a.outdir or a.dir
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(a.dir, "wedge_%s_xz.nc" % a.tag)

    names, get, dims, coord, ds = open_nc(path)

    # fields = variables carrying a time axis + 2 spatial dims (u, w, S, vorticity);
    # this skips the 1-D grid-spacing variables, so we never hard-code the unicode name.
    fields = [n for n in names if "time" in dims(n) and len(dims(n)) >= 3]
    tvar = "time"
    t = coord(tvar)
    # vorticity = the field that isn't u / w / S
    vort = [n for n in fields if n not in ("u", "w", "S")]
    vort = vort[0] if vort else fields[-1]

    # coordinates from the vorticity variable's own dims (center-located)
    vd = dims(vort)
    xdim = [d for d in vd if d.startswith("x")][0]
    zdim = [d for d in vd if d.startswith("z")][0]
    x = coord(xdim) * 100.0   # cm
    z = coord(zdim) * 100.0   # cm

    def field(n):
        od = list(dims(n))
        it, iz, ix = od.index(tvar), od.index(zdim), od.index(xdim)
        arr = np.moveaxis(np.asarray(get(n)), (it, iz, ix), (0, 1, 2))
        while arr.ndim > 3:          # drop leftover singleton (e.g. the size-1 spanwise) axes
            arr = arr[..., 0]
        return arr

    U = field("u"); OM = field(vort)
    S = field("S") if "S" in fields else None

    # subsample time
    sl = slice(None, None, max(1, a.stride))
    t = t[sl]; U = U[sl]; OM = OM[sl]
    if S is not None: S = S[sl]
    nt = len(t)

    # ---- diagnostic summary ----
    ax_sp = tuple(range(1, U.ndim))
    umax = np.nanmax(np.abs(U), axis=ax_sp)
    has_nan = bool(np.isnan(U).any() or np.isnan(OM).any())
    mask = t > 0 if (t > 0).any() else np.ones_like(t, bool)
    om_rms = np.sqrt(np.nanmean(OM[mask]**2, axis=tuple(range(1, OM.ndim))))
    print("[%s] %d frames  t=[%.3f..%.3f]s  grid %dx x %dz" % (a.tag, nt, t.min(), t.max(), OM.shape[2], OM.shape[1]))
    print("      max|u|(t): %.3f -> %.3f m/s   NaN in fields: %s" % (umax[0], umax[-1], has_nan))
    if om_rms.size >= 2:
        trend = "DECAYING (laminar)" if om_rms[-1] < om_rms[0] else "GROWING (transition?)"
        print("      vorticity RMS: %.3g -> %.3g s^-1   => %s" % (om_rms[0], om_rms[-1], trend))

    om_scale = max(float(np.nanpercentile(np.abs(OM[mask]), 99.0)), 1e-6)
    u_lo, u_hi = np.nanpercentile(U, [1, 99])

    def render_gif(F, cmap, vmin, vmax, label, title, out):
        frames = []
        fig, ax = plt.subplots(figsize=(9.2, 4.4))
        pc = ax.pcolormesh(x, z, F[0], cmap=cmap, vmin=vmin, vmax=vmax, shading="auto")
        cb = fig.colorbar(pc, ax=ax, pad=0.02); cb.set_label(label)
        for k in range(F.shape[0]):
            pc.set_array(F[k].ravel())
            ax.set_title("%s   t = %.3f s" % (title, t[k]), fontsize=11)
            ax.set_xlabel("x  (cm, streamwise)"); ax.set_ylabel("z  (cm; ice 0, bed -15)")
            fig.tight_layout(); fig.canvas.draw()
            w_, h_ = fig.canvas.get_width_height()
            buf = np.frombuffer(fig.canvas.buffer_rgba(), np.uint8).reshape(h_, w_, 4)[..., :3].copy()
            frames.append(buf)
        plt.close(fig)
        save_gif(frames, out, a.fps)

    render_gif(OM, "RdBu_r", -om_scale, om_scale, "omega_y  (1/s)", "%s  y-vorticity" % a.tag,
               os.path.join(outdir, "%s_vort_movie.gif" % a.tag))
    render_gif(U * 100, "viridis", u_lo * 100, u_hi * 100, "u  (cm/s)", "%s  streamwise u" % a.tag,
               os.path.join(outdir, "%s_uw_movie.gif" % a.tag))

    # ---- montage ----
    cols = min(5, nt)
    idx = np.unique(np.linspace(0, nt - 1, cols).astype(int))
    rows = 3 if S is not None else 2
    fig, axs = plt.subplots(rows, len(idx), figsize=(3.4 * len(idx), 2.7 * rows), squeeze=False)
    s_lo, s_hi = (np.nanpercentile(S[mask], [2, 98]) if S is not None else (0, 1))
    for c, k in enumerate(idx):
        p0 = axs[0, c].pcolormesh(x, z, U[k] * 100, cmap="viridis", vmin=u_lo*100, vmax=u_hi*100, shading="auto")
        p1 = axs[1, c].pcolormesh(x, z, OM[k], cmap="RdBu_r", vmin=-om_scale, vmax=om_scale, shading="auto")
        axs[0, c].set_title("t = %.2f s" % t[k], fontsize=10)
        if S is not None:
            p2 = axs[2, c].pcolormesh(x, z, S[k], cmap="magma", vmin=s_lo, vmax=s_hi, shading="auto")
        for r in range(rows):
            axs[r, c].set_xticks([]); axs[r, c].set_yticks([])
        if c == 0:
            axs[0, c].set_ylabel("u (cm/s)"); axs[1, c].set_ylabel("omega_y (1/s)")
            if S is not None: axs[2, c].set_ylabel("S (psu)")
    fig.colorbar(p0, ax=axs[0, :].tolist(), pad=0.01, fraction=0.02)
    fig.colorbar(p1, ax=axs[1, :].tolist(), pad=0.01, fraction=0.02)
    if S is not None: fig.colorbar(p2, ax=axs[2, :].tolist(), pad=0.01, fraction=0.02)
    fig.suptitle("wedge DNS slices - %s  (ice at top z=0, bed at z=-15 cm)" % a.tag, fontsize=12)
    out = os.path.join(outdir, "%s_slices_montage.png" % a.tag)
    fig.savefig(out, dpi=140, bbox_inches="tight", facecolor="white")
    print("wrote", out)


if __name__ == "__main__":
    main()
