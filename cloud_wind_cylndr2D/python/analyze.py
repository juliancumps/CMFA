#!/usr/bin/env python3
"""
analyze.py  -  read the sweep output (runs/) with yt and make figures and tables.

Run from the setup folder, after sweep.py:
  python python/analyze.py --suite test
  python python/analyze.py --suite limiters fluxes steppers
  python python/analyze.py --suite all

Output in figures/:
  <suite>_rho_final.png       log10(rho) at the last snapshot, one panel per run (mirrored about the axis)
  <suite>_tracer_final.png    bubble tracer fraction at the last snapshot
  <suite>_history.png         bubble position, velocity and velocity relative to the wind (lab frame)
                              vs time, from out_history.csv
  <suite>_mixing.png          mixed bubble mass fraction (0.1 < tracer < 0.9) and core fraction vs time
  <suite>_axis_cut.png        rho along the axis (r = 0) at the last snapshot
  <suite>_L1_vs_ref.png       L1 difference of rho and tracer against the reference run of the suite
  <suite>_L1_vs_truth.png     L1 difference against the finest fixed-grid run (best estimate of the
                              true solution), so this is an error estimate (not for 'resolution')
  <suite>_metrics.csv         all numbers of the plots
  resolution_convergence.png  (left) L1 difference against the finest run, (right) L1 difference
                              between successive resolutions, with the observed order p   (item 5)
  resolution_selfconvergence.csv  numbers of the right panel
  resolution_cost.png         wall time and number of steps vs resolution, with fitted slope (item 5)
  amr_vs_fixed.png            finest fixed grid vs AMR run with the same finest resolution,
                              AMR level map, wall time and number of cells                (item 8)
  amr_vs_fixed.csv            numbers of amr_vs_fixed.png
  amr_cells.png               number of cells of the AMR run vs time, against the fixed grid (item 8)
  amr_vs_fixed_mixing.png     mixed / unmixed bubble material vs time, finest fixed grid against the
                              AMR run with the same finest resolution (+ amr_vs_fixed_mixing.csv) (item 8)
  scaling.png                 speed-up and efficiency vs number of CPUs                   (item 9)

Changes in this version (Nov 2026):
  - L1 against the finest fixed-grid run ('truth') for every suite (accuracy, not only difference).
  - Self-convergence (successive resolutions) and observed order of accuracy.
  - Measured slope of the cost curve.
  - Unclipped tracer total and tracer minimum (the clipped total grows when a limiter undershoots).
  - AMR run chosen with the same finest resolution as the finest fixed run; level colorbar label;
    number of AMR cells; amr_vs_fixed.csv; amr_cells.png.
  - Relative bubble-wind velocity panel (compare Fig. 10, bottom row, of Ghosh et al. 2024).
  - Panel titles split over 2 lines (long names did not fit).
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import yt

yt.set_log_level(40)

SETUP = Path(__file__).resolve().parent.parent
RUNS = SETUP / "runs"
FIG = SETUP / "figures"
CORE_FIELDS = {"rho", "m1", "m2", "m3", "e"}

# Reference run of each suite (the other runs are compared with it)
REFERENCE = {
    "limiters": "tvdlf_minmod",
    "fluxes": "fourstep_hllc",
    "steppers": "threestep_ssprk3",
}

plt.rcParams.update({
    "font.size": 12, "axes.titlesize": 12, "axes.labelsize": 12,
    "legend.fontsize": 10, "xtick.labelsize": 11, "ytick.labelsize": 11,
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
    "axes.grid": True, "grid.alpha": 0.3,
})
LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1, 1, 1))]


# --------------------------------------------------------------------------- data
class Snap:
    """One .dat snapshot, put on a uniform grid at the finest level."""

    def __init__(self, path):
        ds = yt.load(str(path))
        self.t = float(ds.current_time)
        self.cyl = "cyl" in str(ds.geometry).lower()
        lev = int(ds.index.max_level)
        dims = np.array(ds.domain_dimensions, dtype=int)
        dims[:ds.dimensionality] *= int(ds.refine_by) ** lev
        cg = ds.covering_grid(lev, left_edge=ds.domain_left_edge, dims=dims)
        names = [f for (ft, f) in ds.field_list if ft == "amrvac"]
        get = lambda f: np.asarray(cg["amrvac", f].d)[:, :, 0]
        self.rho = get("rho")
        self.m2 = get("m2")
        trc = [f for f in names if f not in CORE_FIELDS]
        self.trc = get(trc[0]) if trc else None
        le = np.asarray(ds.domain_left_edge.d)[:2]
        ri = np.asarray(ds.domain_right_edge.d)[:2]
        self.edges = (le, ri)
        n1, n2 = self.rho.shape
        self.d1, self.d2 = (ri[0] - le[0]) / n1, (ri[1] - le[1]) / n2
        # AMR level map (AMRVAC counts levels from 1): paint each block on the finest grid.
        # The .dat file holds only the leaf blocks, so the sum of their cells is the true
        # number of cells that the code updates.
        self.level = np.ones((n1, n2))
        self.n_cells = n1 * n2
        try:
            self.n_cells = int(sum(int(np.prod(np.asarray(g.ActiveDimensions)[:2]))
                                   for g in ds.index.grids))
        except Exception:
            pass
        try:
            for g in ds.index.grids:
                i0 = np.rint((np.asarray(g.LeftEdge.d)[:2] - le) / [self.d1, self.d2]).astype(int)
                i1 = np.rint((np.asarray(g.RightEdge.d)[:2] - le) / [self.d1, self.d2]).astype(int)
                blk = self.level[i0[0]:i1[0], i0[1]:i1[1]]
                np.maximum(blk, g.Level + 1, out=blk)
        except Exception:
            self.level = None
        self.x1 = le[0] + (np.arange(n1) + 0.5) * self.d1          # r
        self.x2 = le[1] + (np.arange(n2) + 0.5) * self.d2          # z
        X1, self.X2 = np.meshgrid(self.x1, self.x2, indexing="ij")
        # true cell volume: 2 pi r dr dz in cylindrical_2D, dx dy in Cartesian
        self.dV = (2 * np.pi * X1 if self.cyl else 1.0) * self.d1 * self.d2
        self.f = None      # bubble fraction (clipped to [0, 1]), set by Run
        self.f_min = np.nan  # unclipped minimum / maximum of the bubble fraction, set by Run
        self.f_max = np.nan

    @property
    def cells_per_R(self):
        return 1.0 / self.d1   # R = 1 in code units


class Run:
    def __init__(self, path, tracer_mode="auto"):
        self.path = path
        self.name = path.name
        self.files = sorted(path.glob("out_[0-9][0-9][0-9][0-9].dat"))
        self.mode = tracer_mode
        self._last = None

    def load(self, i):
        s = Snap(self.files[i])
        if s.trc is None:
            s.f = np.zeros_like(s.rho)
            return s
        if self.mode == "auto":
            self.mode = detect_tracer_mode(Snap(self.files[0]))
        f = s.trc / s.rho if self.mode == "conserved" else s.trc
        s.f_min, s.f_max = float(np.nanmin(f)), float(np.nanmax(f))
        s.f = np.clip(f, 0.0, 1.0)
        return s

    def mach_wind(self, default=0.8):
        """mach_wind from the amrvac.par of this run (wind speed in units of c_s)."""
        p = self.path / "amrvac.par"
        if p.exists():
            m = re.search(r"^\s*mach_wind\s*=\s*([0-9.+\-eEdD]+)", p.read_text(errors="ignore"), re.M)
            if m:
                return float(m.group(1).replace("d", "e").replace("D", "e"))
        return default

    @property
    def last(self):
        if self._last is None:
            self._last = self.load(len(self.files) - 1)
        return self._last

    def history(self):
        p = self.path / "out_history.csv"
        if not p.exists():
            return None
        df = pd.read_csv(p, skipinitialspace=True)
        df.columns = [c.strip() for c in df.columns]
        return df


def detect_tracer_mode(s0):
    """At t = 0 the bubble core has tracer = 1. If the .dat stores rho*tracer, the
    tracer value there is equal to rho; if it stores the tracer, it is equal to 1."""
    i = np.unravel_index(np.argmax(s0.trc), s0.trc.shape)
    return "conserved" if abs(s0.trc[i] - s0.rho[i]) < abs(s0.trc[i] - 1.0) else "primitive"


def runs_of(suite, mode):
    d = RUNS / suite
    if not d.exists():
        return []
    sm = summary()
    failed = set()
    if not sm.empty:
        s = sm[sm["suite"] == suite]
        failed = set(s.loc[~s["status"].astype(str).str.startswith("ok"), "name"])
    out = [Run(p, mode) for p in sorted(d.iterdir()) if p.is_dir()]
    skip = [r.name for r in out if r.name in failed or not r.files]
    if skip:
        print(f"  {suite}: skipped (run failed or has no .dat files): {', '.join(skip)}")
    return [r for r in out if r.files and r.name not in failed]


_TRUTH = {}


def truth_run(mode):
    """Finest fixed-grid run of the 'resolution' suite: best estimate of the true solution."""
    if "run" not in _TRUTH:
        fixed = runs_of("resolution", mode)
        _TRUTH["run"] = max(fixed, key=lambda r: r.last.cells_per_R) if fixed else None
    return _TRUTH["run"]


def natural_key(name):
    """'nx32' < 'nx64' < 'nx128' (numbers compared as numbers, not as text)."""
    return [int(p) if p.isdigit() else p for p in re.split(r"(\d+)", name)]


def order_runs(runs, ref, ref_first=True):
    return sorted(runs, key=lambda r: ((r.name != ref) if ref_first else 0, natural_key(r.name)))


def plain_log_ticks(axis, values):
    """Ticks only at 'values' on a log axis, written as plain numbers (8, 16, 32), no minor labels."""
    vals = sorted({float(v) for v in values if np.isfinite(v) and v > 0})
    axis.set_major_locator(FixedLocator(vals))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


# --------------------------------------------------------------------------- metrics
def bubble_metrics(s):
    # Weight = conserved tracer x cell volume, the same weight as cloud_moments in mod_usr.
    # The tracer in the .dat file is the conserved (advected) quantity, so its integral stays
    # constant except for outflow. rho * tracer is NOT conserved for this tracer.
    # tracer_total is the CLIPPED total (negative values set to 0), the same as the weight in
    # mod_usr. tracer_total_raw is the unclipped total: it is conserved exactly by the
    # finite-volume update (except for outflow). If a limiter undershoots below 0 (e.g. cada3),
    # tracer_total grows but tracer_total_raw does not.
    trc = s.trc if s.trc is not None else np.zeros_like(s.rho)
    mb = np.clip(trc, 0.0, None) * s.dV
    M = mb.sum()
    extra = dict(tracer_total_raw=(trc * s.dV).sum(), tracer_min=s.f_min, tracer_max=s.f_max,
                 n_cells=s.n_cells)
    if M <= 0:
        return dict(t=s.t, tracer_total=0, f_mix=np.nan, f_core=np.nan, z_c=np.nan, vz_c=np.nan,
                    **extra)
    return dict(
        t=s.t, tracer_total=M,
        f_mix=mb[(s.f > 0.1) & (s.f < 0.9)].sum() / M,     # partly mixed bubble gas
        f_core=mb[s.f >= 0.9].sum() / M,                   # unmixed bubble gas
        z_c=(mb * s.X2).sum() / M,                          # grid frame
        vz_c=(mb * s.m2 / s.rho).sum() / M,                 # grid frame
        **extra,
    )


def on_grid(snap, field, n1):
    """Volume-averaged copy of snap.<field> on a grid with n1 cells in r (factor-2^k coarsening)."""
    arr = getattr(snap, field)
    fac = arr.shape[0] // n1
    if fac < 1 or arr.shape[0] != fac * n1 or arr.shape[1] % fac:
        return None, None
    if fac == 1:
        return arr, snap.dV
    sh = (n1, fac, arr.shape[1] // fac, fac)
    W = snap.dV.reshape(sh).sum(axis=(1, 3))
    return (arr * snap.dV).reshape(sh).sum(axis=(1, 3)) / W, W


def l1_diff(s, ref, field):
    """Volume-weighted relative L1 difference sum|s - ref| dV / sum|ref| dV, on the coarser grid."""
    n1 = min(getattr(s, field).shape[0], getattr(ref, field).shape[0])
    a, W = on_grid(s, field, n1)
    b, _ = on_grid(ref, field, n1)
    if a is None or b is None or a.shape != b.shape:
        return np.nan
    return (np.abs(a - b) * W).sum() / (np.abs(b) * W).sum()


def check_times(runs):
    t = [r.last.t for r in runs]
    if max(t) - min(t) > 1e-3 * max(1.0, max(t)):
        print("  WARNING: the last snapshots are at different times: "
              + ", ".join(f"{r.name}={r.last.t:.3f}" for r in runs))


# --------------------------------------------------------------------------- plots
def mirror(a):
    """(r, z) array -> full (-r..r, z) image, as Fig. 10 of Ghosh et al. (2024)."""
    return np.concatenate([a[::-1, :], a], axis=0).T


def plot_maps(runs, field, label, cmap, fname, vmin=None, vmax=None, log=False):
    n = len(runs)
    fig, axes = plt.subplots(1, n, figsize=(2.6 * n + 1.0, 4.2), sharey=True, squeeze=False)
    data = [np.log10(getattr(r.last, field)) if log else getattr(r.last, field) for r in runs]
    vmin = np.nanmin([d.min() for d in data]) if vmin is None else vmin
    vmax = np.nanmax([d.max() for d in data]) if vmax is None else vmax
    for ax, r, d in zip(axes[0], runs, data):
        (le, ri) = r.last.edges
        im = ax.imshow(mirror(d), origin="lower", cmap=cmap, vmin=vmin, vmax=vmax,
                       extent=[-ri[0], ri[0], le[1], ri[1]], interpolation="nearest")
        ax.set_title(r.name.replace("_", "\n", 1), fontsize=10)   # 2 lines: long names fit
        ax.set_xlabel("r / R")
        ax.grid(False)
    axes[0][0].set_ylabel("z / R  (grid frame)")
    fig.colorbar(im, ax=axes[0].tolist(), label=label, shrink=0.9)
    fig.suptitle(f"t = {runs[0].last.t:.2f}  (R / c_s)", y=1.02)
    fig.savefig(FIG / fname)
    plt.close(fig)


def plot_history(runs, suite):
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(16, 4))
    any_ = False
    for k, r in enumerate(runs):
        h = r.history()
        if h is None or "y_lab" not in h:
            continue
        any_ = True
        ls = LINESTYLES[k % len(LINESTYLES)]
        a1.plot(h["time"], h["y_lab"], ls=ls, label=r.name)
        a2.plot(h["time"], h["vy_lab"], ls=ls, label=r.name)
        # bubble velocity relative to the wind (< 0: the bubble is slower than the wind)
        a3.plot(h["time"], h["vy_lab"] - r.mach_wind(), ls=ls, label=r.name)
    if not any_:
        plt.close(fig)
        return
    a1.set(xlabel="t  (R / c_s)", ylabel="bubble z  (lab frame, R)", title="Bubble position")
    a2.set(xlabel="t  (R / c_s)", ylabel="bubble v_z  (lab frame, c_s)", title="Bubble velocity")
    a2.axhline(runs[0].mach_wind(), color="k", ls=":", lw=1, label="wind speed")
    a3.axhline(0.0, color="k", ls=":", lw=1)
    a3.set(xlabel="t  (R / c_s)", ylabel="v_bubble - v_wind  (c_s)",
           title="Velocity relative to the wind")
    a2.legend()
    fig.savefig(FIG / f"{suite}_history.png")
    plt.close(fig)


def plot_mixing(curves, suite):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
    for k, (name, df) in enumerate(curves.items()):
        ls = LINESTYLES[k % len(LINESTYLES)]
        a1.plot(df["t"], df["f_mix"], ls=ls, marker=".", label=name)
        a2.plot(df["t"], df["f_core"], ls=ls, marker=".", label=name)
    a1.set(xlabel="t  (R / c_s)", ylabel="fraction of bubble material",
           title="Mixed bubble material  (0.1 < tracer < 0.9)")
    a2.set(xlabel="t  (R / c_s)", ylabel="fraction of bubble material",
           title="Unmixed bubble material  (tracer > 0.9)")
    a2.legend()
    fig.savefig(FIG / f"{suite}_mixing.png")
    plt.close(fig)


def plot_axis_cut(runs, suite):
    fig, ax = plt.subplots(figsize=(8, 4))
    for k, r in enumerate(runs):
        ax.plot(r.last.x2, r.last.rho[0, :], ls=LINESTYLES[k % len(LINESTYLES)], label=r.name)
    ax.set(xlabel="z / R  (grid frame)", ylabel="rho / rho_wind", yscale="log",
           title=f"Density on the axis (r = 0), t = {runs[0].last.t:.2f}")
    ax.legend()
    fig.savefig(FIG / f"{suite}_axis_cut.png")
    plt.close(fig)


def plot_l1(table, suite, ref, kind="ref", title=None):
    """Bar plot of L1_rho_vs_<kind> and L1_tracer_vs_<kind>. kind = 'ref' or 'truth'."""
    t = table[table["run"] != ref] if kind == "ref" else table
    if t.empty or f"L1_rho_vs_{kind}" not in t:
        return
    fig, axes = plt.subplots(1, 2, figsize=(2.2 * len(t) + 4, 4.2), layout="constrained")
    x = np.arange(len(t))
    for ax, col, lab, c in [(axes[0], f"L1_rho_vs_{kind}", "density", "tab:blue"),
                            (axes[1], f"L1_tracer_vs_{kind}", "tracer", "tab:orange")]:
        vals = pd.to_numeric(t[col], errors="coerce")
        pos = vals[vals > 0]
        ax.bar(x, vals, 0.6, color=c)
        ax.set_xticks(x, t["run"], rotation=30, ha="right")
        if len(pos) > 1 and pos.max() / pos.min() > 50:
            ax.set_yscale("log")        # values span several decades: log scale shows all bars
            lab += "  (log scale)"
        else:
            ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
        ax.set(ylabel="relative L1 difference", title=lab)
    fig.suptitle(title or f"Difference against {ref}  (t = {t['t'].iloc[0]:.2f})")
    fig.savefig(FIG / f"{suite}_L1_vs_{kind}.png")
    plt.close(fig)


# --------------------------------------------------------------------------- suites
def summary():
    p = RUNS / "summary.csv"
    return pd.read_csv(p) if p.exists() else pd.DataFrame()


def analyze_compare(suite, a):
    runs = runs_of(suite, a.tracer_mode)
    if not runs:
        print(f"  {suite}: nothing to analyze")
        return
    runs = order_runs(runs, None, ref_first=False)
    if suite == "resolution":
        ref, ref_first = runs[-1].name, False      # finest grid is the reference
    else:
        ref, ref_first = REFERENCE.get(suite, runs[0].name), True
        if ref not in [r.name for r in runs]:
            ref = runs[0].name
    runs = order_runs(runs, ref, ref_first)
    check_times(runs)
    R = {r.name: r for r in runs}

    plot_maps(runs, "rho", "log10(rho / rho_wind)", "viridis", f"{suite}_rho_final.png", log=True)
    plot_maps(runs, "f", "bubble tracer fraction", "magma", f"{suite}_tracer_final.png", 0.0, 1.0)
    plot_history(runs, suite)
    plot_axis_cut(runs, suite)

    # 'truth' = finest fixed-grid run. Not used for the resolution suite (there it is the reference).
    truth = truth_run(a.tracer_mode) if suite != "resolution" else None
    if truth is not None:
        check_times(runs + [truth])

    curves, rows = {}, []
    sm = summary()
    for r in runs:
        idx = range(0, len(r.files), a.every)
        idx = sorted(set(idx) | {len(r.files) - 1})
        curves[r.name] = pd.DataFrame([bubble_metrics(r.load(i)) for i in idx])
        row = dict(run=r.name, **bubble_metrics(r.last))
        row["L1_rho_vs_ref"] = l1_diff(r.last, R[ref].last, "rho")
        row["L1_tracer_vs_ref"] = l1_diff(r.last, R[ref].last, "f")
        if truth is not None:
            row["L1_rho_vs_truth"] = l1_diff(r.last, truth.last, "rho")
            row["L1_tracer_vs_truth"] = l1_diff(r.last, truth.last, "f")
        row["cells_per_R"] = r.last.cells_per_R
        h = r.history()
        if h is not None and "inlet_switches" in h:
            row["inlet_switches"] = int(h["inlet_switches"].iloc[-1])
        if not sm.empty:
            m = sm[(sm["suite"] == suite) & (sm["name"] == r.name)]
            if not m.empty:
                for c in ["np", "wall_s", "loop_s", "steps"]:
                    row[c] = m.iloc[0][c]
        rows.append(row)
    plot_mixing(curves, suite)
    table = pd.DataFrame(rows)
    plot_l1(table, suite, ref)
    if truth is not None:
        plot_l1(table, suite, ref, kind="truth",
                title=f"Error estimate: difference against the finest fixed grid "
                      f"({truth.name}, {truth.last.cells_per_R:.0f} cells/R)  (t = {table['t'].iloc[0]:.2f})")
    table.to_csv(FIG / f"{suite}_metrics.csv", index=False)
    print(f"  {suite}: {len(runs)} runs, reference = {ref}"
          + (f", truth = {truth.name}" if truth is not None else ""))
    return table, curves


def observed_order(err, cells):
    """p = log(e_k / e_k+1) / log(n_k+1 / n_k) for successive points."""
    err, cells = np.asarray(err, float), np.asarray(cells, float)
    return np.log(err[:-1] / err[1:]) / np.log(cells[1:] / cells[:-1])


def analyze_resolution(a):
    out = analyze_compare("resolution", a)
    if out is None or len(out[0]) < 2:
        return
    table = out[0]
    runs = {r.name: r for r in runs_of("resolution", a.tracer_mode)}
    order = sorted(runs.values(), key=lambda r: r.last.cells_per_R)
    finest = order[-1]

    # (1) against the finest run (as before)
    t = table[table["run"] != finest.name].copy()
    t["L1_rho_vs_finest"] = [l1_diff(runs[n].last, finest.last, "rho") for n in t["run"]]
    t["L1_tracer_vs_finest"] = [l1_diff(runs[n].last, finest.last, "f") for n in t["run"]]
    t = t.sort_values("cells_per_R")
    t.to_csv(FIG / "resolution_convergence.csv", index=False)

    # (2) self-convergence: difference between successive resolutions (n against 2n).
    #     No run is used as 'exact' solution. For a scheme of order p, e(n, 2n) ~ n^-p.
    sc = []
    for c, f in zip(order[:-1], order[1:]):
        sc.append(dict(coarse=c.name, fine=f.name, cells_per_R=c.last.cells_per_R,
                       L1_rho_successive=l1_diff(c.last, f.last, "rho"),
                       L1_tracer_successive=l1_diff(c.last, f.last, "f")))
    sc = pd.DataFrame(sc)
    for fld in ["rho", "tracer"]:
        p = observed_order(sc[f"L1_{fld}_successive"], sc["cells_per_R"])
        sc[f"order_{fld}"] = list(p) + [np.nan]      # order between row k and row k+1
    sc.to_csv(FIG / "resolution_selfconvergence.csv", index=False)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.6), layout="constrained")
    for ax, x, yr, yt, ttl in [
            (a1, t["cells_per_R"], t["L1_rho_vs_finest"], t["L1_tracer_vs_finest"],
             f"Against the finest run ({finest.last.cells_per_R:.0f} cells/R)"),
            (a2, sc["cells_per_R"], sc["L1_rho_successive"], sc["L1_tracer_successive"],
             "Successive resolutions (n against 2n)")]:
        ax.loglog(x, yr, "o-", label="density")
        ax.loglog(x, yt, "s--", label="tracer")
        x0, y0 = x.iloc[0], yr.iloc[0]
        xs = np.array([x.min(), x.max()])
        ax.loglog(xs, y0 * (xs / x0) ** -1, "k:", lw=1, label="slope -1")
        ax.loglog(xs, y0 * (xs / x0) ** -2, "k-.", lw=1, label="slope -2")
        # observed order between successive points, written at the segment midpoints
        for y, off, col in [(yr, -14, "tab:blue"), (yt, 7, "tab:orange")]:
            p = observed_order(y, x)
            for k, pk in enumerate(p):
                xm = np.sqrt(x.iloc[k] * x.iloc[k + 1])
                ym = np.sqrt(y.iloc[k] * y.iloc[k + 1])
                ax.annotate(f"p={pk:.2f}", (xm, ym), xytext=(0, off), textcoords="offset points",
                            fontsize=9, ha="center", color=col)
        ax.set(xlabel="cells per R", ylabel="relative L1 difference", title=ttl)
        plain_log_ticks(ax.xaxis, x)
        ax.legend(fontsize=9)
    fig.suptitle(f"Convergence at t = {finest.last.t:.2f}")
    fig.savefig(FIG / "resolution_convergence.png")
    plt.close(fig)

    if "wall_s" in table:
        tt = table.sort_values("cells_per_R")
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
        ncell = tt["cells_per_R"] ** 2 * 40     # domain is 4 R x 10 R
        wall = pd.to_numeric(tt["wall_s"], errors="coerce")
        slope_all = np.polyfit(np.log(ncell), np.log(wall), 1)[0]
        slope_hi = np.polyfit(np.log(ncell.iloc[-3:]), np.log(wall.iloc[-3:]), 1)[0] \
            if len(tt) >= 3 else slope_all
        a1.loglog(ncell, wall, "o-",
                  label=f"wall time (fit: N^{slope_all:.2f}; 3 finest: N^{slope_hi:.2f})")
        a1.loglog(ncell, wall.iloc[0] * (ncell / ncell.iloc[0]) ** 1.5, "k:", lw=1,
                  label="~ N^1.5  (cells x steps)")
        a1.set(xlabel="number of cells N", ylabel="wall time  (s)", title="Cost")
        a1.legend()
        a2.loglog(tt["cells_per_R"], tt["steps"], "o-", label="steps")
        a2.loglog(tt["cells_per_R"], tt["steps"].iloc[0] * tt["cells_per_R"] / tt["cells_per_R"].iloc[0],
                  "k:", lw=1, label="~ 1/dx  (CFL)")
        a2.set(xlabel="cells per R", ylabel="number of time steps", title="Time steps")
        plain_log_ticks(a1.xaxis, ncell)
        plain_log_ticks(a1.yaxis, tt["wall_s"])
        plain_log_ticks(a2.xaxis, tt["cells_per_R"])
        plain_log_ticks(a2.yaxis, tt["steps"])
        a1.tick_params(axis="x", labelrotation=30)
        a2.legend()
        fig.savefig(FIG / "resolution_cost.png")
        plt.close(fig)


def analyze_amr(a):
    amr = runs_of("amr", a.tracer_mode)
    fixed = runs_of("resolution", a.tracer_mode)
    if not amr:
        print("  amr: nothing to analyze")
        return
    out = analyze_compare("amr", a)
    curves = out[1] if out is not None else {}
    if not fixed:
        print("  amr: no resolution runs, so no fixed-grid comparison")
        return
    fixed = sorted(fixed, key=lambda r: r.last.cells_per_R)
    fx = fixed[-1]
    # AMR run with the SAME finest resolution as the finest fixed run (item 8).
    # runs/amr/ can hold older AMR runs (e.g. amr_base32_L4 next to amr_base32_L5).
    match = [r for r in amr if abs(r.last.cells_per_R - fx.last.cells_per_R) < 1e-6]
    if match:
        am = match[0]
    else:
        am = max(amr, key=lambda r: r.last.cells_per_R)
        print(f"  amr: WARNING: no AMR run with {fx.last.cells_per_R:.0f} cells/R; "
              f"{am.name} ({am.last.cells_per_R:.0f} cells/R) is used")
    check_times([fx, am])

    sm = summary()
    info = {}
    for suite, r in [("resolution", fx), ("amr", am)]:
        m = sm[(sm["suite"] == suite) & (sm["name"] == r.name)] if not sm.empty else sm
        info[r.name] = dict(wall=float(m.iloc[0]["wall_s"]) if not m.empty else np.nan,
                            steps=int(m.iloc[0]["steps"]) if not m.empty and pd.notna(m.iloc[0]["steps"]) else np.nan)

    fig, axes = plt.subplots(1, 4, figsize=(16, 4.8), layout="constrained",
                             gridspec_kw=dict(width_ratios=[1, 1, 1, 0.9]))
    (le, ri) = fx.last.edges
    ext = [-ri[0], ri[0], le[1], ri[1]]
    vmin = min(np.log10(fx.last.rho).min(), np.log10(am.last.rho).min())
    vmax = max(np.log10(fx.last.rho).max(), np.log10(am.last.rho).max())
    for ax, r, ttl in [(axes[0], fx, f"fixed {fx.name}"), (axes[1], am, f"AMR {am.name}")]:
        im = ax.imshow(mirror(np.log10(r.last.rho)), origin="lower", extent=ext, cmap="viridis",
                       vmin=vmin, vmax=vmax, interpolation="nearest")
        ax.set_title(ttl, fontsize=10)
    fig.colorbar(im, ax=axes[:2].tolist(), label="log10(rho / rho_wind)", shrink=0.85)
    if am.last.level is not None:
        lv = am.last.level
        nlev = int(lv.max())
        im2 = axes[2].imshow(mirror(lv), origin="lower", extent=ext, interpolation="nearest",
                             cmap=matplotlib.colormaps["cividis"].resampled(nlev),
                             vmin=0.5, vmax=nlev + 0.5)
        axes[2].set_title("AMR level (final time)", fontsize=10)
        fig.colorbar(im2, ax=axes[2], ticks=range(1, nlev + 1), shrink=0.85, label="refinement level")
    walls = [info[fx.name]["wall"], info[am.name]["wall"]]
    bars = axes[3].bar(["fixed", "AMR"], walls, color=["tab:blue", "tab:orange"])
    for b, r in zip(bars, [fx, am]):
        st = info[r.name]["steps"]
        axes[3].text(b.get_x() + b.get_width() / 2, b.get_height(),
                     f"{b.get_height():.0f} s\n{st} steps", ha="center", va="bottom", fontsize=9)
    axes[3].set(title="Wall time", ylabel="wall time (s)")
    axes[3].set_ylim(0, np.nanmax(walls) * 1.25)
    for ax in axes[1:3]:
        ax.set_yticklabels([])
    for ax in axes[:3]:
        ax.set_xlabel("r / R")
        ax.grid(False)
    axes[0].set_ylabel("z / R  (grid frame)")
    l1 = l1_diff(am.last, fx.last, "rho")
    l1t = l1_diff(am.last, fx.last, "f")
    cell_frac = am.last.n_cells / fx.last.n_cells
    fig.suptitle(f"t = {fx.last.t:.2f}   |   relative L1, AMR vs fixed: rho {l1:.2e}, tracer {l1t:.2e}"
                 f"   |   AMR cells at final time = {100 * cell_frac:.0f} % of fixed grid")
    fig.savefig(FIG / "amr_vs_fixed.png")
    plt.close(fig)

    # context: difference between the two finest fixed grids (is AMR closer than one level less?)
    l1_prev = l1_diff(fixed[-2].last, fx.last, "rho") if len(fixed) > 1 else np.nan
    mf, ma = bubble_metrics(fx.last), bubble_metrics(am.last)
    pd.DataFrame([dict(
        fixed=fx.name, amr=am.name, cells_per_R=fx.last.cells_per_R, t=fx.last.t,
        L1_rho_amr_vs_fixed=l1, L1_tracer_amr_vs_fixed=l1t,
        L1_rho_next_coarser_fixed_vs_fixed=l1_prev, next_coarser_fixed=fixed[-2].name if len(fixed) > 1 else "",
        f_mix_fixed=mf["f_mix"], f_mix_amr=ma["f_mix"],
        wall_fixed_s=info[fx.name]["wall"], wall_amr_s=info[am.name]["wall"],
        speedup=info[fx.name]["wall"] / info[am.name]["wall"],
        steps_fixed=info[fx.name]["steps"], steps_amr=info[am.name]["steps"],
        cells_fixed=fx.last.n_cells, cells_amr_final=am.last.n_cells,
        cells_amr_mean=float(curves[am.name]["n_cells"].mean()) if am.name in curves else np.nan,
    )]).to_csv(FIG / "amr_vs_fixed.csv", index=False)

    # number of AMR cells vs time (the grid adapts to the bubble)
    if am.name in curves:
        c = curves[am.name]
        fig, ax = plt.subplots(figsize=(7, 4), layout="constrained")
        ax.plot(c["t"], c["n_cells"], "o-", color="tab:orange", label=f"AMR {am.name}")
        ax.axhline(fx.last.n_cells, color="tab:blue", ls="--", label=f"fixed {fx.name}")
        ax.set(xlabel="t  (R / c_s)", ylabel="number of cells", yscale="log",
               title="Number of grid cells (leaf blocks)")
        ax.legend()
        fig.savefig(FIG / "amr_cells.png")
        plt.close(fig)
    # mixed / unmixed bubble material vs time: finest fixed grid against the AMR run with the
    # same finest resolution (item 8). The fixed-grid curves are computed here from its snapshots.
    if am.name in curves:
        idx = sorted(set(range(0, len(fx.files), a.every)) | {len(fx.files) - 1})
        cf = pd.DataFrame([bubble_metrics(fx.load(i)) for i in idx])
        ca = curves[am.name]
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
        for c, lab, ls, col in [(cf, f"fixed {fx.name}", "-", "tab:blue"),
                                (ca, f"AMR {am.name}", "--", "tab:orange")]:
            a1.plot(c["t"], 100 * c["f_mix"], ls=ls, marker=".", color=col, label=lab)
            a2.plot(c["t"], 100 * c["f_core"], ls=ls, marker=".", color=col, label=lab)
        a1.set(xlabel="t  (R / c_s)", ylabel="% of bubble material",
               title="Mixed bubble material  (0.1 < tracer < 0.9)")
        a2.set(xlabel="t  (R / c_s)", ylabel="% of bubble material",
               title="Unmixed bubble material  (tracer > 0.9)")
        a2.legend()
        fig.suptitle(f"Fixed grid against AMR, both {fx.last.cells_per_R:.0f} cells/R")
        fig.savefig(FIG / "amr_vs_fixed_mixing.png")
        plt.close(fig)
        pd.concat([cf.assign(run=fx.name), ca.assign(run=am.name)]).to_csv(
            FIG / "amr_vs_fixed_mixing.csv", index=False)
    print(f"  amr: {am.name} vs {fx.name}: L1(rho) = {l1:.3e}, cells = {100 * cell_frac:.0f} %")


def analyze_scaling(a):
    sm = summary()
    if sm.empty:
        print("  scaling: no runs/summary.csv")
        return
    s = sm[(sm["suite"] == "scaling") & (sm["status"] == "ok")].copy()
    if s.empty:
        print("  scaling: no successful runs")
        return
    s["kind"] = s["name"].str.extract(r"^(.*)_np\d+$")[0]
    s["T"] = pd.to_numeric(s["loop_s"], errors="coerce").fillna(pd.to_numeric(s["wall_s"]))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    for k, (kind, g) in enumerate(s.groupby("kind")):
        g = g.sort_values("np")
        p0, T0 = g["np"].iloc[0], g["T"].iloc[0]
        sp = T0 / g["T"] * p0
        a1.plot(g["np"], sp, "o" + ["-", "--"][k % 2], label=kind)
        a2.plot(g["np"], sp / g["np"], "o" + ["-", "--"][k % 2], label=kind)
    n = np.array(sorted(s["np"].unique()))
    a1.plot(n, n, "k:", lw=1, label="ideal")
    a1.set(xlabel="CPUs", ylabel="speed-up", title="Strong scaling, 100 steps", xscale="log", yscale="log")
    plain_log_ticks(a1.xaxis, n)
    plain_log_ticks(a1.yaxis, n)
    a2.axhline(1, color="k", ls=":", lw=1)
    a2.set(xlabel="CPUs", ylabel="parallel efficiency", title="Efficiency", xscale="log", ylim=(0, 1.1))
    plain_log_ticks(a2.xaxis, n)
    a1.legend()
    fig.savefig(FIG / "scaling.png")
    plt.close(fig)
    s.to_csv(FIG / "scaling.csv", index=False)
    print(f"  scaling: {len(s)} runs")


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--suite", nargs="+", default=["all"],
                    choices=["test", "limiters", "fluxes", "steppers", "resolution", "amr", "scaling", "all"])
    ap.add_argument("--every", type=int, default=1, help="use every N-th snapshot for the time curves")
    ap.add_argument("--tracer-mode", default="auto", choices=["auto", "conserved", "primitive"],
                    help="is the tracer in the .dat file rho*tracer (conserved) or tracer (primitive)?")
    a = ap.parse_args()
    FIG.mkdir(exist_ok=True)
    suites = ["test", "limiters", "fluxes", "steppers", "resolution", "amr", "scaling"] \
        if "all" in a.suite else a.suite
    for suite in suites:
        print(f"Suite {suite}")
        if suite == "resolution":
            analyze_resolution(a)
        elif suite == "amr":
            analyze_amr(a)
        elif suite == "scaling":
            analyze_scaling(a)
        else:
            analyze_compare(suite, a)
    print(f"Figures and tables: {FIG.relative_to(SETUP)}/")


if __name__ == "__main__":
    main()
