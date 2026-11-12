#!/usr/bin/env python3
"""
analyze.py  -  read the sweep output (runs/) with yt and make figures and tables.

Run from the setup folder, after sweep.py:
  python3 pipeline/analyze.py --suite test
  python3 pipeline/analyze.py --suite limiters fluxes steppers
  python3 pipeline/analyze.py --suite all

Output in figures/:
  <suite>_rho_final.png       log10(rho) at the last snapshot, one panel per run (mirrored about the axis)
  <suite>_tracer_final.png    bubble tracer fraction at the last snapshot
  <suite>_history.png         bubble position and velocity (lab frame) vs time, from out_history.csv
  <suite>_mixing.png          mixed bubble mass fraction (0.1 < tracer < 0.9) and core fraction vs time
  <suite>_axis_cut.png        rho along the axis (r = 0) at the last snapshot
  <suite>_L1_vs_ref.png       L1 difference of rho and tracer against the reference run
  <suite>_metrics.csv         all numbers of the plots
  resolution_convergence.png  L1 difference against the finest run vs cells per R    (item 5)
  resolution_cost.png         wall time and number of steps vs resolution            (item 5)
  amr_vs_fixed.png            finest fixed grid vs AMR run, with the AMR level map    (item 8)
  scaling.png                 speed-up and efficiency vs number of CPUs              (item 9)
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
        # AMR level map (AMRVAC counts levels from 1): paint each block on the finest grid
        self.level = np.ones((n1, n2))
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
        self.f = None  # bubble fraction, set by Run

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
        s.f = np.clip(f, 0.0, 1.0)
        return s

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
    trc = s.trc if s.trc is not None else np.zeros_like(s.rho)
    mb = np.clip(trc, 0.0, None) * s.dV
    M = mb.sum()
    if M <= 0:
        return dict(t=s.t, tracer_total=0, f_mix=np.nan, f_core=np.nan, z_c=np.nan, vz_c=np.nan)
    return dict(
        t=s.t, tracer_total=M,
        f_mix=mb[(s.f > 0.1) & (s.f < 0.9)].sum() / M,     # partly mixed bubble gas
        f_core=mb[s.f >= 0.9].sum() / M,                   # unmixed bubble gas
        z_c=(mb * s.X2).sum() / M,                          # grid frame
        vz_c=(mb * s.m2 / s.rho).sum() / M,                 # grid frame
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
        ax.set_title(r.name, fontsize=10)
        ax.set_xlabel("r / R")
        ax.grid(False)
    axes[0][0].set_ylabel("z / R  (grid frame)")
    fig.colorbar(im, ax=axes[0].tolist(), label=label, shrink=0.9)
    fig.suptitle(f"t = {runs[0].last.t:.2f}  (R / c_s)", y=1.02)
    fig.savefig(FIG / fname)
    plt.close(fig)


def plot_history(runs, suite):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
    any_ = False
    for k, r in enumerate(runs):
        h = r.history()
        if h is None or "y_lab" not in h:
            continue
        any_ = True
        ls = LINESTYLES[k % len(LINESTYLES)]
        a1.plot(h["time"], h["y_lab"], ls=ls, label=r.name)
        a2.plot(h["time"], h["vy_lab"], ls=ls, label=r.name)
    if not any_:
        plt.close(fig)
        return
    a1.set(xlabel="t  (R / c_s)", ylabel="bubble z  (lab frame, R)", title="Bubble position")
    a2.set(xlabel="t  (R / c_s)", ylabel="bubble v_z  (lab frame, c_s)", title="Bubble velocity")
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


def plot_l1(table, suite, ref):
    t = table[table["run"] != ref]
    if t.empty:
        return
    fig, axes = plt.subplots(1, 2, figsize=(2.2 * len(t) + 4, 4.2), layout="constrained")
    x = np.arange(len(t))
    for ax, col, lab, c in [(axes[0], "L1_rho_vs_ref", "density", "tab:blue"),
                            (axes[1], "L1_tracer_vs_ref", "tracer", "tab:orange")]:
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
    fig.suptitle(f"Difference against {ref}  (t = {t['t'].iloc[0]:.2f})")
    fig.savefig(FIG / f"{suite}_L1_vs_ref.png")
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

    curves, rows = {}, []
    sm = summary()
    for r in runs:
        idx = range(0, len(r.files), a.every)
        idx = sorted(set(idx) | {len(r.files) - 1})
        curves[r.name] = pd.DataFrame([bubble_metrics(r.load(i)) for i in idx])
        row = dict(run=r.name, **bubble_metrics(r.last))
        row["L1_rho_vs_ref"] = l1_diff(r.last, R[ref].last, "rho")
        row["L1_tracer_vs_ref"] = l1_diff(r.last, R[ref].last, "f")
        row["cells_per_R"] = r.last.cells_per_R
        if not sm.empty:
            m = sm[(sm["suite"] == suite) & (sm["name"] == r.name)]
            if not m.empty:
                for c in ["np", "wall_s", "loop_s", "steps"]:
                    row[c] = m.iloc[0][c]
        rows.append(row)
    plot_mixing(curves, suite)
    table = pd.DataFrame(rows)
    plot_l1(table, suite, ref)
    table.to_csv(FIG / f"{suite}_metrics.csv", index=False)
    print(f"  {suite}: {len(runs)} runs, reference = {ref}")
    return table


def analyze_resolution(a):
    table = analyze_compare("resolution", a)
    if table is None or len(table) < 2:
        return
    runs = {r.name: r for r in runs_of("resolution", a.tracer_mode)}
    finest = max(runs.values(), key=lambda r: r.last.cells_per_R)
    t = table[table["run"] != finest.name].copy()
    t["L1_rho_vs_finest"] = [l1_diff(runs[n].last, finest.last, "rho") for n in t["run"]]
    t["L1_tracer_vs_finest"] = [l1_diff(runs[n].last, finest.last, "f") for n in t["run"]]
    t = t.sort_values("cells_per_R")

    fig, ax = plt.subplots(figsize=(6.5, 4.5), layout="constrained")
    ax.loglog(t["cells_per_R"], t["L1_rho_vs_finest"], "o-", label="density")
    ax.loglog(t["cells_per_R"], t["L1_tracer_vs_finest"], "s--", label="tracer")
    x0, y0 = t["cells_per_R"].iloc[0], t["L1_rho_vs_finest"].iloc[0]
    xs = np.array([t["cells_per_R"].min(), t["cells_per_R"].max()])
    ax.loglog(xs, y0 * (xs / x0) ** -1, "k:", lw=1, label="slope -1")
    ax.loglog(xs, y0 * (xs / x0) ** -2, "k-.", lw=1, label="slope -2")
    ax.set(xlabel="cells per R", ylabel="relative L1 difference",
           title=f"Convergence against finest run ({finest.last.cells_per_R:.0f} cells/R)")
    plain_log_ticks(ax.xaxis, t["cells_per_R"])
    ax.legend()
    fig.savefig(FIG / "resolution_convergence.png")
    plt.close(fig)
    t.to_csv(FIG / "resolution_convergence.csv", index=False)

    if "wall_s" in table:
        tt = table.sort_values("cells_per_R")
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
        ncell = tt["cells_per_R"] ** 2 * 40     # domain is 4 R x 10 R
        a1.loglog(ncell, tt["wall_s"], "o-", label="wall time")
        a1.loglog(ncell, tt["wall_s"].iloc[0] * (ncell / ncell.iloc[0]) ** 1.5, "k:", lw=1,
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
    analyze_compare("amr", a)
    if not fixed:
        print("  amr: no resolution runs, so no fixed-grid comparison")
        return
    fx = max(fixed, key=lambda r: r.last.cells_per_R)
    am = amr[0]
    check_times([fx, am])
    fig, axes = plt.subplots(1, 4, figsize=(14, 4.4))
    (le, ri) = fx.last.edges
    ext = [-ri[0], ri[0], le[1], ri[1]]
    vmin = min(np.log10(fx.last.rho).min(), np.log10(am.last.rho).min())
    vmax = max(np.log10(fx.last.rho).max(), np.log10(am.last.rho).max())
    for ax, r, ttl in [(axes[0], fx, f"fixed {fx.name}"), (axes[1], am, f"AMR {am.name}")]:
        im = ax.imshow(mirror(np.log10(r.last.rho)), origin="lower", extent=ext, cmap="viridis",
                       vmin=vmin, vmax=vmax, interpolation="nearest")
        ax.set_title(ttl, fontsize=10)
    fig.colorbar(im, ax=axes[:2].tolist(), label="log10(rho)", shrink=0.85)
    if am.last.level is not None:
        lv = am.last.level
        nlev = int(lv.max())
        im2 = axes[2].imshow(mirror(lv), origin="lower", extent=ext, interpolation="nearest",
                             cmap=matplotlib.colormaps["cividis"].resampled(nlev),
                             vmin=0.5, vmax=nlev + 0.5)
        axes[2].set_title("AMR level", fontsize=10)
        fig.colorbar(im2, ax=axes[2], ticks=range(1, int(lv.max()) + 1), shrink=0.85)
    sm = summary()
    walls = []
    for suite, r in [("resolution", fx), ("amr", am)]:
        m = sm[(sm["suite"] == suite) & (sm["name"] == r.name)] if not sm.empty else sm
        walls.append(float(m.iloc[0]["wall_s"]) if not m.empty else np.nan)
    axes[3].bar(["fixed", "AMR"], walls, color=["tab:blue", "tab:orange"])
    axes[3].set(title="wall time (s)", ylabel="s")
    for ax in axes[1:3]:
        ax.set_yticklabels([])
    for ax in axes[:3]:
        ax.set_xlabel("r / R")
        ax.grid(False)
    axes[0].set_ylabel("z / R")
    l1 = l1_diff(am.last, fx.last, "rho")
    fig.suptitle(f"t = {fx.last.t:.2f}   |   relative L1(rho), AMR vs fixed = {l1:.3e}", y=1.02)
    fig.savefig(FIG / "amr_vs_fixed.png")
    plt.close(fig)
    print(f"  amr: L1(rho) AMR vs fixed = {l1:.3e}")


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
