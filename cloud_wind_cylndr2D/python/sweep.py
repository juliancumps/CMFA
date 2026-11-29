#!/usr/bin/env python3
"""
sweep.py  -  make and run MPI-AMRVAC variants of the cloud_wind_2D_frametrack setup.

Put the folder 'python' in the setup folder (the folder with amrvac, amrvac.par, mod_usr.t).
Run all commands from the setup folder.

  python python/sweep.py --suite test                     # 1 short run, to test the pipeline
  python python/sweep.py --suite limiters --dry-run       # only write the .par files, do not run
  python python/sweep.py --suite limiters --np 4          # run the limiter sweep
  python python/sweep.py --suite all --np 4               # run all suites (scaling excluded)
  python python/sweep.py --suite scaling                  # timing of 100 steps on 1,2,4,8 CPUs
  python python/sweep.py --suite resolution amr           # nx32 ... nx512 and AMR base 32 + 5 levels

Runs that are already 'ok' in runs/summary.csv are not run again (use --force to run them again).

Each run gets its own folder:  runs/<suite>/<name>/
  amrvac.par        full .par file (base amrvac.par + the changes of this run)
  stdout.txt        screen output of amrvac
  out_XXXX.dat      snapshots           out_.log   AMRVAC log file
  out_history.csv   cloud history (from mod_usr: y_lab, vy_lab, ...)
All runs are listed in runs/summary.csv (wall time, number of steps, scheme, grid).

Suites (assignment items in brackets):
  test        1 run, nx1 = 32, t_max = 0.5                      (pipeline check)
  limiters    tvdlf + threestep/ssprk3, limiter = minmod (ref), woodward, vanleer, koren, cada3   [item 6]
  fluxes      fourstep/ssprk4 + vanleer, flux = tvdlf, hll, hllc                                  [item 7]
              (onestep + tvd (Roe) only with --with-roe, see the note below)
  steppers    hllc + vanleer, time stepper = onestep, twostep (PC, ssprk2), threestep, fourstep, fivestep
  resolution  group scheme, fixed grid, nx1 = 32, 64, ..., --max-nx1 (default 512)              [item 5]
              nx1 = 32, 64, 128, 256, 512 gives 2560 ... 655360 cells, i.e. 50^2 ... 800^2 cells
  amr         group scheme, base 32 x 80, levels so that the finest level = --max-nx1             [item 8]
  scaling     100 steps, no I/O, on --np-list CPUs, fixed grid and AMR                            [item 9]

Note on onestep + tvd (Roe): in MPI-AMRVAC 3.3 (and master) flux_scheme = 'tvd' stops at step 0
in non-Cartesian geometry. In src/mod_finite_difference.t, subroutine centdiff, the line
    inv_volume=1.d0/block%dvolume
needs (ixO^S) (line 402 in 3.3, line 442 in master). The run is therefore off by default.
"""
import argparse
import csv
import math
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path

SETUP = Path(__file__).resolve().parent.parent
RUNS = SETUP / "runs"
SUMMARY = RUNS / "summary.csv"

# Scheme of the group reference run (amrvac.par)
REF = ("threestep", "ssprk3", "hllc", "vanleer")

ALL_SUITES = ["test", "limiters", "fluxes", "steppers", "resolution", "amr", "scaling"]
DEFAULT_ALL = ["limiters", "fluxes", "steppers", "resolution", "amr"]

FIELDS = ["suite", "name", "status", "np", "wall_s", "loop_s", "steps", "n_dat",
          "time_stepper", "time_integrator", "flux_scheme", "limiter",
          "domain_nx1", "domain_nx2", "refine_max_level", "cells_per_R", "run_dir"]


# --------------------------------------------------------------------------- helpers
def fnum(x):
    """Python float -> Fortran double literal."""
    return f"{x:.10e}".replace("e", "d")


def scheme(stepper, integrator, flux, limiter):
    return {
        "time_stepper": f"'{stepper}'",
        "time_integrator": f"'{integrator}'",
        "flux_scheme": f"20*'{flux}'",
        "limiter": f"20*'{limiter}'",
    }


def grid(nx1, levels=1):
    """Domain is r in [0,4], z in [-5,5]: nx2 = 2.5 nx1 gives square cells."""
    if nx1 % 32:
        sys.exit(f"nx1 = {nx1}: use a multiple of 32 (block size 16, and nx2 = 2.5 nx1).")
    return {
        "domain_nx1": str(nx1),
        "domain_nx2": str(nx1 * 5 // 2),
        "refine_max_level": str(levels),
    }


def set_namelist(text, group, key, value):
    """Set key = value in namelist &group. Remove the old line(s) of that key."""
    pat = re.compile(rf"(^[ \t]*&{group}\b[^\n]*\n)(.*?)(^[ \t]*/[ \t]*$)", re.S | re.M | re.I)
    m = pat.search(text)
    line = f"   {key} = {value}   ! set by sweep.py\n"
    if m is None:
        return text.rstrip("\n") + f"\n\n &{group}\n{line} /\n"
    keypat = re.compile(rf"^[ \t]*{re.escape(key)}[ \t]*[=(][^\n]*\n?", re.M | re.I)
    body = keypat.sub("", m.group(2))
    if body and not body.endswith("\n"):
        body += "\n"
    return text[:m.start(2)] + body + line + text[m.end(2):]


def make_par(base_text, overrides):
    text = base_text
    for group, kv in overrides.items():
        for key, value in kv.items():
            text = set_namelist(text, group, key, value)
    return text


def parse_timing(stdout):
    """AMRVAC prints its own timers at the end. Try some known formats."""
    out = {"loop_s": ""}
    for pat in (r"timeloop took\s*:?\s*([0-9.]+(?:[EeDd][+-]?\d+)?)",
                r"time\s*loop\s*took\s*:?\s*([0-9.]+(?:[EeDd][+-]?\d+)?)"):
        m = re.search(pat, stdout, re.I)
        if m:
            out["loop_s"] = float(m.group(1).replace("D", "E").replace("d", "e"))
            break
    return out


def last_step(logfile):
    """Last step number in the AMRVAC .log file (first column)."""
    if not logfile.exists():
        return ""
    step = ""
    for line in logfile.read_text(errors="ignore").splitlines():
        tok = line.split()
        if tok and re.fullmatch(r"\d+", tok[0]):
            step = int(tok[0])
    return step


def read_summary():
    rows = {}
    if SUMMARY.exists():
        with open(SUMMARY, newline="") as fh:
            for r in csv.DictReader(fh):
                rows[(r["suite"], r["name"])] = r
    return rows


def write_summary(rows):
    RUNS.mkdir(exist_ok=True)
    with open(SUMMARY, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        for key in sorted(rows):
            w.writerow(rows[key])


# --------------------------------------------------------------------------- variants
def build_variants(a, suites):
    V = []

    def add(suite, name, sch, grd, extra=None, nproc=None):
        tmax = 0.5 if suite == "test" else a.tmax
        ov = {
            "filelist": {"base_filename": f"'runs/{suite}/{name}/out_'",
                         "autoconvert": ".true." if a.vtu else ".false."},
            "savelist": {"dtsave_dat": fnum(tmax / a.nsnap),
                         "dtsave_log": fnum(min(0.1, tmax / 50)),
                         "dtsave_custom": fnum(min(0.05, tmax / 50))},
            "stoplist": {"time_max": fnum(tmax)},
            "methodlist": dict(sch),
            "meshlist": dict(grd),
        }
        for g, kv in (extra or {}).items():
            ov.setdefault(g, {}).update(kv)
        V.append(dict(suite=suite, name=name, np=nproc or a.np, overrides=ov))

    fixed = grid(a.nx1, 1)

    if "test" in suites:
        add("test", "nx32", scheme(*REF), grid(32, 1))

    if "limiters" in suites:          # assignment item 6 (reference: tvdlf + minmod)
        for lim in ["minmod", "woodward", "vanleer", "koren", "cada3"]:
            add("limiters", f"tvdlf_{lim}", scheme("threestep", "ssprk3", "tvdlf", lim), fixed)

    if "fluxes" in suites:            # assignment item 7
        for fl in ["tvdlf", "hll", "hllc"]:
            add("fluxes", f"fourstep_{fl}", scheme("fourstep", "ssprk4", fl, "vanleer"), fixed)
        if a.with_roe:                # off by default: tvd fails in cylindrical geometry (see docstring)
            add("fluxes", "onestep_tvd", scheme("onestep", "Forward_Euler", "tvd", "vanleer"), fixed)

    if "steppers" in suites:          # RK2 / RK3 / RK4 / RK5 comparison
        for st, ti in [("onestep", "Forward_Euler"),
                       ("twostep", "Predictor_Corrector"), ("twostep", "ssprk2"),
                       ("threestep", "ssprk3"), ("fourstep", "ssprk4"),
                       ("fourstep", "rk4"), ("fivestep", "ssprk5")]:
            add("steppers", f"{st}_{ti}", scheme(st, ti, "hllc", "vanleer"), fixed)

    if "resolution" in suites:        # assignment item 5
        n = 32
        while n <= a.max_nx1:
            add("resolution", f"nx{n}", scheme(*REF), grid(n, 1))
            n *= 2

    if "amr" in suites:               # assignment item 8
        levels = int(round(math.log2(a.max_nx1 / 32))) + 1
        add("amr", f"amr_base32_L{levels}", scheme(*REF), grid(32, levels))

    if "scaling" in suites:           # assignment item 9
        stop = {"stoplist": {"it_max": "100", "time_max": "1.0d9"},
                "savelist": {"dtsave_dat": "1.0d9", "dtsave_log": "1.0d9",
                             "dtsave_custom": "1.0d9"},
                "filelist": {"autoconvert": ".false."}}
        for p in a.np_list:
            add("scaling", f"fixed_nx{a.nx1}_np{p}", scheme(*REF), grid(a.nx1, 1), stop, p)
            add("scaling", f"amr_L3_np{p}", scheme(*REF), grid(32, 3), stop, p)
    return V


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--suite", nargs="+", default=["test"], choices=ALL_SUITES + ["all"])
    ap.add_argument("--np", type=int, default=4, help="MPI processes (default 4)")
    ap.add_argument("--np-list", type=int, nargs="+", default=[1, 2, 4, 8], help="CPUs for --suite scaling")
    ap.add_argument("--tmax", type=float, default=8.0, help="end time of the sweep runs (default 8 = about 2 t_cc)")
    ap.add_argument("--nsnap", type=int, default=16, help="number of snapshots per run (default 16)")
    ap.add_argument("--nx1", type=int, default=128, help="fixed-grid nx1 for limiters/fluxes/steppers (default 128 = 32 cells/R)")
    ap.add_argument("--max-nx1", type=int, default=512, help="finest nx1 for resolution and amr (default 512 = 128 cells/R)")
    ap.add_argument("--with-roe", action="store_true",
                    help="also make the onestep + tvd (Roe) run in the fluxes suite (fails in cylindrical geometry)")
    ap.add_argument("--base-par", default="amrvac.par")
    ap.add_argument("--exe", default="./amrvac")
    ap.add_argument("--mpirun", default="mpirun")
    ap.add_argument("--mpirun-args", default="", help='extra mpirun arguments, e.g. "--oversubscribe"')
    ap.add_argument("--vtu", action="store_true", help="also write .vtu files for ParaView")
    ap.add_argument("--only", nargs="+", default=None, help="run only these run names")
    ap.add_argument("--force", action="store_true", help="run again, also if the run was OK before")
    ap.add_argument("--dry-run", action="store_true", help="write the .par files, do not run amrvac")
    a = ap.parse_args()

    suites = DEFAULT_ALL if "all" in a.suite else a.suite
    base = SETUP / a.base_par
    if not base.exists():
        sys.exit(f"Base par file not found: {base}")
    base_text = base.read_text()
    exe = SETUP / a.exe
    if not a.dry_run and not exe.exists():
        sys.exit(f"amrvac executable not found: {exe}. Compile it first (setup.pl -d=2; make).")

    rows = read_summary()
    variants = build_variants(a, suites)
    if a.only:
        variants = [v for v in variants if v["name"] in a.only]
    print(f"{len(variants)} run(s) in suite(s): {', '.join(suites)}")

    for k, v in enumerate(variants, 1):
        rdir = RUNS / v["suite"] / v["name"]
        rdir.mkdir(parents=True, exist_ok=True)
        par = rdir / "amrvac.par"
        par.write_text(make_par(base_text, v["overrides"]))
        rel = par.relative_to(SETUP)
        cmd = [a.mpirun, *shlex.split(a.mpirun_args), "-np", str(v["np"]), a.exe, "-i", str(rel)]

        key = (v["suite"], v["name"])
        old = rows.get(key)
        tag = f"[{k}/{len(variants)}] {v['suite']}/{v['name']}"
        if a.dry_run:
            print(f"{tag}: wrote {rel}\n    {' '.join(cmd)}")
            continue
        if old and old.get("status") == "ok" and not a.force:
            print(f"{tag}: already done (use --force to run again)")
            continue

        print(f"{tag}: running ...", flush=True)
        t0 = time.perf_counter()
        with open(rdir / "stdout.txt", "w") as fh:
            proc = subprocess.run(cmd, cwd=SETUP, stdout=fh, stderr=subprocess.STDOUT)
        wall = time.perf_counter() - t0
        stdout = (rdir / "stdout.txt").read_text(errors="ignore")

        n_dat = len(list(rdir.glob("out_[0-9][0-9][0-9][0-9].dat")))
        ok = proc.returncode == 0 and (n_dat > 0 or v["suite"] == "scaling")
        ml, mesh = v["overrides"]["methodlist"], v["overrides"]["meshlist"]
        nx1, lev = int(mesh["domain_nx1"]), int(mesh["refine_max_level"])
        row = dict(
            suite=v["suite"], name=v["name"], status="ok" if ok else f"FAILED({proc.returncode})",
            np=v["np"], wall_s=f"{wall:.2f}", steps=last_step(rdir / "out_.log"), n_dat=n_dat,
            time_stepper=ml["time_stepper"].strip("'"), time_integrator=ml["time_integrator"].strip("'"),
            flux_scheme=ml["flux_scheme"].split("*")[-1].strip("'"),
            limiter=ml["limiter"].split("*")[-1].strip("'"),
            domain_nx1=nx1, domain_nx2=int(mesh["domain_nx2"]), refine_max_level=lev,
            cells_per_R=nx1 // 4 * 2 ** (lev - 1), run_dir=str(rdir.relative_to(SETUP)),
            **parse_timing(stdout),
        )
        rows[key] = row
        write_summary(rows)
        print(f"    {row['status']}  wall = {wall:.1f} s  steps = {row['steps']}  snapshots = {n_dat}")
        if not ok:
            print(f"    see {rdir.relative_to(SETUP)}/stdout.txt")

    if not a.dry_run:
        print(f"Summary: {SUMMARY.relative_to(SETUP)}")


if __name__ == "__main__":
    main()
