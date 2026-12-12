#!/usr/bin/env python3
"""Time the DoubleGyre problem in REMORA and Oceananigans on the same machine.

Each run takes --warmup steps that are not timed (Julia compilation, REMORA's first
Euler step and arena growth), then --steps timed steps at the same dt. The table gives the
wall time per step and per cell per step, and the volume-mean kinetic energy and largest
|u| at the end of each run, so a mismatch in the set-up shows up next to the timings.

    python3 run_bench.py --remora <build>/Exec/remora_exec --julia ~/.juliaup/bin/julia \
        --sizes 128x256x32 256x512x32 --configs cpu:1 cpu:4 --work <dir>

Configurations, the same for both models:

- cpu:RxT: R MPI ranks with T threads each (OpenMP in REMORA, which then needs a build
  with OpenMP; Julia threads in Oceananigans). cpu:N is cpu:Nx1.
- gpu:N: N MPI ranks with one GPU each. gpu is gpu:1.

The domain is split among the ranks along y: REMORA into at least R boxes, Oceananigans
into R slabs (Partition(1, R)), so NY must be a multiple of R.
"""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LX, LY, H, G, NU = 1.0e6, 2.0e6, 500.0, 9.81, 1280.0


def default_dt(nx, ndtfast):
    """Largest whole-second dt with barotropic Courant number 0.5 per substep and
    horizontal-diffusion number 0.05, capped at the 3600 s of Exec/DoubleGyre."""
    dx = LX / nx
    dt_bt = 0.5 * dx / (math.sqrt(G * H) * math.sqrt(2.0)) * ndtfast
    dt_diff = 0.05 * dx * dx / NU
    return float(math.floor(min(3600.0, dt_bt, dt_diff)))


def parse_size(s):
    nx, ny, nz = (int(v) for v in s.lower().split("x"))
    if nx % 8 or ny % 8:
        sys.exit(f"{s}: NX and NY must be multiples of amr.blocking_factor = 8")
    return nx, ny, nz


def parse_config(cfg):
    """cpu:RxT, cpu:N, gpu:N or gpu -> (kind, ranks, threads)."""
    kind, _, spec = cfg.partition(":")
    if kind not in ("cpu", "gpu"):
        sys.exit(f"{cfg}: configurations are cpu:RxT, cpu:N, gpu:N or gpu")
    if kind == "gpu":
        return kind, int(spec or 1), 1
    ranks, _, threads = spec.partition("x")
    return kind, int(ranks or 1), int(threads or 1)


_mpiexec = None


def julia_mpiexec(a):
    """The mpiexec of the MPI library MPI.jl uses, for multi-rank Julia runs."""
    global _mpiexec
    if _mpiexec is None:
        _mpiexec = subprocess.run(
            [a.julia, f"--project={HERE}", "-e", "using MPI; print(MPI.mpiexec().exec[1])"],
            capture_output=True, text=True, check=True).stdout.strip()
    return _mpiexec


def split_boxes(nx, ny, nranks):
    """max_grid_size giving at least nranks boxes, cut along y first."""
    mgx, mgy = nx, ny
    while (nx // mgx) * (ny // mgy) < nranks:
        if mgy >= mgx and mgy % 16 == 0:
            mgy //= 2
        elif mgx % 16 == 0:
            mgx //= 2
        else:
            break
    return mgx, mgy


def read_plotfile(plt):
    """Single-level AMReX plotfile -> dict of name -> array (nx, ny, nz)."""
    with open(os.path.join(plt, "Header")) as f:
        lines = f.read().split("\n")
    nvar = int(lines[1])
    names = lines[2:2 + nvar]
    with open(os.path.join(plt, "Level_0", "Cell_H")) as f:
        cell_h = f.read()
    lo_hi = re.findall(r"\(\((\d+),(\d+),(\d+)\) \((\d+),(\d+),(\d+)\)", cell_h)
    hi = np.max(np.array([[int(v) for v in b[3:]] for b in lo_hi]), axis=0)
    out = {n: np.zeros(tuple(hi + 1)) for n in names}
    for fname, offset in re.findall(r"FabOnDisk: (\S+) (\d+)", cell_h):
        with open(os.path.join(plt, "Level_0", fname), "rb") as f:
            f.seek(int(offset))
            header = f.readline().decode()
            m = re.search(r"\(\((\d+),(\d+),(\d+)\) \((\d+),(\d+),(\d+)\)", header)
            lo = [int(v) for v in m.groups()[:3]]
            bhi = [int(v) for v in m.groups()[3:]]
            shape = [h - l + 1 for l, h in zip(lo, bhi)]
            ncomp = int(header.split()[-1])
            big_endian = "(8 7 6 5 4 3 2 1)" not in header
            dtype = ">f8" if big_endian else "<f8"
            data = np.fromfile(f, dtype=dtype, count=int(np.prod(shape)) * ncomp)
        data = data.reshape([ncomp] + shape[::-1])  # Fortran order per component
        for c, n in enumerate(names):
            out[n][lo[0]:bhi[0] + 1, lo[1]:bhi[1] + 1, lo[2]:bhi[2] + 1] = data[c].T
    return out


def run(cmd, env, log):
    with open(log, "w") as f:
        f.write(" ".join(cmd) + "\n")
        f.flush()
        p = subprocess.run(cmd, env=env, stdout=f, stderr=subprocess.STDOUT)
    with open(log) as f:
        text = f.read()
    if p.returncode != 0:
        print(f"  FAILED (exit {p.returncode}), see {log}")
        return None
    return text


def run_remora(a, cfg, size, dt, rundir):
    nx, ny, nz = size
    kind, nranks, nthreads = parse_config(cfg)
    mgx, mgy = split_boxes(nx, ny, nranks)
    nstep = a.warmup + a.steps
    with open(os.path.join(HERE, "inputs_doublegyre.in")) as f:
        text = f.read()
    subs = {"NSTEP": nstep, "NX": nx, "NY": ny, "NZ": nz, "MGX": mgx, "MGY": mgy,
            "DT": dt, "NDTFAST": a.ndtfast, "PLOTFILE": "plt", "PLOTINT": nstep}
    for k, v in subs.items():
        text = text.replace(f"@{k}@", str(v))
    text += "\n" + "\n".join(a.remora_extra) + "\n"
    os.makedirs(rundir, exist_ok=True)
    inputs = os.path.join(rundir, "inputs")
    with open(inputs, "w") as f:
        f.write(text)
    env = dict(os.environ, OMP_NUM_THREADS=str(nthreads))
    if kind == "gpu":
        cmd = (a.gpu_launcher.format(n=nranks, t=nthreads, c=nthreads * a.smt).split()
               + [os.path.abspath(a.remora_gpu), "inputs"])
    else:
        cmd = (a.launcher.format(n=nranks, t=nthreads, c=nthreads * a.smt).split()
               + [os.path.abspath(a.remora), "inputs"])
    cwd = os.getcwd()
    os.chdir(rundir)
    try:
        out = run(cmd, env, "remora.log")
    finally:
        os.chdir(cwd)
    if out is None:
        return None
    if nthreads > 1 and "OMP initialized with" not in out:
        print(f"  {a.remora} has no OpenMP, so it ran {cfg} on one thread per rank")
        return None
    times = [float(t) for t in re.findall(r"Timestep time = (\S+) seconds", out)]
    if len(times) != nstep:
        print(f"  REMORA printed {len(times)} step times, expected {nstep}")
        return None
    elapsed = sum(times[a.warmup:])
    plt = os.path.join(rundir, f"plt{nstep:05d}")
    ke = umax = float("nan")
    fields = None
    if os.path.isdir(plt):
        d = read_plotfile(plt)
        u, v = d["x_velocity"], d["y_velocity"]
        ke = 0.5 * float(np.mean(u * u + v * v))
        umax = float(np.max(np.abs(u)))
        if a.compare:
            fields = {"u": u, "v": v, "T": d["temp"], "S": d["salt"]}
        if not a.keep_plotfiles:
            shutil.rmtree(plt)
    return {"time_s": elapsed, "ke": ke, "umax": umax, "boxes": f"{mgx}x{mgy}",
            "fields": fields}


def run_oceananigans(a, cfg, size, dt, rundir):
    nx, ny, nz = size
    kind, nranks, nthreads = parse_config(cfg)
    if ny % nranks:
        print(f"  NY = {ny} is not a multiple of {nranks} ranks")
        return None
    os.makedirs(rundir, exist_ok=True)
    if a.julia_launcher:
        launcher = a.julia_launcher.format(n=nranks, t=nthreads, c=nthreads * a.smt).split()
    elif nranks > 1:
        launcher = [julia_mpiexec(a), "-n", str(nranks)]
    else:
        launcher = []
    cmd = launcher + [
           a.julia, f"--project={HERE}", "-t", str(nthreads),
           os.path.join(HERE, "double_gyre.jl"), "--arch", kind.upper(),
           "--partition", "1", str(nranks),
           "--size", str(nx), str(ny), str(nz), "--dt", str(dt),
           "--ndtfast", str(a.ndtfast), "--warmup", str(a.warmup), "--steps", str(a.steps)]
    if a.substeps:
        cmd += ["--substeps", str(a.substeps)]
    dump = os.path.abspath(os.path.join(rundir, "fields.bin"))
    if a.compare:
        cmd += ["--dump", dump]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    out = run(cmd, env, os.path.join(rundir, "oceananigans.log"))
    if out is None:
        return None
    m = re.search(r"^RESULT (.*)$", out, re.M)
    if not m:
        print("  no RESULT line from Oceananigans")
        return None
    r = dict(kv.split("=", 1) for kv in m.group(1).split())
    fields = None
    if a.compare:
        raw = np.fromfile(dump, dtype="<f8").reshape(4, nz, ny, nx)
        fields = {n: raw[c].transpose(2, 1, 0) for c, n in enumerate(("u", "v", "T", "S"))}
        os.remove(dump)
    return {"time_s": float(r["time_s"]), "ke": float(r["ke"]), "umax": float(r["umax"]),
            "boxes": "-", "fields": fields}


def compare_fields(ref, other):
    """Per-field differences of other from ref (REMORA). Tracers are compared as
    departures from their initial state's volume mean, so the error is measured against
    the part of T and S that varies."""
    for n in ("u", "v", "T", "S"):
        a, b = ref[n], other[n]
        var = a - a.mean()
        rel = np.sqrt(np.mean((b - a) ** 2)) / np.sqrt(np.mean(var ** 2))
        corr = np.corrcoef(a.ravel(), b.ravel())[0, 1]
        print(f"  {n}: max|REMORA| {np.max(np.abs(a)):.4g}  max|Oceananigans| "
              f"{np.max(np.abs(b)):.4g}  rms diff / rms variation {rel:.3g}  "
              f"correlation {corr:.5f}")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--remora", help="REMORA executable (MPI, CPU)")
    p.add_argument("--remora-gpu", help="REMORA executable built with CUDA")
    p.add_argument("--julia", default=os.path.expanduser("~/.juliaup/bin/julia"))
    p.add_argument("--launcher", default="mpirun -np {n} --bind-to none",
                   help="launch command for CPU runs of REMORA; {n} is the rank count, "
                        "{t} the threads per rank and {c} the logical CPUs per rank")
    p.add_argument("--smt", type=int, default=1,
                   help="logical CPUs per core, for {c} (2 on Perlmutter)")
    p.add_argument("--gpu-launcher", default="",
                   help="launch command for GPU runs of REMORA (default: none, for a build "
                        "without MPI on one GPU), e.g. srun -n {n} --gpus-per-task=1")
    p.add_argument("--julia-launcher", default="",
                   help="launch command for Oceananigans (default: none on one rank, "
                        "MPI.jl's mpiexec on more), e.g. srun -n {n} -c {t}")
    p.add_argument("--sizes", nargs="+", default=["64x128x32", "128x256x32", "256x512x32"])
    p.add_argument("--configs", nargs="+", default=["cpu:1", "cpu:4"])
    p.add_argument("--models", nargs="+", default=["remora", "oceananigans"])
    p.add_argument("--steps", type=int, default=50)
    p.add_argument("--warmup", type=int, default=10)
    p.add_argument("--ndtfast", type=int, default=20)
    p.add_argument("--substeps", type=int, default=0,
                   help="Oceananigans barotropic substeps (default: ndtfast)")
    p.add_argument("--dt", type=float, default=0.0, help="baroclinic dt (default: from grid)")
    p.add_argument("--remora-extra", nargs="*", default=[],
                   help="extra REMORA input lines, e.g. remora.omp_tile_size=1024000 16 1024000")
    p.add_argument("--work", default="doublegyre_bench")
    p.add_argument("--keep-plotfiles", action="store_true")
    p.add_argument("--compare", action="store_true",
                   help="compare the final u, v, T, S of the two models cell by cell")
    a = p.parse_args()

    rows = []
    for s in a.sizes:
        size = parse_size(s)
        dt = a.dt or default_dt(size[0], a.ndtfast)
        for cfg in a.configs:
            res = {}
            for model in a.models:
                gpu = parse_config(cfg)[0] == "gpu"
                if model == "remora" and not (a.remora_gpu if gpu else a.remora):
                    print(f"{model:12s} {cfg:6s} {s:14s} skipped: no "
                          f"{'--remora-gpu' if gpu else '--remora'} binary given", flush=True)
                    continue
                rundir = os.path.join(a.work, f"{model}_{cfg.replace(':', '')}_{s}")
                print(f"{model:12s} {cfg:6s} {s:14s} dt={dt:g}", flush=True)
                fn = run_remora if model == "remora" else run_oceananigans
                r = fn(a, cfg, size, dt, rundir)
                if r:
                    res[model] = r
                    ncell = size[0] * size[1] * size[2]
                    rows.append((s, cfg, model, dt, r["boxes"], r["time_s"] / a.steps,
                                 1e9 * r["time_s"] / (a.steps * ncell), r["ke"], r["umax"]))
            if "remora" in res and "oceananigans" in res:
                ratio = res["remora"]["time_s"] / res["oceananigans"]["time_s"]
                print(f"  REMORA / Oceananigans time = {ratio:.2f}")
                if a.compare and res["remora"]["fields"] and res["oceananigans"]["fields"]:
                    compare_fields(res["remora"]["fields"], res["oceananigans"]["fields"])

    header = ("size", "config", "model", "dt", "boxes", "s/step", "ns/cell/step",
              "KE (m2/s2)", "max|u|")
    csv = os.path.join(a.work, "results.csv")
    os.makedirs(a.work, exist_ok=True)
    with open(csv, "w") as f:
        f.write(",".join(header) + "\n")
        for r in rows:
            f.write(",".join(str(v) for v in r) + "\n")
    print()
    print("{:>12} {:>6} {:>12} {:>6} {:>10} {:>10} {:>12} {:>12} {:>10}".format(*header))
    for r in rows:
        print("{:>12} {:>6} {:>12} {:>6g} {:>10} {:>10.4g} {:>12.4g} {:>12.4e} {:>10.4g}"
              .format(*r))
    print(f"\n{csv}")


if __name__ == "__main__":
    main()
