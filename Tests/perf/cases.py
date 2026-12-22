#!/usr/bin/env python3
"""Named timing cases: write their inputs, run them, and tabulate the results.

    python3 Tests/perf/cases.py list
    python3 Tests/perf/cases.py run --work <dir> --arch cpu --cfg 4x1 \\
        --exe base=<path> new=<path> --launch "mpirun -n {R}" --case ccs ccsfennel [options]
    python3 Tests/perf/cases.py estimate --arch cpu --cfg 128x1 64x2 --nexe 2 --case upwgls
    python3 Tests/perf/cases.py table <dir>

perlmutter_phase1.sh -C writes job scripts that call "run". A CPU configuration is RxT, R MPI
ranks with T threads each; a GPU configuration is N, that many ranks with one GPU each.

A run is timed from the start of step 11 to the end of the last step, by the wall clock at
which the "Coarse STEP" lines arrive, so it needs no support in the binary and leaves out
start-up, the first ten steps and the last plotfile. Repeats alternate the order of the
binaries. The last plotfiles of the first repeat are compared with those of the first binary
when --fcompare is given. <dir>/<case>/<arch>_<cfg>_<label>_r<repeat>/ holds each run.
"""
import argparse
import csv
import glob
import json
import math
import os
import re
import shutil
import sqlite3
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
WARMUP = 10

GLS = ["gls.in"]


def upwelling_boxes(nx, ny, arch, n):
    m = 256 if arch == "gpu" else 128 if nx * ny >= 1024 * 2048 else 64
    return [(m, m)]


def ccs_boxes(nx, ny, arch, n):
    """One box per rank, all the same size, so that no rank waits for another. AMReX makes level-0
    boxes from pairs of cells, so an odd size becomes the next smaller even one, with more boxes
    than asked for. 168 x 336 divides evenly over 16, 32, 63 and 126 ranks, but not 64 or 128."""
    fits = [(nx // i, ny // (n // i)) for i in range(1, n + 1)
            if n % i == 0 and nx % (2 * i) == 0 and ny % (2 * (n // i)) == 0]
    if not fits:
        sys.exit(f"{nx} x {ny} does not divide into {n} equal boxes of even size; "
                 "use another number of ranks")
    return [min(fits, key=lambda b: (b[0] + b[1], b[0]))]


def small_nest_boxes(nx, ny, arch, n):
    if arch == "gpu":
        return [(320, 320), (320, 320)]
    return [(40, 80), (80, 80)]


def jet_boxes(nx, ny, arch, n):
    return [(256, 192), (288, 240)] if arch == "gpu" else [(32, 48), (36, 60)]


def fixed(cpu, gpu):
    return lambda nx, ny, arch, n: [(gpu, gpu) if arch == "gpu" else (cpu, cpu)]


def upw(size, frags, extra=(), boxes=upwelling_boxes, cost=1.0, base=None, what="", nest=None):
    return dict(template="upwelling_perf.in", size=size, frags=list(frags), extra=list(extra),
                boxes=boxes, cost=cost, base=base, what=what, nest=nest,
                width=41000.0, depth=150.0, dtmax=50.0)


A, AQ, B, C = (1024, 2048, 40), (512, 1024, 40), (640, 1280, 20), (168, 336, 20)
IMPL = ["remora.vert_adv_implicit = true"]
GMAX = ["remora.gls_max_dt = @DT/8@"]
BDRAG = ["remora.implicit_bdrag = true"]
NEST = (1.0 / 16.0, 4)          # share of the domain refined, ratio
CASES = {
    "upwgls": upw(A, GLS, what="Upwelling with GLS"),
    "upwglsq": upw(AQ, GLS, what="upwgls on a quarter of the cells: one GPU's load"),
    "upwkpp": upw(A, ["kpp.in"], cost=1.3, base="upwgls", what="KPP for GLS, with bulk fluxes"),
    "upwvadv": upw(A, GLS, IMPL, cost=1.1, base="upwgls", what="vert_adv_implicit"),
    "upwgmax": upw(A, GLS, GMAX, cost=1.5, base="upwgls", what="gls_max_dt, 8 sub-steps"),
    "upwbdrag": upw(A, GLS, BDRAG, base="upwgls", what="implicit_bdrag"),
    "upwall3": upw(A, GLS, IMPL + GMAX + BDRAG, cost=1.6, base="upwgls",
                   what="the three options together"),
    "upwsmallnest": upw(B, GLS + ["small_patch.in"], boxes=small_nest_boxes, nest=NEST,
                        cost=1.35, what="refined Upwelling with GLS, small ratio-4 patch"),
    "nestplt": upw(B, GLS + ["small_patch.in"], ["remora.plot_int = 20"], boxes=small_nest_boxes,
                   nest=NEST, base="upwsmallnest", cost=1.4, what="a plotfile every 20 steps"),
    "nestnc": upw(B, GLS + ["small_patch.in"],
                  ["remora.plot_int = 20", "remora.plotfile_type = netcdf"],
                  boxes=small_nest_boxes, nest=NEST, base="upwsmallnest", cost=1.8,
                  what="NetCDF history every 20 steps"),
    "ccs": upw(C, GLS, boxes=ccs_boxes, what="168 x 336 x 20 with GLS, a small regional grid"),
    "ccsbulk": upw(C, GLS + ["bulk.in"], boxes=ccs_boxes, base="ccs", cost=1.1,
                   what="ccs with the forcing and dye of ccsfennel"),
    "ccsfennel": upw(C, GLS + ["fennel.in"], boxes=ccs_boxes, base="ccsbulk", cost=2.4,
                     what="Fennel biology"),
    "ccskpp": upw(C, ["kpp.in"], boxes=ccs_boxes, base="ccs", cost=1.3,
                  what="KPP for GLS, with bulk fluxes"),
    "ccsvadv": upw(C, GLS, IMPL, boxes=ccs_boxes, base="ccs", what="vert_adv_implicit"),
    "ccsgmax": upw(C, GLS, GMAX, boxes=ccs_boxes, base="ccs", cost=1.5,
                   what="gls_max_dt, 8 sub-steps"),
    "ccsbdrag": upw(C, GLS, BDRAG, boxes=ccs_boxes, base="ccs", what="implicit_bdrag"),
    "ccsall3": upw(C, GLS, IMPL + GMAX + BDRAG, boxes=ccs_boxes, base="ccs", cost=1.6,
                   what="the three options together"),
    "particles": upw(AQ, GLS + ["particles.in"], cost=1.3, base="upwglsq",
                     what="a tracer particle per cell of the middle quarter; USE_PARTICLES=TRUE"),
    "advml": dict(template="advection_ml_perf.in", size=(512, 512, 16), frags=[], extra=[],
                  boxes=fixed(32, 256), cost=2.0, base=None, nest=None,
                  what="tracer blob, level 1 rebuilt every 5 steps",
                  width=40000.0, depth=150.0, dtmax=50.0),
    "dgyre": dict(template="double_gyre_perf.in", size=(512, 1024, 32), frags=[], extra=[],
                  boxes=fixed(64, 256), cost=1.0, base=None, nest=None,
                  what="DoubleGyre, constant vertical mixing",
                  width=1.0e6, depth=500.0, dtmax=1000.0),
    "jet": dict(template="jet_perf.in", size=(512, 384, 40), frags=GLS, extra=[],
                boxes=jet_boxes, cost=1.3, base=None, nest=(0.15625, 3), data="jet",
                what="Gulf Stream-like: masked, refined, NetCDF forcing, boundary, climatology",
                # The refined level needs a step well below the barotropic limit
                width=1.536e6, depth=4000.0, dtmax=75.0),
}

# Timing probes of REMORA_ExchangeProbe.H
for _b, _s in (("upwsmallnest", "nest"), ("dgyre", "dg")):
    for _k, _x in (("base", []), ("sep1", ["remora.probe_separate = 1"]),
                   ("mrg1", ["remora.probe_merged = 1"]), ("sep2", ["remora.probe_separate = 2"]),
                   ("mrg2", ["remora.probe_merged = 2"]), ("scp5", ["remora.probe_scopes = 5"])):
        CASES[_s + _k] = dict(CASES[_b], extra=CASES[_b]["extra"] + _x,
                              base=None if _k == "base" else _s + "base",
                              what=" ".join(_x) or "no probe")


def step_size(c, size):
    """Barotropic Courant number 0.35 along x with 30 fast steps, as in perlmutter_phase1.sh."""
    dx = c["width"] / size[0]
    return round(min(c["dtmax"], 30 * 0.35 * dx / math.sqrt(9.81 * c["depth"])), 2)


def ranks_threads(arch, cfg):
    if arch == "gpu":
        return int(cfg), 1
    r, _, t = cfg.partition("x")
    return int(r), int(t or 1)


def write_inputs(name, arch, cfg, nstep, path, size=None, boxes=None):
    c = CASES[name]
    size = size or c["size"]
    n = ranks_threads(arch, cfg)[0]
    bx = boxes or c["boxes"](size[0], size[1], arch, n)
    dt = step_size(c, size)
    text = open(os.path.join(HERE, "inputs", c["template"])).read()
    for f in c["frags"]:
        frag = open(os.path.join(HERE, "inputs", f)).read()
        if f == "gls.in":           # one line of name=value words, for a command line
            frag = "\n".join(frag.split())
        text += "\n" + frag + "\n"
    text += "\n".join(c["extra"]) + "\n"
    # A box always holds whole columns, so nothing constrains the number of levels
    text = text.replace("amr.blocking_factor = 8\n", "")
    for i, d in enumerate("xy"):
        bf = 8
        while any(m % bf for m in [size[i]] + [b[i] for b in bx]):
            bf //= 2
        text += f"amr.blocking_factor_{d} = {bf}\n"
    text += "amr.blocking_factor_z = 1\n"
    for k, v in (("NSTEP", nstep), ("NX", size[0]), ("NY", size[1]), ("NZ", size[2]),
                 ("MGX", " ".join(str(b[0]) for b in bx)),
                 ("MGY", " ".join(str(b[1]) for b in bx)), ("DT/8", dt / 8), ("DT", dt)):
        text = text.replace(f"@{k}@", str(v))
    # A repeated name would be reported as set twice, so keep the last value of each
    last = {}
    lines = text.splitlines()
    for i, line in enumerate(lines):
        m = re.match(r"\s*([\w.]+)\s*=", line)
        if m:
            last[m.group(1)] = i
    keep = [line for i, line in enumerate(lines)
            if not (re.match(r"\s*([\w.]+)\s*=", line)
                    and last[re.match(r"\s*([\w.]+)\s*=", line).group(1)] != i)]
    with open(path, "w") as f:
        f.write("\n".join(keep) + "\n")


def cells(name, size=None):
    """Cells on all levels, and cell updates per level-0 step."""
    c = CASES[name]
    nx, ny, nz = size or c["size"]
    n = nx * ny * nz
    if not c["nest"]:
        return n, n
    fine = n * c["nest"][0] * c["nest"][1] ** 2
    return n + fine, n + fine * c["nest"][1]


def estimate(a):
    """Rough seconds: 15 s (CPU) or 30 s plus 0.15 s a step (GPU) to start a run, and per cell
    update 3e-8 s on a CPU node, 3.2e-8 s on one GPU, times the case's cost factor."""
    total = 0.0
    for name in a.case:
        tot, upd = cells(name)
        for cfg in a.cfg:
            r, t = ranks_threads(a.arch, cfg)
            if a.arch == "gpu":
                one = 30 + 0.15 * a.steps + 3.2e-8 * upd * CASES[name]["cost"] * a.steps / r
            else:
                one = 15 + 3e-8 * upd * CASES[name]["cost"] * a.steps * max(1.0, 128 / (r * t))
            one += 2 * 65 * tot / 2e9
            runs = a.nexe * (a.repeats + a.extra_runs)
            total += one * runs + (a.nexe - 1) * 2 * 65 * tot / 1e9
    print(int(total / 60) + 1)


def one_run(cmd, out, env, cwd, place):
    os.makedirs(out, exist_ok=True)
    first = last = None
    steps = 0
    with open(os.path.join(out, "log"), "w") as log:
        log.write("# " + " ".join(cmd) + "\n")
        log.flush()
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env,
                             cwd=cwd, bufsize=0)
        buf = b""
        while True:
            chunk = p.stdout.read(65536)
            now = time.perf_counter()
            if not chunk:
                break
            log.write(chunk.decode(errors="replace"))
            buf += chunk
            *lines, buf = buf.split(b"\n")
            for line in lines:
                if line.startswith(b"Coarse STEP"):
                    if line.rstrip().endswith(b"starts ..."):
                        if steps == WARMUP and first is None:
                            first = now
                    elif b"ends." in line:
                        steps += 1
                        last = now
        rc = p.wait()
    res = {"rc": rc, "steps": steps, "place": place,
           "s_per_step": (last - first) / (steps - WARMUP) if first and steps > WARMUP else None}
    with open(os.path.join(out, "time.json"), "w") as f:
        json.dump(res, f)
    return res


def run(a):
    exes = [e.split("=", 1) for e in a.exe]
    ok = True
    work = os.path.abspath(a.work)
    size = tuple(a.size) if a.size else None
    boxes = [tuple(int(v) for v in b.split("x")) for b in a.boxes] if a.boxes else None
    for name in a.case:
        c = CASES[name]
        cwd = os.path.abspath(a.data) if c.get("data") else os.path.join(work, name)
        os.makedirs(os.path.join(work, name), exist_ok=True)
        for cfg in a.cfg:
            r, t = ranks_threads(a.arch, cfg)
            inp = os.path.join(work, name, f"{a.arch}_{cfg}.in")
            write_inputs(name, a.arch, cfg, a.steps, inp, size, boxes)
            env = dict(os.environ, OMP_NUM_THREADS=str(t))
            launch = a.launch.format(R=r, T=t, C=256 // r if r <= 256 else 1).split()
            plan = [(k, "", []) for k in
                    range(a.first_repeat, a.first_repeat + a.repeats)]
            if a.sync:
                plan.append((0, "_sync", ["tiny_profiler.device_synchronize_around_region=1"]))
            if a.nsys:
                plan.append((0, "_nsys", []))
            for k, tag, more in plan:
                order = exes if k % 2 else exes[::-1]
                for label, exe in order:
                    stem = f"{a.arch}_{cfg}_{label}" + (tag or f"_r{k}")
                    out = os.path.join(work, name, stem)
                    cmd = launch + [os.path.abspath(exe), inp, f"remora.plot_file={out}/plt"]
                    cmd += more + a.extra
                    if a.per_rank and tag != "_nsys":
                        cmd.append(f"tiny_profiler.per_rank_file={out}/per_rank.csv")
                    e = env
                    if tag == "_nsys":
                        if not any("plot_int" in x for x in c["extra"]):
                            cmd.append("remora.plot_int=-1")
                        e = dict(env, NSYS_OUT=out + "/profile")
                        if a.nsys_local:
                            cmd = a.nsys_local.format(OUT=out + "/profile").split() + cmd
                    os.makedirs(out, exist_ok=True)
                    res = one_run(cmd, out, e, cwd, [x[0] for x in exes].index(label))
                    sp = res["s_per_step"]
                    done = res["rc"] == 0 and res["steps"] == a.steps
                    ok = ok and done
                    print(f"{time.strftime('%T')} {name:12} {stem:26} "
                          + (f"{1e3 * sp:9.2f} ms/step" if sp else "no time")
                          + ("" if done else f"  FAILED: exit {res['rc']}, {res['steps']} steps"),
                          flush=True)
                    if tag == "_nsys":
                        gpu_counts(out, a.steps - WARMUP)
                    if k != 1:      # only the first repeat's plotfiles are compared
                        for p in glob.glob(out + "/plt*"):
                            shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
            if a.fcompare:
                compare(a, os.path.join(work, name), cfg, [e[0] for e in exes])
            for d in glob.glob(os.path.join(work, name, f"{a.arch}_{cfg}_*", "plt*")):
                if not a.keep and os.path.isdir(d):
                    shutil.rmtree(d)
    return 0 if ok else 1


def gpu_counts(out, nstep):
    """Per-step launches, synchronizations and copies of an Nsight Systems report, over the
    steps after the first ten (their NVTX range), or over the whole run of a binary without
    it. Written to gpu_counts.txt."""
    rep = out + "/profile.nsys-rep"
    if not os.path.exists(rep):
        print("         no Nsight Systems report")
        return
    subprocess.run(["nsys", "export", "--type", "sqlite", "--force-overwrite", "true", "--output",
                    out + "/profile.sqlite", rep], stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL)
    try:
        db = sqlite3.connect(out + "/profile.sqlite")
        q = lambda text, *v: db.execute(text, v).fetchall()
        tables = {t for t, in q("select name from sqlite_master where type='table'")}
        lo, hi, n = q("select min(e.start), max(e.end), count(*) from NVTX_EVENTS e left join "
                      "StringIds s on s.id = e.textId where coalesce(e.text, s.value) like "
                      "'%steps after the first%'")[0]
        if not n:
            lo, hi, nstep = 0, 1 << 62, nstep + WARMUP
        lines = [f"per step, over {nstep} steps" + ("" if n else " and start-up (no step range)")]
        rows = q("select s.value, count(*), sum(k.end - k.start) from CUPTI_ACTIVITY_KIND_KERNEL "
                 "k join StringIds s on s.id = k.demangledName where k.start between ? and ? "
                 "group by 1 order by 3 desc", lo, hi)
        lines.append(f"launches {sum(r[1] for r in rows) / nstep:.1f}, kernel time "
                     f"{sum(r[2] for r in rows) / nstep / 1e6:.3f} ms, wall "
                     f"{((hi - lo) / nstep / 1e6) if n else float('nan'):.3f} ms")
        for name, num, t in q("select s.value, count(*), sum(r.end - r.start) from "
                              "CUPTI_ACTIVITY_KIND_RUNTIME r join StringIds s on s.id = r.nameId "
                              "where r.start between ? and ? group by 1 order by 3 desc limit 14",
                              lo, hi):
            lines.append(f"api {name:44} {num / nstep:9.1f} calls {t / nstep / 1e6:9.3f} ms")
        kinds = {1: "host to device", 2: "device to host", 8: "device to device", 10: "peer"}
        if "CUPTI_ACTIVITY_KIND_MEMCPY" in tables:
            for kind, num, b in q("select copyKind, count(*), sum(bytes) from "
                                  "CUPTI_ACTIVITY_KIND_MEMCPY where start between ? and ? "
                                  "group by 1", lo, hi):
                lines.append(f"copy {kinds.get(kind, kind)}: {num / nstep:.1f} copies, "
                             f"{b / nstep / 1e6:.3f} MB")
        for name, num, t in rows[:20]:
            lines.append(f"kernel {num / nstep:7.1f} {t / nstep / 1e6:8.3f} ms  {name[:150]}")
    except sqlite3.Error as err:
        lines = [f"could not read the report: {err}"]
    with open(out + "/gpu_counts.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    print("         " + "\n         ".join(lines[:12]), flush=True)


def compare(a, case_dir, cfg, labels):
    def last(label):
        p = sorted(glob.glob(f"{case_dir}/{a.arch}_{cfg}_{label}_r1/plt*[0-9]"))
        return p[-1] if p else None
    for label in labels[1:]:
        ref, new = last(labels[0]), last(label)
        if not ref or not new:
            continue
        p = subprocess.run([a.fcompare, ref, new], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True)
        same = p.returncode == 0 and "AGREE" in p.stdout
        with open(f"{case_dir}/{a.arch}_{cfg}_{label}_fcompare.log", "w") as f:
            f.write(p.stdout)
        print(f"         {labels[0]} vs {label}: {'IDENTICAL' if same else 'DIFFER'}", flush=True)


ROW = re.compile(r"^(\S.*?)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)%\s*$")


def profile(log):
    """Exclusive seconds (rank mean) by routine in the table for the steps after the first ten,
    or in the main table of a binary without it; also whether it was the former."""
    main_t, region, cur = {}, {}, None
    where = main_t
    for line in open(log, errors="replace"):
        if line.startswith("BEGIN REGION"):
            where = region if "after the first" in line else {}
        elif line.startswith("END REGION"):
            where = {}
        elif "Excl. Min" in line and "NCalls" in line:
            cur = where
        elif "Incl. Min" in line:
            cur = None
        elif cur is not None:
            m = ROW.match(line)
            if m and not m.group(1).startswith("REG::"):
                cur.setdefault(m.group(1), (float(m.group(4)), int(m.group(2))))
    return (region, True) if region else (main_t, False)


def table(a):
    runs = {}
    for d in sorted(glob.glob(os.path.join(a.dir, "*", "*_r[0-9]*"))):
        tj = os.path.join(d, "time.json")
        m = re.match(r"(cpu|gpu)_(\w+?)_(\w+)_r(\d+)$", os.path.basename(d))
        if m and os.path.exists(tj):
            case = os.path.basename(os.path.dirname(d))
            runs.setdefault((m.group(1), m.group(2), case), {}).setdefault(m.group(3), []).append(
                (json.load(open(tj)), d))
    med = {}
    print(f"{'arch':4} {'cfg':6} {'case':12} {'label':8} {'n':>2} {'ms/step':>9} "
          f"{'range':>19} {'/first':>7} {'/base':>7} answers")
    for (arch, cfg, case), by in sorted(runs.items()):
        for v in by:
            ts = [1e3 * r["s_per_step"] for r, _ in by[v] if r["s_per_step"] and r["rc"] == 0]
            if ts:
                med[(arch, cfg, case, v)] = statistics.median(ts)
    for (arch, cfg, case), by in sorted(runs.items()):
        first = None
        for v in sorted(by, key=lambda v: by[v][0][0]["place"]):
            ts = [1e3 * r["s_per_step"] for r, _ in by[v] if r["s_per_step"] and r["rc"] == 0]
            if not ts:
                print(f"{arch:4} {cfg:6} {case:12} {v:8}  no complete run")
                continue
            t = med[(arch, cfg, case, v)]
            first = first or t
            b = med.get((arch, cfg, CASES.get(case, {}).get("base"), v))
            fl = os.path.join(a.dir, case, f"{arch}_{cfg}_{v}_fcompare.log")
            ans = "" if not os.path.exists(fl) else (
                "identical" if "AGREE" in open(fl).read() else "differ")
            print(f"{arch:4} {cfg:6} {case:12} {v:8} {len(ts):2} {t:9.2f} "
                  f"{min(ts):9.2f}-{max(ts):9.2f} {t / first:7.3f} "
                  f"{(f'{t / b:7.3f}' if b else '      -')} {ans}")
    if not a.top:
        return
    for (arch, cfg, case), by in sorted(runs.items()):
        for v, rs in by.items():
            sync = os.path.join(a.dir, case, f"{arch}_{cfg}_{v}_sync", "log")
            log = sync if os.path.exists(sync) else os.path.join(rs[0][1], "log")
            prof, warm = profile(log)
            prof = {k: t for k, t in prof.items() if "Plot" not in k and "VisMF" not in k}
            total = sum(t for t, _ in prof.values())
            if not total:
                continue
            print(f"\n{arch} {cfg} {case} {v}: exclusive shares"
                  + (", steps after the first ten" if warm else ", whole run")
                  + (", synchronized timers" if log == sync else ""))
            for k, (t, n) in sorted(prof.items(), key=lambda kv: -kv[1][0])[:a.top]:
                print(f"  {100 * t / total:5.1f} %  {n:9d}  {k}")
            if a.csv:
                with open(a.csv, "a") as f:
                    w = csv.writer(f)
                    for k, (t, n) in prof.items():
                        w.writerow([arch, cfg, case, v, k, n, t, t / total])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    sub.add_parser("list")
    for cmd in ("run", "estimate"):
        p = sub.add_parser(cmd)
        p.add_argument("--case", nargs="+", required=True, choices=sorted(CASES))
        p.add_argument("--arch", choices=["cpu", "gpu"], required=True)
        p.add_argument("--cfg", nargs="+", required=True)
        p.add_argument("--steps", type=int, default=60)
        p.add_argument("--repeats", type=int, default=3)
        if cmd == "estimate":
            p.add_argument("--nexe", type=int, default=1)
            p.add_argument("--extra-runs", type=int, default=0)
            continue
        p.add_argument("--work", required=True)
        p.add_argument("--exe", nargs="+", required=True, metavar="LABEL=PATH")
        p.add_argument("--launch", default="mpirun -n {R}", help="{R} ranks, {C} CPUs a rank")
        p.add_argument("--size", nargs=3, type=int, metavar=("NX", "NY", "NZ"))
        p.add_argument("--boxes", nargs="+", metavar="NXxNY", help="box size, one per level")
        p.add_argument("--data", default=".", help="directory of the jet_*.nc files")
        p.add_argument("--first-repeat", type=int, default=1,
                       help="number of the first repeat, to add repeats to earlier ones")
        p.add_argument("--sync", action="store_true", help="one more run, synchronized timers")
        p.add_argument("--nsys", action="store_true", help="one more run with NSYS_OUT set")
        p.add_argument("--nsys-local", default="", help="profiler command, {OUT} its output")
        p.add_argument("--per-rank", action="store_true", help="tiny_profiler.per_rank_file")
        p.add_argument("--fcompare")
        p.add_argument("--keep", action="store_true", help="keep the first repeat's plotfiles")
        p.add_argument("--extra", nargs="*", default=[], help="more inputs, name=value")
    p = sub.add_parser("table")
    p.add_argument("dir")
    p.add_argument("--top", type=int, default=0, help="also the costliest routines")
    p.add_argument("--csv", help="append every routine's share to this file")
    a = ap.parse_args()
    if a.cmd == "list":
        for k, c in CASES.items():
            print(f"{k:13} {'x'.join(map(str, c['size'])):13} {c['what']}"
                  + (f" (compare with {c['base']})" if c["base"] else ""))
        return 0
    if a.cmd is None:
        ap.error("give a command: list, run, estimate or table")
    return {"run": run, "estimate": estimate, "table": table}[a.cmd](a) or 0


if __name__ == "__main__":
    sys.exit(main())
