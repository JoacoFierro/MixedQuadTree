#!/usr/bin/env python3
"""Sweep the background-grid resolution and compare with the Tusqh paper.

For every input and every n in --cells, run

    mesher_roi -p INPUT -T -U -G n -a 0 -V 0.5 -n s

(uniform grid with n cells across the shorter side, s x s volume-fraction
samples per cell), then compute the full
volume-fraction persistence with tusqh_persistence.py. One mesher run gives
the Betti numbers at every threshold, so the sweep is cheap.

The paper (Fig. 7, Chesapeake Bay) reports B0/B1 = 4/2, 1/7, 1/12 at
thresholds 50%, 15%, 1%. (Its 12.5% single-component remark is about The
Bronco Buster, not Chesapeake; 12.5% is still reported for reference.)
Each resolution gets a distance sum |B0-B0*| + |B1-B1*| over those targets.

usage: tusqh_resolution_sweep.py --mesher build/mesher_roi --out DIR
           [--inputs data/a.poly ...] [--cells 16 17 ... ] [--samples 4 ...]
           [--jobs 6]
writes DIR/sweep.csv and DIR/<input>_G<n>[_s<s>]{_vf.txt,_betti.csv,.svg}
(the _s<s> suffix is omitted for the default s=4)
"""
import argparse
import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tusqh_persistence as tp  # noqa: E402

PAPER = {0.5: (4, 2), 0.15: (1, 7), 0.01: (1, 12)}


def run(mesher, inp, n, out, s=4):
    stem = os.path.splitext(os.path.basename(inp))[0]
    name = "%s_G%d" % (stem, n) + ("" if s == 4 else "_s%d" % s)
    vf = os.path.join(out, name + "_vf.txt")
    if not os.path.exists(vf):
        with open(os.path.join(out, name + ".log"), "w") as log:
            rc = subprocess.call([mesher, "-p", os.path.abspath(inp), "-u", name, "-T", "-U",
                                  "-G", str(n), "-a", "0", "-V", "0.5", "-n", str(s)],
                                 cwd=out, stdout=log, stderr=subprocess.STDOUT)
        if rc != 0 or not os.path.exists(vf):
            return stem, n, s, None
    grid, h = tp.read_cells(vf)
    p0, p1 = tp.h0_pairs(grid), tp.h1_pairs(grid)
    marks = sorted(set(PAPER) | {0.125}, reverse=True)
    ts = sorted({min(max(v, 0.0), 1.0) for v in grid.values()} | {1.0} | set(marks), reverse=True)
    curve = [(t, tp.betti_at(p0, t), tp.betti_at(p1, t)) for t in ts if t > 0]
    prefix = os.path.join(out, name)
    with open(prefix + "_betti.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["threshold", "B0", "B1"])
        w.writerows(curve)
    tp.svg_plot(prefix + ".svg", "%s, %d cells across (h=%.3g), %dx%d samples" % (stem, n, h, s, s),
                curve, p0, p1, sorted(PAPER), 0.0)
    res = {t: (tp.betti_at(p0, t), tp.betti_at(p1, t)) for t in marks}
    # largest threshold with a single component
    one = max((t for t, b0, _ in curve if b0 == 1), default=None)
    return stem, n, s, dict(h=h, cells=len(grid), res=res, single_from=one)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mesher", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", nargs="+",
                    default=["data/chesapeake_dirty.poly", "data/Chesapeake-bay.poly"])
    ap.add_argument("--cells", nargs="+", type=int, default=list(range(12, 101)))
    ap.add_argument("--samples", nargs="+", type=int, default=[4],
                    help="s x s volume-fraction samples per cell (mesher -n)")
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    mesher = os.path.abspath(a.mesher)

    jobs = [(inp, n, s) for inp in a.inputs for s in a.samples for n in a.cells]
    with ThreadPoolExecutor(a.jobs) as ex:
        results = list(ex.map(lambda j: run(mesher, j[0], j[1], a.out, j[2]), jobs))

    rows = []
    for stem, n, s, r in sorted(results, key=lambda x: (x[0], x[2], x[1])):
        if r is None:
            rows.append(dict(input=stem, n=n, samples=s, status="failed"))
            print("%-20s n=%-4d s=%d FAILED" % (stem, n, s))
            continue
        dist = sum(abs(r["res"][t][0] - b0) + abs(r["res"][t][1] - b1)
                   for t, (b0, b1) in PAPER.items())
        row = dict(input=stem, n=n, samples=s, h="%.4g" % r["h"], cells=r["cells"])
        for t in sorted(r["res"], reverse=True):
            row["t%g" % t] = "%d/%d" % r["res"][t]
        row["single_component_from_t"] = "%.3g" % r["single_from"] if r["single_from"] else ""
        row["distance"] = dist
        row["status"] = "ok"
        rows.append(row)
        print("%-20s n=%-4d s=%d h=%-7.4g %s  1comp<=%-6s dist=%d"
              % (stem, n, s, r["h"], "  ".join("t%g=%s" % (t, row["t%g" % t])
                                            for t in sorted(r["res"], reverse=True)),
                 row["single_component_from_t"], dist))

    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(a.out, "sweep.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print("\nwrote", os.path.join(a.out, "sweep.csv"))


if __name__ == "__main__":
    sys.exit(main())
