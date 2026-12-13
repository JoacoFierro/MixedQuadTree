#!/usr/bin/env python3
"""Compare the adaptive Tusqh quadtree against the paper's uniform grid.

For every input, level L and volume-fraction threshold t, run the mesher
twice with the same root grid and the same finest cell size:

    uniform:   mesher_roi -p INPUT -T -U -V t -a L [extra]
    adaptive:  mesher_roi -p INPUT -T    -V t -a L [extra] [adaptive-extra]

and report, for each: number of cells, B0/B1 (exact, hanging nodes
included; see tusqh_paper_comparison.betti) and run time. The kept regions
are also compared cell by cell on the finest lattice: `diff_area` is the
area of the symmetric difference, as a fraction of the uniform region.

usage: tusqh_adaptive_vs_uniform.py --mesher build/mesher_roi --out DIR
           [--inputs data/a.poly ...] [--levels 5 6 7]
           [--thresholds 0.5 0.15 0.01] [--extra "-n 6"]
           [--adaptive-extra "-E"] [--tag NAME]
           [--jobs 4]
writes DIR/adaptive_vs_uniform.csv and the .vtk meshes
"""
import argparse
import csv
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tusqh_paper_comparison import betti, read_vtk_cells  # noqa: E402


def run(mesher, inp, lvl, t, mode, extra, aextra, tag, out):
    stem = os.path.splitext(os.path.basename(inp))[0]
    name = "%s%s_L%d_t%g_%s" % (stem, tag, lvl, t, mode)
    cmd = [mesher, "-p", os.path.abspath(inp), "-u", name, "-T", "-V", str(t),
           "-a", str(lvl), "-v"] + (["-U"] if mode == "uniform" else aextra) + extra
    t0 = time.time()
    with open(os.path.join(out, name + ".log"), "w") as log:
        rc = subprocess.call(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT)
    secs = time.time() - t0
    vtk = os.path.join(out, name + ".vtk")
    if rc != 0 or not os.path.exists(vtk):
        return None
    pts, cells = read_vtk_cells(vtk)
    b0, b1, _, nc = betti(pts, cells)
    return dict(pts=pts, cells=cells, B0=b0, B1=b1, n=nc, secs=secs)


def lattice(m, h, ox, oy):
    """Finest-lattice cells covered by the mesh cells."""
    s = set()
    for c in m["cells"]:
        xs = [m["pts"][v][0] for v in c]
        ys = [m["pts"][v][1] for v in c]
        i0, i1 = round((min(xs) - ox) / h), round((max(xs) - ox) / h)
        j0, j1 = round((min(ys) - oy) / h), round((max(ys) - oy) / h)
        for i in range(i0, i1):
            for j in range(j0, j1):
                s.add((i, j))
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mesher", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", nargs="+",
                    default=["data/chesapeake_dirty.poly", "data/Chesapeake-bay.poly"])
    ap.add_argument("--levels", nargs="+", type=int, default=[5, 6, 7])
    ap.add_argument("--thresholds", nargs="+", type=float, default=[0.5, 0.15, 0.01])
    ap.add_argument("--extra", default="", help="extra mesher arguments for both runs")
    ap.add_argument("--adaptive-extra", default="",
                    help="mesher arguments for the adaptive run only (e.g. -E)")
    ap.add_argument("--tag", default="", help="suffix for output names")
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    mesher = os.path.abspath(a.mesher)
    extra = a.extra.split()

    jobs = [(inp, lvl, t, mode) for inp in a.inputs for lvl in a.levels
            for t in a.thresholds for mode in ("uniform", "adaptive")]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: run(mesher, *j, extra, a.adaptive_extra.split(), a.tag, a.out), jobs))
    got = {j: r for j, r in zip(jobs, res)}

    rows = []
    for inp in a.inputs:
        stem = os.path.splitext(os.path.basename(inp))[0]
        for lvl in a.levels:
            for t in a.thresholds:
                u, d = got[(inp, lvl, t, "uniform")], got[(inp, lvl, t, "adaptive")]
                row = dict(input=stem + a.tag, level=lvl, threshold=t)
                if u is None or d is None:
                    row["status"] = "failed"
                    rows.append(row)
                    print("%s L%d t=%g FAILED" % (stem, lvl, t))
                    continue
                # finest cell size and lattice origin from the uniform mesh
                p = u["pts"]
                c0 = u["cells"][0]
                h = max(p[v][0] for v in c0) - min(p[v][0] for v in c0)
                ox, oy = p[c0[0]]
                lu, ld = lattice(u, h, ox, oy), lattice(d, h, ox, oy)
                row.update(uniform_cells=u["n"], adaptive_cells=d["n"],
                           cell_ratio="%.3f" % (d["n"] / u["n"]),
                           uniform_B="%d/%d" % (u["B0"], u["B1"]),
                           adaptive_B="%d/%d" % (d["B0"], d["B1"]),
                           same_topology="yes" if (u["B0"], u["B1"]) == (d["B0"], d["B1"]) else "no",
                           diff_area="%.4f" % (len(lu ^ ld) / max(1, len(lu))),
                           only_uniform=len(lu - ld), only_adaptive=len(ld - lu),
                           uniform_s="%.1f" % u["secs"], adaptive_s="%.1f" % d["secs"],
                           status="ok")
                rows.append(row)
                print("%-18s L%d t=%-5g cells %6d -> %-6d (%5s)  B %-6s vs %-6s  "
                      "diff_area %s  time %6ss -> %ss"
                      % (stem + a.tag, lvl, t, u["n"], d["n"], row["cell_ratio"],
                         row["uniform_B"], row["adaptive_B"], row["diff_area"],
                         row["uniform_s"], row["adaptive_s"]), flush=True)

    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    path = os.path.join(a.out, "adaptive_vs_uniform%s.csv" % a.tag)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print("\nwrote", path)


if __name__ == "__main__":
    sys.exit(main())
