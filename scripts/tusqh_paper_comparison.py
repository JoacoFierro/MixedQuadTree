#!/usr/bin/env python3
"""Reproduce the Tusqh paper's Fig. 7 experiment with this mesher.

For every input, grid level and volume-fraction threshold, run

    mesher_roi -p INPUT -T -U -V THRESHOLD -a LEVEL -v

(uniform background grid, generalized winding numbers, cells kept when
their volume fraction >= threshold, no anti-aliasing: like Fig. 7) and
compute the Betti numbers of the resulting cubical complex.

B0/B1 are exact: with -U the grid has no hanging nodes, so the closed
cells form a cell complex and B1 = B0 - (V - E + F). Cells meeting only at
a vertex are connected (that is a "pinch", reported separately), as in the
paper's homology.

usage: tusqh_paper_comparison.py --mesher build/mesher_roi --out DIR
           [--inputs data/a.poly ...] [--levels 4 5 6]
           [--thresholds 0.5 0.15 0.01]
"""
import argparse
import csv
import os
import subprocess
import sys
import time
from collections import defaultdict


def read_vtk_cells(path):
    """Points and polygon cells of a legacy ASCII VTK unstructured grid."""
    with open(path) as f:
        tok = f.read().split()
    i = tok.index("POINTS")
    n = int(tok[i + 1])
    vals = [float(v) for v in tok[i + 3:i + 3 + 3 * n]]
    pts = [(vals[3 * k], vals[3 * k + 1]) for k in range(n)]
    j = tok.index("CELLS")
    nc = int(tok[j + 1])
    cells, p = [], j + 3
    for _ in range(nc):
        m = int(tok[p])
        cells.append([int(t) for t in tok[p + 1:p + 1 + m]])
        p += 1 + m
    return pts, cells


def betti(pts, cells):
    key = {}
    rep = [key.setdefault((round(x, 9), round(y, 9)), len(key)) for x, y in pts]
    cells = [[rep[v] for v in c] for c in cells]
    # Quadtree meshes have hanging nodes: a vertex of a small cell may lie
    # in the middle of a side of a big neighbour. Split every cell side at
    # the vertices lying on it, so that V - E + F counts the true complex.
    verts = {v for c in cells for v in c}
    coord = {}
    for i, (x, y) in enumerate(pts):
        coord.setdefault(rep[i], (round(x, 9), round(y, 9)))
    on_x, on_y = defaultdict(list), defaultdict(list)   # vertical / horizontal lines
    for v in verts:
        x, y = coord[v]
        on_x[x].append((y, v))
        on_y[y].append((x, v))
    for d in (on_x, on_y):
        for k in d:
            d[k].sort()
    from bisect import bisect_left, bisect_right
    edges = set()
    for c in cells:
        for k in range(len(c)):
            a, b = c[k], c[(k + 1) % len(c)]
            (xa, ya), (xb, yb) = coord[a], coord[b]
            if xa == xb:
                line, lo, hi = on_x[xa], min(ya, yb), max(ya, yb)
            elif ya == yb:
                line, lo, hi = on_y[ya], min(xa, xb), max(xa, xb)
            else:
                edges.add((min(a, b), max(a, b)))
                continue
            chain = [v for _, v in line[bisect_left(line, (lo, -1)):bisect_right(line, (hi, len(pts) + 1))]]
            for p, q in zip(chain, chain[1:]):
                edges.add((min(p, q), max(p, q)))
    parent = {v: v for v in verts}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a, b in edges:
        parent[find(a)] = find(b)
    b0 = len({find(v) for v in verts})
    chi = len(verts) - len(edges) + len(cells)
    # pinch vertices: incident cells not connected through shared edges
    inc = defaultdict(list)
    for ci, c in enumerate(cells):
        for v in c:
            inc[v].append(ci)
    pinches = 0
    for v, cs in inc.items():
        if len(cs) < 2:
            continue
        sets = [{(min(c[k], c[(k + 1) % 4]), max(c[k], c[(k + 1) % 4]))
                 for k in range(len(c))} for c in (cells[x] for x in cs)]
        groups = list(range(len(cs)))

        def g(a):
            while groups[a] != a:
                a = groups[a]
            return a

        for x in range(len(cs)):
            for y in range(x + 1, len(cs)):
                if sets[x] & sets[y]:
                    groups[g(x)] = g(y)
        if len({g(x) for x in range(len(cs))}) > 1:
            pinches += 1
    return b0, b0 - chi, pinches, len(cells)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mesher", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--inputs", nargs="+",
                    default=["data/chesapeake_dirty.poly", "data/Chesapeake-bay.poly"])
    ap.add_argument("--levels", nargs="+", type=int, default=[4, 5, 6])
    ap.add_argument("--thresholds", nargs="+", type=float, default=[0.5, 0.15, 0.01])
    ap.add_argument("--extra", default="", help="extra mesher arguments")
    a = ap.parse_args()

    mesher = os.path.abspath(a.mesher)
    os.makedirs(os.path.join(a.out, "output"), exist_ok=True)
    rows = []
    for inp in a.inputs:
        inp_abs = os.path.abspath(inp)
        stem = os.path.splitext(os.path.basename(inp))[0]
        for lvl in a.levels:
            for t in a.thresholds:
                name = "%s_L%d_t%g" % (stem, lvl, t)
                cmd = [mesher, "-p", inp_abs, "-u", name, "-T", "-U", "-V", str(t),
                       "-a", str(lvl), "-v"] + a.extra.split()
                t0 = time.time()
                with open(os.path.join(a.out, name + ".log"), "w") as log:
                    rc = subprocess.call(cmd, cwd=a.out, stdout=log, stderr=subprocess.STDOUT)
                secs = time.time() - t0
                vtk = os.path.join(a.out, name + ".vtk")
                if rc != 0 or not os.path.exists(vtk):
                    row = dict(input=stem, level=lvl, threshold=t, cells=0, B0="", B1="",
                               pinches="", seconds="%.1f" % secs, status="exit %d" % rc)
                else:
                    b0, b1, pin, nc = betti(*read_vtk_cells(vtk))
                    row = dict(input=stem, level=lvl, threshold=t, cells=nc, B0=b0, B1=b1,
                               pinches=pin, seconds="%.1f" % secs, status="ok")
                rows.append(row)
                print("%-22s L%d t=%-5g cells=%-6s B0=%-4s B1=%-4s pinches=%-4s %6ss %s"
                      % (stem, lvl, t, row["cells"], row["B0"], row["B1"], row["pinches"],
                         row["seconds"], row["status"]), flush=True)

    with open(os.path.join(a.out, "betti.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("\nwrote", os.path.join(a.out, "betti.csv"))


if __name__ == "__main__":
    sys.exit(main())
