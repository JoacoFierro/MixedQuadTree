#!/usr/bin/env python3
"""Persistent homology of the Tusqh volume-fraction filtration (paper Fig. 1d).

Input: NAME_vf.txt written by `mesher_roi -T -U ...` (one line per cell of the
uniform grid: xmin ymin xmax ymax vf). The mesh at threshold t is the union of
the closed cells with vf >= t, so lowering t from 1 to 0 is a filtration.

  * H0 (components): union-find over cells, joined when they share at least a
    vertex (closed cells: a pinch connects, as in the paper and in
    tusqh_paper_comparison.py). Elder rule; the oldest component never dies.
  * H1 (holes): by Alexander duality, the holes of the mesh are the bounded
    4-connected components of its complement (cells with vf < t). Processing
    cells by increasing vf grows the complement; a virtual "outside" node is
    the oldest component. A hole lives for t in (birth, death] = (vf of its
    first complement cell, vf at which it merges with an older component).

Each pair is reported as the threshold interval in which the feature exists.
B1 is cross-checked against B1 = B0 - (V - E + F) at sample thresholds.

usage: tusqh_persistence.py NAME_vf.txt [--out PREFIX] [--min-persistence 0]
           [--marks 0.5 0.15 0.01] [--title TEXT]
writes PREFIX_betti.csv, PREFIX_pairs.csv, PREFIX.svg
"""
import argparse
import csv
import sys
from collections import defaultdict


def read_cells(path):
    cells = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            x0, y0, x1, y1, vf = map(float, line.split())
            cells.append((x0, y0, x1, y1, vf))
    if not cells:
        raise SystemExit("no cells in " + path)
    h = min(c[2] - c[0] for c in cells)
    gx0 = min(c[0] for c in cells)
    gy0 = min(c[1] for c in cells)
    grid = {}
    for x0, y0, x1, y1, vf in cells:
        if abs((x1 - x0) - h) > 1e-6 * h or abs((y1 - y0) - h) > 1e-6 * h:
            raise SystemExit("cells are not a uniform grid (use -U)")
        grid[(round((x0 - gx0) / h), round((y0 - gy0) / h))] = vf
    return grid, h


class UF:
    def __init__(self):
        self.p, self.birth = {}, {}

    def add(self, k, b):
        self.p[k] = k
        self.birth[k] = b

    def find(self, k):
        while self.p[k] != k:
            self.p[k] = self.p[self.p[k]]
            k = self.p[k]
        return k


N8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
N4 = [(-1, 0), (1, 0), (0, -1), (0, 1)]


def h0_pairs(grid):
    """(birth, death) thresholds, birth > death; the eldest dies at -inf."""
    uf, pairs = UF(), []
    for k in sorted(grid, key=lambda k: -grid[k]):
        v = grid[k]
        uf.add(k, v)
        for dx, dy in N8:
            n = (k[0] + dx, k[1] + dy)
            if n not in uf.p:
                continue
            a, b = uf.find(k), uf.find(n)
            if a == b:
                continue
            # the younger component (lower birth threshold) dies at v
            if uf.birth[a] > uf.birth[b] or (uf.birth[a] == uf.birth[b] and a < b):
                a, b = b, a
            if uf.birth[a] > v:
                pairs.append((uf.birth[a], v))
            uf.p[a] = b
    roots = {uf.find(k) for k in uf.p}
    pairs += [(uf.birth[r], float("-inf")) for r in roots]
    return pairs


def h1_pairs(grid):
    """Holes as (birth, death) thresholds, birth > death: the hole exists for
    death < t <= birth... expressed like H0: present while t in (death, birth]."""
    OUT = "out"
    uf, pairs = UF(), []
    uf.add(OUT, float("-inf"))      # oldest complement component
    for k in sorted(grid, key=lambda k: grid[k]):
        v = grid[k]
        uf.add(k, v)
        for dx, dy in N4:
            n = (k[0] + dx, k[1] + dy)
            if n not in grid:
                n = OUT
            elif n not in uf.p:
                continue
            a, b = uf.find(k), uf.find(n)
            if a == b:
                continue
            # complement grows with t: the younger has the larger birth
            if uf.birth[a] < uf.birth[b] or (uf.birth[a] == uf.birth[b] and str(a) < str(b)):
                a, b = b, a
            if uf.birth[a] < v:
                # hole present in the mesh for t in (birth_a, v]
                pairs.append((v, uf.birth[a]))
            uf.p[a] = b
    return pairs


def betti_at(pairs, t):
    return sum(1 for b, d in pairs if d < t <= b)


def chi_betti(grid, t):
    """B0, B1 from union-find on vertices and Euler characteristic."""
    on = [k for k, v in grid.items() if v >= t]
    V, E = set(), set()
    parent = {}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i, j in on:
        c = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
        for p in c:
            if p not in parent:
                parent[p] = p
            V.add(p)
        for a in range(4):
            p, q = c[a], c[(a + 1) % 4]
            E.add((min(p, q), max(p, q)))
            parent[find(p)] = find(q)
    b0 = len({find(p) for p in V})
    return b0, b0 - (len(V) - len(E) + len(on))


def svg_plot(path, title, curve, pairs0, pairs1, marks, minp):
    W, H, pad = 980, 420, 55
    pw = (W - 3 * pad) // 2
    ph = H - 2 * pad - 20
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
           'font-family="sans-serif" font-size="12">' % (W, H),
           '<rect width="100%" height="100%" fill="white"/>',
           '<text x="%d" y="22" font-size="15" text-anchor="middle">%s</text>' % (W // 2, title)]
    c0, c1 = "#2b6cb0", "#c05621"

    # left: Betti curves (x = threshold, 1 -> 0 left to right, like lowering t)
    ox, oy = pad, pad + 10
    ymax = max(max(r[1] for r in curve), max(r[2] for r in curve), 1)

    def X(t):
        return ox + (1 - t) * pw

    def Y(v):
        return oy + ph - v / ymax * ph

    out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#999"/>'
               % (ox, oy, pw, ph))
    for t in (1, 0.75, 0.5, 0.25, 0):
        out.append('<text x="%.1f" y="%d" text-anchor="middle">%g</text>' % (X(t), oy + ph + 16, t))
    out.append('<text x="%d" y="%d" text-anchor="middle">volume-fraction threshold t</text>'
               % (ox + pw // 2, oy + ph + 34))
    step = max(1, round(ymax / 5))
    for v in range(0, int(ymax) + 1, step):
        out.append('<text x="%d" y="%.1f" text-anchor="end">%d</text>' % (ox - 5, Y(v) + 4, v))
    for t in marks:
        out.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="#bbb" stroke-dasharray="4 3"/>'
                   % (X(t), oy, X(t), oy + ph))
    for idx, col, lab in ((1, c0, "B0"), (2, c1, "B1")):
        pts = []
        for k, r in enumerate(curve):
            t = r[0]
            if k:
                pts.append("%.1f,%.1f" % (X(t), Y(curve[k - 1][idx])))
            pts.append("%.1f,%.1f" % (X(t), Y(r[idx])))
        out.append('<polyline fill="none" stroke="%s" stroke-width="1.6" points="%s"/>'
                   % (col, " ".join(pts)))
        out.append('<text x="%d" y="%d" fill="%s" font-weight="bold">%s</text>'
                   % (ox + 8, oy + 18 * idx, col, lab))

    # right: persistence diagram in 1 - t (paper's parameter), birth vs death
    ox2 = 2 * pad + pw
    s = min(pw, ph)

    def P(u, v):
        return ox2 + u * s, oy + s - v * s

    out.append('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#999"/>'
               % (ox2, oy, s, s))
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#999"/>'
               % (*P(0, 0), *P(1, 1)))
    out.append('<text x="%d" y="%d" text-anchor="middle">birth (1 - t)</text>'
               % (ox2 + s // 2, oy + s + 34))
    out.append('<text x="%d" y="%d" text-anchor="middle" transform="rotate(-90 %d %d)">death (1 - t)</text>'
               % (ox2 - 30, oy + s // 2, ox2 - 30, oy + s // 2))
    for u in (0, 0.5, 1):
        out.append('<text x="%.1f" y="%d" text-anchor="middle">%g</text>' % (P(u, 0)[0], oy + s + 16, u))
        out.append('<text x="%d" y="%.1f" text-anchor="end">%g</text>' % (ox2 - 5, P(0, u)[1] + 4, u))
    for prs, col in ((pairs0, c0), (pairs1, c1)):
        for b, d in prs:
            bb = min(max(1 - b, 0), 1)
            dd = 1.0 if d == float("-inf") else min(max(1 - d, 0), 1)
            if dd - bb < minp:
                continue
            x, y = P(bb, dd)
            out.append('<circle cx="%.1f" cy="%.1f" r="3.2" fill="%s" fill-opacity="0.75"/>' % (x, y, col))
    out.append('<text x="%d" y="%d" fill="%s">H0</text><text x="%d" y="%d" fill="%s">H1</text>'
               % (ox2 + s + 10, oy + 14, c0, ox2 + s + 10, oy + 30, c1))
    out.append("</svg>")
    with open(path, "w") as f:
        f.write("\n".join(out))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vf")
    ap.add_argument("--out", help="output prefix (default: vf file without _vf.txt)")
    ap.add_argument("--min-persistence", type=float, default=0.0,
                    help="hide diagram points closer than this to the diagonal")
    ap.add_argument("--marks", nargs="+", type=float, default=[0.5, 0.15, 0.01])
    ap.add_argument("--title", default="")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    out = a.out or a.vf.replace("_vf.txt", "")

    grid, h = read_cells(a.vf)
    p0, p1 = h0_pairs(grid), h1_pairs(grid)

    # Betti curve at every distinct threshold in (0, 1]
    ts = sorted({min(max(v, 0.0), 1.0) for v in grid.values()} | {1.0} | set(a.marks), reverse=True)
    ts = [t for t in ts if t > 0] or [1.0]
    curve = [(t, betti_at(p0, t), betti_at(p1, t)) for t in ts]

    # cross-check against the Euler characteristic
    for t in a.marks:
        b0, b1 = chi_betti(grid, t)
        if (b0, b1) != (betti_at(p0, t), betti_at(p1, t)):
            raise SystemExit("persistence/Euler mismatch at t=%g: %s vs %s"
                             % (t, (b0, b1), (betti_at(p0, t), betti_at(p1, t))))

    with open(out + "_betti.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["threshold", "B0", "B1"])
        w.writerows(curve)
    with open(out + "_pairs.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["dim", "born_at_t", "dies_at_t", "persistence"])
        for dim, prs in ((0, p0), (1, p1)):
            for b, d in sorted(prs, key=lambda x: x[1] - x[0]):
                w.writerow([dim, "%.6g" % b, "-inf" if d == float("-inf") else "%.6g" % d,
                            "inf" if d == float("-inf") else "%.6g" % (b - d)])
    title = a.title or "%s (%d cells, h=%.4g)" % (a.vf, len(grid), h)
    svg_plot(out + ".svg", title, curve, p0, p1, a.marks, a.min_persistence)
    if not a.quiet:
        print("cells=%d h=%.5g" % (len(grid), h))
        for t in a.marks:
            print("  t=%-5g B0=%d B1=%d" % (t, betti_at(p0, t), betti_at(p1, t)))
        print("wrote %s_betti.csv %s_pairs.csv %s.svg" % (out, out, out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
