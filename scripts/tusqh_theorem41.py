#!/usr/bin/env python3
"""Numerical check of Tusqh Theorem 4.1 (Sec. 4.2; proof in arXiv 2502.10609).

Two material half-planes separated by an empty gap of width L, inside a
square frame, are rasterized on a grid of cell size l with the volume-
fraction threshold t (default 0.5). For every L the gap is placed at several
angles and offsets; the gap is "open" if the kept material forms 2
components and "closed" if it forms 1. Topological rasterization = for that
L the outcome depends on the placement. The theorem says it may happen only
    plain volume fraction:   l(sqrt2-1) < L <= l
    subgrid sampling:        l(sqrt2-1) < L <  l sqrt2/2
    orientation (unfixable): l(sqrt2-1) < L <  l/2

Connectivity rules (columns B0_<rule>):
  8        kept cells touching at a vertex (pinch) are connected.
  4        pinches separate.
  pinch    pinches connect iff the vertex sub-cell VF >= t (paper's 2D
           pinch templates); face neighbours always connect.
  subgrid  face neighbours connect iff the edge sub-cell VF >= t, pinches iff
           the vertex sub-cell VF >= t (the appendix's argument: cells shifted
           by l/2 decide).
  J        (mesher --subgrid) components of the final -J -P MODE mesh
           (Jpinchfree = 1 if no pinch is left in it).
Sub-cell VFs use a fictitious cell of side l centred on the vertex / edge.

Volume fractions come from exact polygon clipping (--mode exact) or from the
mesher (--mode mesher: -T -U -G n -a 0 -V t -n s [-J -K s -F t -P 1]).

usage: tusqh_theorem41.py --out DIR [--mode exact|mesher] [--subgrid] ...
       tusqh_theorem41.py plot OUT.svg RUNS.csv[@rule,..] LABEL [...]
"""
import argparse, math, os, subprocess, sys, csv
from concurrent.futures import ThreadPoolExecutor

W = 10.0   # frame side
SQ2 = math.sqrt(2)
RANGES = {"plain": (SQ2 - 1, 1.0, True), "subgrid": (SQ2 - 1, SQ2 / 2, False),
          "orientation": (SQ2 - 1, 0.5, False)}


def clip(poly, a, b, c):
    """Keep the part of poly with a*x + b*y <= c."""
    out = []
    for i in range(len(poly)):
        p, q = poly[i], poly[(i + 1) % len(poly)]
        fp, fq = a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            s = fp / (fp - fq)
            out.append((p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])))
    return out


def area(poly):
    return 0.5 * abs(sum(poly[i][0] * poly[(i + 1) % len(poly)][1] -
                         poly[(i + 1) % len(poly)][0] * poly[i][1]
                         for i in range(len(poly)))) if len(poly) >= 3 else 0.0


def pieces(L, theta, off, ell):
    """The two material polygons: frame minus the gap. The gap's centre line
    passes through the frame centre shifted by off*ell along its normal."""
    nx, ny = -math.sin(theta), math.cos(theta)
    c = nx * W / 2 + ny * W / 2 + off * ell
    sq = [(0, 0), (W, 0), (W, W), (0, W)]
    A = clip(sq, nx, ny, c - L / 2)          # n.p <= c - L/2
    B = clip(sq, -nx, -ny, -(c + L / 2))     # n.p >= c + L/2
    return A, B


def frac(polys, x0, y0, ell):
    a = 0.0
    for P in polys:
        cp = clip(P, 1, 0, x0 + ell)
        cp = clip(cp, -1, 0, -x0)
        cp = clip(cp, 0, 1, y0 + ell)
        cp = clip(cp, 0, -1, -y0)
        a += area(cp)
    return a / ell ** 2


def exact_vf(L, theta, off, n):
    """Cell, vertex and edge volume fractions on an n x n grid over the frame.
    Vertex (i,j) is the corner (i*l, j*l); edge ('h',i,j) joins vertices
    (i,j)-(i+1,j), edge ('v',i,j) joins (i,j)-(i,j+1)."""
    ell = W / n
    polys = pieces(L, theta, off, ell)
    cell = {(i, j): frac(polys, i * ell, j * ell, ell) for i in range(n) for j in range(n)}
    vert = {(i, j): frac(polys, (i - .5) * ell, (j - .5) * ell, ell)
            for i in range(1, n) for j in range(1, n)}
    edge = {}
    for i in range(n):
        for j in range(1, n):
            edge[("h", i, j)] = frac(polys, i * ell, (j - .5) * ell, ell)
    for i in range(1, n):
        for j in range(n):
            edge[("v", i, j)] = frac(polys, (i - .5) * ell, j * ell, ell)
    return cell, vert, edge


class UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)


def components(cell, t, rule, vert=None, edge=None):
    keep = {k for k, v in cell.items() if v >= t - 1e-12}
    uf = UF()
    for k in keep:
        uf.find(k)
    for (i, j) in keep:
        # face neighbours: right (shared vertical edge at x=i+1), top
        for (di, dj, ek) in ((1, 0, ("v", i + 1, j)), (0, 1, ("h", i, j + 1))):
            m = (i + di, j + dj)
            if m not in keep:
                continue
            if rule == "subgrid" and edge.get(ek, 0) < t - 1e-12:
                continue
            uf.union((i, j), m)
        # diagonal neighbours through vertex
        for (di, dj, vk) in ((1, 1, (i + 1, j + 1)), (1, -1, (i + 1, j))):
            m = (i + di, j + dj)
            if m not in keep:
                continue
            if rule == "4":
                continue
            if rule in ("pinch", "subgrid") and vert.get(vk, 0) < t - 1e-12:
                continue
            uf.union((i, j), m)
    return len({uf.find(k) for k in keep})


def write_poly(path, A, B):
    pts, segs = [], []
    for P in (A, B):
        base = len(pts)
        pts += P
        segs += [(base + k, base + (k + 1) % len(P)) for k in range(len(P))]
    with open(path, "w") as f:
        f.write(f"{len(pts)} 2 0 0\n")
        for k, p in enumerate(pts):
            f.write(f"{k + 1} {p[0]:.12f} {p[1]:.12f}\n")
        f.write(f"{len(segs)} 0\n")
        for k, (a, b) in enumerate(segs):
            f.write(f"{k + 1} {a + 1} {b + 1}\n")
        f.write("0\n")


def read_vtk(path):
    tok = open(path).read().split()
    i = tok.index("POINTS"); n = int(tok[i + 1]); i += 3
    P = [(float(tok[i + 3 * k]), float(tok[i + 3 * k + 1])) for k in range(n)]
    i = tok.index("CELLS", i); m = int(tok[i + 1]); i += 3
    C = []
    for _ in range(m):
        k = int(tok[i]); C.append([int(x) for x in tok[i + 1:i + 1 + k]]); i += 1 + k
    return P, C


def mesh_components(P, C, vertices=False):
    """Components of a polygon mesh; elements touching along a segment of
    positive length are connected (handles hanging nodes). With vertices,
    elements sharing a node are connected too: the count drops below the
    plain one iff some pinch joins two components."""
    uf = UF()
    if vertices:
        for ci, c in enumerate(C):
            for v in c:
                uf.union(("v", v), ci)
    if not C:
        return 0
    tol = 1e-9 * max(1.0, max(abs(c) for p in P for c in p))
    lines = {}
    for ci, c in enumerate(C):
        uf.find(ci)
        for j in range(len(c)):
            a, b = P[c[j]], P[c[(j + 1) % len(c)]]
            if abs(a[1] - b[1]) < tol:
                k = ("h", round(a[1] / tol)); lo, hi = sorted((a[0], b[0]))
            elif abs(a[0] - b[0]) < tol:
                k = ("v", round(a[0] / tol)); lo, hi = sorted((a[1], b[1]))
            else:
                k = ("d",) + tuple(sorted((c[j], c[(j + 1) % len(c)]))); lo, hi = 0.0, 1.0
            lines.setdefault(k, []).append((lo, hi, ci))
    for iv in lines.values():
        iv.sort(); best = None
        for lo, hi, ci in iv:
            if best and lo < best[0] - tol:
                uf.union(ci, best[1])
            if not best or hi > best[0]:
                best = (hi, ci)
    return len({uf.find(i) for i in range(len(C))})


def mesher_run(mesher, L, theta, off, n, t, s, d, subgrid, pmode=1):
    ell = 1.01 * W / n            # GridMesher -G step
    A, B = pieces(L, theta, off, ell)
    name = os.path.join(d, f"g_L{L:.4f}_a{math.degrees(theta):.1f}_o{off:.3f}")
    write_poly(name + ".poly", A, B)
    cmd = [mesher, "-p", name + ".poly", "-T", "-U", "-G", str(n), "-a", "0",
           "-V", str(t), "-n", str(s), "-u", name]
    if subgrid:
        cmd += ["-J", "-K", str(s), "-F", str(t), "-P", str(pmode), "-L", "1", "-v"]
    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    cells = []
    with open(name + "_vf.txt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            x0, y0, x1, y1, vf = map(float, line.split())
            cells.append((x0, y0, vf))
    h = min(abs(c[0] - cells[0][0]) for c in cells if c[0] != cells[0][0])
    ox = min(c[0] for c in cells); oy = min(c[1] for c in cells)
    grid = {(round((x0 - ox) / h), round((y0 - oy) / h)): vf for x0, y0, vf in cells}
    out = {"8": components(grid, t, "8"), "4": components(grid, t, "4")}
    if subgrid:
        P, C = read_vtk(name + ".vtk")
        out["J"] = mesh_components(P, C)
        out["Jpinchfree"] = int(mesh_components(P, C, vertices=True) == out["J"])
    base = os.path.basename(name)
    for fn in os.listdir(d):
        if fn.startswith(base):
            try:
                os.remove(os.path.join(d, fn))
            except OSError:
                pass
    return out


def summarize(rows, ratios, rules, tag, out_dir):
    summary = []
    for r in ratios:
        rr = [x for x in rows if x["L_over_l"] == r]
        row = {"L_over_l": r}
        for rule in rules:
            vals = sorted({x["B0_" + rule] for x in rr})
            row["B0_values_" + rule] = "/".join(map(str, vals))
            # does the outcome change with the angle for a fixed offset?
            by_off = {}
            for x in rr:
                by_off.setdefault(x["offset"], set()).add(x["B0_" + rule])
            row["angle_dependent_" + rule] = int(any(len(v) > 1 for v in by_off.values()))
        summary.append(row)
    with open(os.path.join(out_dir, f"theorem41_{tag}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader(); w.writerows(summary)
    for rule in rules:
        var = [s["L_over_l"] for s in summary if "/" in s["B0_values_" + rule]]
        ang = [s["L_over_l"] for s in summary if s["angle_dependent_" + rule]]
        rng = lambda v: f"{min(v):.2f}..{max(v):.2f}" if v else "none"
        print(f"[{tag}] rule {rule:7s}: placement-dependent for L/l in {rng(var)}; "
              f"angle-dependent at fixed offset in {rng(ang)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", choices=["exact", "mesher"], default="exact")
    ap.add_argument("--subgrid", action="store_true", help="mesher mode: also run -J -P MODE")
    ap.add_argument("--pinch-mode", type=int, default=1, help="-P value for --subgrid (1 or 3)")
    ap.add_argument("--mesher", default="build/mesher_roi")
    ap.add_argument("--cells", type=int, default=20, help="n cells across the frame")
    ap.add_argument("--threshold", type=float, default=0.5)
    ap.add_argument("--samples", type=int, default=16)
    ap.add_argument("--ratios", type=float, nargs=3, default=[0.30, 1.20, 0.01],
                    metavar=("MIN", "MAX", "STEP"), help="L/l values")
    ap.add_argument("--angles", type=float, nargs="+",
                    default=[0, 5, 10, 15, 20, 25, 30, 35, 40, 45])
    ap.add_argument("--offsets", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    lo, hi, st = a.ratios
    ratios = [round(lo + k * st, 6) for k in range(int(round((hi - lo) / st)) + 1)]
    offs = [k / a.offsets for k in range(a.offsets)]
    jobs = [(r, th, o) for r in ratios for th in a.angles for o in offs]
    if a.mode == "exact":
        rules = ["8", "4", "pinch", "subgrid"]
    else:
        rules = ["8", "4"] + (["J"] if a.subgrid else [])

    def one(job):
        r, th, o = job
        if a.mode == "exact":
            ell = W / a.cells
            cell, vert, edge = exact_vf(r * ell, math.radians(th), o, a.cells)
            res = {rule: components(cell, a.threshold, rule, vert, edge) for rule in rules}
        else:
            ell = 1.01 * W / a.cells
            res = mesher_run(a.mesher, r * ell, math.radians(th), o, a.cells,
                             a.threshold, a.samples, a.out, a.subgrid, a.pinch_mode)
        row = {"L_over_l": r, "angle_deg": th, "offset": o}
        row.update({"B0_" + k: v for k, v in res.items()})
        return row

    with ThreadPoolExecutor(a.jobs) as ex:
        rows = list(ex.map(one, jobs))

    tag = f"{a.mode}_t{a.threshold}{a.tag}"
    with open(os.path.join(a.out, f"theorem41_{tag}_runs.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    summarize(rows, ratios, rules, tag, a.out)
    if a.mode == "mesher" and a.subgrid:
        bad = sum(1 for r in rows if not r["B0_Jpinchfree"])
        print(f"[{tag}] meshes with a pinch left: {bad} of {len(rows)}")


LABELS = {"8": "pinch conecta", "4": "pinch separa", "pinch": "pinch según VF vértice",
          "subgrid": "subceldas (arista+vértice)", "J": "malla -J"}


def plot(out_svg, runs_csvs, labels):
    """Fraction of placements with the gap open vs L/l, one curve per
    (runs file, rule); the theorem's ranges are marked."""
    Wd, Hd, m = 800, 470, 60
    X = lambda r: m + (r - 0.3) / 1.3 * (Wd - 2 * m)
    Y = lambda f: 330 - f * 270
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{Wd}" height="{Hd}" '
           'font-family="sans-serif" font-size="12">',
           f'<rect width="{Wd}" height="{Hd}" fill="white"/>']
    for (name, (lo, hi, _)), yy, col in zip(RANGES.items(), (0.97, 0.90, 0.83),
                                            ("#c9d8f0", "#f3dcc4", "#d6ecd2")):
        out.append(f'<rect x="{X(lo):.1f}" y="{Y(yy)-6:.1f}" width="{X(hi)-X(lo):.1f}" height="8" '
                   f'fill="{col}" stroke="#888" stroke-width="0.5"/>'
                   f'<text x="{X(hi)+4:.1f}" y="{Y(yy)+2:.1f}" font-size="11">teorema: {name}</text>')
    for v in (0, 0.25, 0.5, 0.75, 1):
        out.append(f'<line x1="{m}" x2="{Wd-m}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="#ddd"/>'
                   f'<text x="{m-6}" y="{Y(v)+4:.1f}" text-anchor="end">{v:g}</text>')
    for r in (0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5):
        out.append(f'<text x="{X(r):.1f}" y="{Y(0)+18:.1f}" text-anchor="middle">{r:g}</text>')
    out.append(f'<text x="{Wd/2}" y="{Y(0)+34:.1f}" text-anchor="middle">L / ℓ</text>')
    out.append(f'<text x="16" y="{Y(0.5):.1f}" transform="rotate(-90 16 {Y(0.5):.1f})" '
               'text-anchor="middle">fracción con la brecha abierta</text>')
    colors = ["#1f5fbf", "#d0661c", "#2a9d4a", "#9b3fb5", "#b8323a", "#555555"]
    k = 0
    for path, lab in zip(runs_csvs, labels):
        path, _, only = path.partition("@")     # RUNS.csv@rule1,rule2
        rows = list(csv.DictReader(open(path)))
        rules = [c[3:] for c in rows[0] if c.startswith("B0_") and c != "B0_Jpinchfree"]
        if only:
            rules = [r for r in only.split(",") if r in rules]
        for rule in rules:
            by = {}
            for r in rows:
                by.setdefault(float(r["L_over_l"]), []).append(int(r["B0_" + rule]) >= 2)
            pts = " ".join(f"{X(x):.1f},{Y(sum(v)/len(v)):.1f}" for x, v in sorted(by.items()))
            c = colors[k % len(colors)]
            dash = "6,4" if lab.startswith("mesher") else ""
            out.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="2" '
                       f'stroke-dasharray="{dash}"/>')
            ly = Y(0) + 56 + 18 * (k // 2)
            lx = m + 12 + 350 * (k % 2)
            out.append(f'<line x1="{lx}" x2="{lx+28}" y1="{ly}" y2="{ly}" stroke="{c}" '
                       f'stroke-width="2" stroke-dasharray="{dash}"/>'
                       f'<text x="{lx+34}" y="{ly+4}">{lab}: {LABELS.get(rule, rule)}</text>')
            k += 1
    out.append("</svg>")
    open(out_svg, "w").write("\n".join(out))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "plot":
        plot(sys.argv[2], sys.argv[3::2], sys.argv[4::2])
    else:
        main()
