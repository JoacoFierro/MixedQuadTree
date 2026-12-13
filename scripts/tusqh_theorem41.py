#!/usr/bin/env python3
"""Numerical check of Tusqh Theorem 4.1 (plain volume-fraction part).

Two material half-planes separated by a gap of width L, inside a square
frame, are rasterized on a grid of cell size l with the volume-fraction
threshold t (default 0.5). For every L the gap is placed at several angles
and offsets; the gap is "open" if the kept cells form 2 components and
"closed" if they form 1. Topological rasterization = for that L the outcome
depends on the placement. Theorem 4.1 says this may only happen when
    l(sqrt(2)-1) < L <= l.

Connectivity of kept cells is reported twice:
  8: cells touching only at a vertex (pinch) are connected (cubical complex,
     as tusqh_persistence.py / the plain -V mesh).
  4: pinches separate (what Tusqh's pinch templates may decide).

Volume fractions come either from exact polygon clipping (--mode exact) or
from running the mesher (--mode mesher: -T -U -G n -a 0 -V t -n s, reading
NAME_vf.txt).

usage: tusqh_theorem41.py --out DIR [--mode exact|mesher] [--mesher PATH]
       tusqh_theorem41.py plot OUT.svg RUNS.csv LABEL [RUNS.csv LABEL ...]
"""
import argparse, math, os, subprocess, sys, csv
from concurrent.futures import ThreadPoolExecutor

W = 10.0   # frame side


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


def exact_vf(L, theta, off, n):
    ell = W / n
    A, B = pieces(L, theta, off, ell)
    grid = {}
    for i in range(n):
        for j in range(n):
            x0, y0 = i * ell, j * ell
            a = 0.0
            for P in (A, B):
                cp = clip(P, 1, 0, x0 + ell)
                cp = clip(cp, -1, 0, -x0)
                cp = clip(cp, 0, 1, y0 + ell)
                cp = clip(cp, 0, -1, -y0)
                a += area(cp)
            grid[(i, j)] = a / ell ** 2
    return grid, ell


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


def mesher_vf(mesher, L, theta, off, n, t, s, d):
    ell = 1.01 * W / n            # GridMesher -G step
    A, B = pieces(L, theta, off, ell)
    name = os.path.join(d, f"g_L{L:.4f}_a{math.degrees(theta):.1f}_o{off:.3f}")
    write_poly(name + ".poly", A, B)
    subprocess.run([mesher, "-p", name + ".poly", "-T", "-U", "-G", str(n),
                    "-a", "0", "-V", str(t), "-n", str(s), "-u", name],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    grid = {}
    cells = []
    with open(name + "_vf.txt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            x0, y0, x1, y1, vf = map(float, line.split())
            cells.append((x0, y0, vf))
    h = min(abs(c[0] - cells[0][0]) for c in cells if c[0] != cells[0][0])
    ox = min(c[0] for c in cells); oy = min(c[1] for c in cells)
    for x0, y0, vf in cells:
        grid[(round((x0 - ox) / h), round((y0 - oy) / h))] = vf
    for ext in (".poly", "_vf.txt", ".vtk", ".poly.vtk", ".oct", "_grid.vtk",
                "_quads.vtk", "_closeto.vtk", "_remSur.vtk", "_octree.vtk",
                "_tusqh.vtk", "_tusqh_winding_state.vtk", "_transition.vtk"):
        try:
            os.remove(name + ext)
        except OSError:
            pass
    return grid, ell


def components(grid, t, eight):
    keep = {k for k, v in grid.items() if v >= t - 1e-12}
    nb = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    if eight:
        nb += [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    seen, comps = set(), 0
    for k in keep:
        if k in seen:
            continue
        comps += 1
        stack = [k]; seen.add(k)
        while stack:
            i, j = stack.pop()
            for di, dj in nb:
                m = (i + di, j + dj)
                if m in keep and m not in seen:
                    seen.add(m); stack.append(m)
    return comps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", choices=["exact", "mesher"], default="exact")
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
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    lo, hi, st = a.ratios
    ratios = [round(lo + k * st, 6) for k in range(int(round((hi - lo) / st)) + 1)]
    offs = [k / a.offsets for k in range(a.offsets)]
    jobs = [(r, th, o) for r in ratios for th in a.angles for o in offs]

    def one(job):
        r, th, o = job
        if a.mode == "exact":
            ell = W / a.cells
            grid, _ = exact_vf(r * ell, math.radians(th), o, a.cells)
        else:
            ell = 1.01 * W / a.cells
            grid, _ = mesher_vf(a.mesher, r * ell, math.radians(th), o,
                                a.cells, a.threshold, a.samples, a.out)
        return (r, th, o, components(grid, a.threshold, True),
                components(grid, a.threshold, False))

    with ThreadPoolExecutor(a.jobs) as ex:
        rows = list(ex.map(one, jobs))

    tag = f"{a.mode}_t{a.threshold}"
    with open(os.path.join(a.out, f"theorem41_{tag}_runs.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["L_over_l", "angle_deg", "offset", "B0_8conn", "B0_4conn"])
        w.writerows(rows)

    lo_th, hi_th = math.sqrt(2) - 1, 1.0
    summary = []
    bad = {8: [], 4: []}
    for r in ratios:
        rr = [x for x in rows if x[0] == r]
        s = {}
        for conn, col in ((8, 3), (4, 4)):
            vals = sorted({x[col] for x in rr})
            s[conn] = "/".join(map(str, vals))
            if len(vals) > 1 and not (lo_th < r <= hi_th + 1e-9):
                bad[conn].append(r)
        summary.append((r, s[8], s[4], "yes" if lo_th < r <= hi_th + 1e-9 else "no"))
    with open(os.path.join(a.out, f"theorem41_{tag}.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["L_over_l", "B0_values_8conn", "B0_values_4conn", "in_theorem_range"])
        w.writerows(summary)

    for conn in (8, 4):
        varying = [r for r, *rest in summary
                   if len((rest[0] if conn == 8 else rest[1]).split("/")) > 1]
        rng = f"{min(varying):.2f}..{max(varying):.2f}" if varying else "none"
        print(f"[{tag}] {conn}-connectivity: outcome depends on placement for "
              f"L/l in {rng}; outside (sqrt2-1, 1]: {bad[conn] or 'none'}")




def plot(out_svg, runs_csvs, labels):
    """Fraction of placements with the gap open vs L/l, one curve per
    (runs file, connectivity); the theorem's range is shaded."""
    Wd, Hd, m = 760, 430, 60
    X = lambda r: m + (r - 0.3) / 1.3 * (Wd - 2 * m)
    Y = lambda f: 330 - f * 270
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{Wd}" height="{Hd}" '
           'font-family="sans-serif" font-size="12">',
           f'<rect width="{Wd}" height="{Hd}" fill="white"/>',
           f'<rect x="{X(math.sqrt(2)-1):.1f}" y="{Y(1):.1f}" width="{X(1)-X(math.sqrt(2)-1):.1f}" '
           f'height="{Y(0)-Y(1):.1f}" fill="#e8eef8"/>',
           f'<text x="{(X(math.sqrt(2)-1)+X(1))/2:.1f}" y="{Y(0.9):.1f}" text-anchor="middle">'
           'Teorema 4.1: (√2−1)ℓ &lt; L ≤ ℓ</text>']
    for v in (0, 0.25, 0.5, 0.75, 1):
        out.append(f'<line x1="{m}" x2="{Wd-m}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="#ddd"/>'
                   f'<text x="{m-6}" y="{Y(v)+4:.1f}" text-anchor="end">{v:g}</text>')
    for r in (0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5):
        out.append(f'<text x="{X(r):.1f}" y="{Y(0)+18:.1f}" text-anchor="middle">{r:g}</text>')
    out.append(f'<text x="{Wd/2}" y="{Y(0)+34:.1f}" text-anchor="middle">L / ℓ</text>')
    out.append(f'<text x="16" y="{Y(0.5):.1f}" transform="rotate(-90 16 {Y(0.5):.1f})" text-anchor="middle">'
               'fracción con la brecha abierta</text>')
    colors = ["#1f5fbf", "#d0661c", "#2a9d4a", "#9b3fb5"]
    k = 0
    for path, lab in zip(runs_csvs, labels):
        rows = list(csv.DictReader(open(path)))
        for conn, dash in (("4", ""), ("8", "6,4")):
            by = {}
            for r in rows:
                by.setdefault(float(r["L_over_l"]), []).append(int(r["B0_%sconn" % conn]) >= 2)
            pts = " ".join(f"{X(x):.1f},{Y(sum(v)/len(v)):.1f}" for x, v in sorted(by.items()))
            c = colors[k % len(colors)]
            out.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="2" '
                       f'stroke-dasharray="{dash}"/>')
            ly = Y(0) + 56 + 18 * (k // 2)
            lx = m + 12 + 330 * (k % 2)
            out.append(f'<line x1="{lx}" x2="{lx+28}" y1="{ly}" y2="{ly}" stroke="{c}" '
                       f'stroke-width="2" stroke-dasharray="{dash}"/>'
                       f'<text x="{lx+34}" y="{ly+4}">{lab}, {conn}-conectividad</text>')
            k += 1
    out.append("</svg>")
    open(out_svg, "w").write("\n".join(out))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "plot":
        # tusqh_theorem41.py plot OUT.svg RUNS.csv LABEL [RUNS.csv LABEL ...]
        plot(sys.argv[2], sys.argv[3::2], sys.argv[4::2])
    else:
        main()
