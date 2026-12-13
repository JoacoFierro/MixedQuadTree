#!/usr/bin/env python3
"""Convert the <path> elements of an SVG into a Triangle .poly file.

Unlike doc/GenerarPoly.ipynb, which keeps only closed subpaths and merges
them with a polygon union (a clean, watertight domain), this script keeps
the geometry *as drawn*: every subpath, open or closed, becomes a chain of
edges, overlaps and gaps included. That is the "dirty" input the Tusqh
paper meshes with generalized winding numbers.

Coordinates follow the notebook so both files overlay: x stays, y becomes
HEIGHT - y, and every path segment is sampled with SAMPLES points.

usage: svg_to_poly.py input.svg output.poly [--height 76] [--samples 20]
                      [--closed-only] [--keep-orientation]

By default all edges are reversed when their total signed area is negative
(the y flip turns counter-clockwise drawings clockwise), so that the domain
gets winding number +1. Relative orientations (holes, overlaps) are kept.
"""
import argparse
import math
import re
import sys
import xml.etree.ElementTree as ET

CMD = set("MmZzLlHhVvCcSsQqTtAa")
NUM = re.compile(r"[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?")


class PathReader:
    """Character-level reader for SVG path data (handles '-.5.5', '01' flags)."""

    def __init__(self, d):
        self.d, self.i = d, 0

    def skip(self):
        while self.i < len(self.d) and (self.d[self.i] in " ,\t\r\n"):
            self.i += 1

    def peek_cmd(self):
        self.skip()
        if self.i < len(self.d) and self.d[self.i] in CMD:
            return self.d[self.i]
        return None

    def more_numbers(self):
        self.skip()
        return self.i < len(self.d) and self.d[self.i] not in CMD

    def number(self):
        self.skip()
        m = NUM.match(self.d, self.i)
        if not m:
            raise ValueError("bad number at %d: %r" % (self.i, self.d[self.i:self.i + 20]))
        self.i = m.end()
        return float(m.group())

    def flag(self):
        self.skip()
        c = self.d[self.i]
        if c not in "01":
            raise ValueError("bad arc flag at %d" % self.i)
        self.i += 1
        return c == "1"


def cubic(p0, p1, p2, p3, t):
    u = 1 - t
    return tuple(u**3 * a + 3 * u * u * t * b + 3 * u * t * t * c + t**3 * d
                 for a, b, c, d in zip(p0, p1, p2, p3))


def quad(p0, p1, p2, t):
    u = 1 - t
    return tuple(u * u * a + 2 * u * t * b + t * t * c for a, b, c in zip(p0, p1, p2))


def arc_points(p0, rx, ry, phi_deg, large, sweep, p1, n):
    """SVG elliptical arc (endpoint parameterization, spec F.6.5), n points after p0."""
    if p0 == p1:
        return []
    if rx == 0 or ry == 0:
        return [tuple(a + (b - a) * k / n for a, b in zip(p0, p1)) for k in range(1, n + 1)]
    rx, ry = abs(rx), abs(ry)
    phi = math.radians(phi_deg)
    c, s = math.cos(phi), math.sin(phi)
    dx, dy = (p0[0] - p1[0]) / 2, (p0[1] - p1[1]) / 2
    x1, y1 = c * dx + s * dy, -s * dx + c * dy
    lam = x1 * x1 / (rx * rx) + y1 * y1 / (ry * ry)
    if lam > 1:
        rx, ry = rx * math.sqrt(lam), ry * math.sqrt(lam)
    num = rx * rx * ry * ry - rx * rx * y1 * y1 - ry * ry * x1 * x1
    den = rx * rx * y1 * y1 + ry * ry * x1 * x1
    coef = math.sqrt(max(0.0, num / den)) * (-1 if large == sweep else 1)
    cx1, cy1 = coef * rx * y1 / ry, -coef * ry * x1 / rx
    cx = c * cx1 - s * cy1 + (p0[0] + p1[0]) / 2
    cy = s * cx1 + c * cy1 + (p0[1] + p1[1]) / 2

    def ang(ux, uy, vx, vy):
        a = math.atan2(ux * vy - uy * vx, ux * vx + uy * vy)
        return a

    t1 = ang(1, 0, (x1 - cx1) / rx, (y1 - cy1) / ry)
    dt = ang((x1 - cx1) / rx, (y1 - cy1) / ry, (-x1 - cx1) / rx, (-y1 - cy1) / ry)
    if not sweep and dt > 0:
        dt -= 2 * math.pi
    elif sweep and dt < 0:
        dt += 2 * math.pi
    pts = []
    for k in range(1, n + 1):
        t = t1 + dt * k / n
        ex, ey = rx * math.cos(t), ry * math.sin(t)
        pts.append((c * ex - s * ey + cx, s * ex + c * ey + cy))
    pts[-1] = p1
    return pts


def parse_path(d, samples):
    """Return a list of (points, closed) subpaths."""
    r = PathReader(d)
    subpaths, pts, closed = [], [], False
    cur = start = (0.0, 0.0)
    last_ctrl, last_cmd = None, None

    def flush():
        nonlocal pts, closed
        if len(pts) > 1:
            subpaths.append((pts, closed))
        pts, closed = [], False

    cmd = None
    while True:
        c = r.peek_cmd()
        if c is not None:
            cmd = c
            r.i += 1
        elif not r.more_numbers():
            break
        elif cmd in ("M", "m"):
            cmd = "L" if cmd == "M" else "l"  # implicit lineto after moveto
        rel = cmd.islower()
        C = cmd.upper()
        if C == "Z":
            if pts and pts[0] != pts[-1]:
                pass  # closing edge is implied by `closed`
            closed = True
            cur = start
            flush()
            last_cmd = "Z"
            continue
        ox, oy = cur if rel else (0.0, 0.0)
        if C == "M":
            flush()
            cur = (ox + r.number(), oy + r.number())
            start = cur
            pts = [cur]
        elif C in ("L", "H", "V"):
            if C == "L":
                nxt = (ox + r.number(), oy + r.number())
            elif C == "H":
                nxt = ((cur[0] if rel else 0.0) + r.number(), cur[1])
            else:
                nxt = (cur[0], (cur[1] if rel else 0.0) + r.number())
            if not pts:
                pts = [cur]
            pts += [tuple(a + (b - a) * k / samples for a, b in zip(cur, nxt))
                    for k in range(1, samples + 1)]
            cur = nxt
        elif C in ("C", "S"):
            if C == "C":
                p1 = (ox + r.number(), oy + r.number())
            else:
                p1 = (2 * cur[0] - last_ctrl[0], 2 * cur[1] - last_ctrl[1]) \
                    if last_cmd in ("C", "S") else cur
            p2 = (ox + r.number(), oy + r.number())
            p3 = (ox + r.number(), oy + r.number())
            if not pts:
                pts = [cur]
            pts += [cubic(cur, p1, p2, p3, k / samples) for k in range(1, samples + 1)]
            last_ctrl, cur = p2, p3
        elif C in ("Q", "T"):
            if C == "Q":
                p1 = (ox + r.number(), oy + r.number())
            else:
                p1 = (2 * cur[0] - last_ctrl[0], 2 * cur[1] - last_ctrl[1]) \
                    if last_cmd in ("Q", "T") else cur
            p2 = (ox + r.number(), oy + r.number())
            if not pts:
                pts = [cur]
            pts += [quad(cur, p1, p2, k / samples) for k in range(1, samples + 1)]
            last_ctrl, cur = p1, p2
        elif C == "A":
            rx, ry, rot = r.number(), r.number(), r.number()
            large, sweep = r.flag(), r.flag()
            p1 = (ox + r.number(), oy + r.number())
            if not pts:
                pts = [cur]
            pts += arc_points(cur, rx, ry, rot, large, sweep, p1, samples)
            cur = p1
        last_cmd = C
    flush()
    return subpaths


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("svg")
    ap.add_argument("poly")
    ap.add_argument("--height", type=float, default=76.0)
    ap.add_argument("--samples", type=int, default=20)
    ap.add_argument("--closed-only", action="store_true",
                    help="drop open subpaths (still no polygon union)")
    ap.add_argument("--keep-orientation", action="store_true",
                    help="do not reverse the edges when the signed area is negative")
    a = ap.parse_args()

    root = ET.parse(a.svg).getroot()
    subpaths = []
    for el in root.iter():
        if el.tag.split("}")[-1] == "path" and el.get("d"):
            subpaths += parse_path(el.get("d"), a.samples)

    verts, edges = [], []
    n_open = n_closed = 0
    for pts, closed in subpaths:
        # drop consecutive duplicates and, for closed paths, a repeated end
        clean = [pts[0]]
        for p in pts[1:]:
            if math.dist(p, clean[-1]) > 1e-12:
                clean.append(p)
        if closed and len(clean) > 2 and math.dist(clean[0], clean[-1]) <= 1e-12:
            clean.pop()
        if len(clean) < 2 or (a.closed_only and not closed):
            continue
        base = len(verts)
        verts += [(x, a.height - y) for x, y in clean]
        m = len(clean)
        for k in range(m - 1):
            edges.append((base + k, base + k + 1))
        if closed:
            edges.append((base + m - 1, base))
            n_closed += 1
        else:
            n_open += 1

    area = sum(verts[p][0] * verts[q][1] - verts[q][0] * verts[p][1] for p, q in edges) / 2
    flipped = area < 0 and not a.keep_orientation
    if flipped:
        edges = [(q, p) for p, q in edges]

    with open(a.poly, "w") as f:
        f.write("# %s -> %s (as drawn: %d closed, %d open subpaths%s)\n"
                % (a.svg, a.poly, n_closed, n_open, ", edges reversed" if flipped else ""))
        f.write("%d 2 0 0\n" % len(verts))
        for i, (x, y) in enumerate(verts, 1):
            f.write("%d %.8f %.8f\n" % (i, x, y))
        f.write("%d 0\n" % len(edges))
        for i, (p, q) in enumerate(edges, 1):
            f.write("%d %d %d\n" % (i, p + 1, q + 1))
        f.write("0\n")
    print("%s: %d vertices, %d edges, %d closed + %d open subpaths, signed area %.1f%s"
          % (a.poly, len(verts), len(edges), n_closed, n_open, abs(area) if flipped else area,
             " (edges reversed)" if flipped else ""))


if __name__ == "__main__":
    sys.exit(main())
