# -*- coding: utf-8 -*-
"""Ramachandran classification against the Top8000 reference contours, MolProbity criteria.

Thresholds taken from cctbx mmtbx/validation/ramalyze.py (evalScore):
    favoured  : density >= 0.02
    allowed   : >= 0.0005 (general), >= 0.0020 (cis-proline), >= 0.0010 (others)
    outlier   : below the allowed threshold
Reference grids: rlabduke/reference_data Top8000_ramachandran_pct_contour_grids.
"""
import io
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

TABLES = {
    "general": "rama8000-general-noGPIVpreP.data",
    "glycine": "rama8000-gly-sym.data",
    "trans-proline": "rama8000-transpro.data",
    "cis-proline": "rama8000-cispro.data",
    "isoleucine or valine": "rama8000-ileval-nopreP.data",
    "pre-proline": "rama8000-prepro-noGP.data",
}
ALLOWED_CUT = {"general": 0.0005, "cis-proline": 0.0020}
FAVOURED_CUT = 0.02
DEFAULT_ALLOWED = 0.0010


def load_grid(path):
    """Build the full grid declared in the header; absent cells are zero.

    The proline tables are sparse - they list only non-zero cells - so the grid
    must come from the declared bounds and bin count, not from the rows present.
    """
    bounds = []
    pts = []
    for line in io.open(path, encoding="utf-8"):
        if line.startswith("#"):
            m = re.match(r"#\s*x([12]):\s*(\S+)\s+(\S+)\s+(\d+)", line)
            if m:
                bounds.append((float(m.group(2)), float(m.group(3)), int(m.group(4))))
            continue
        if not line.strip():
            continue
        a, b, c = line.split()
        pts.append((float(a), float(b), float(c)))
    assert len(bounds) == 2, path
    (x0, x1, nx), (y0, y1, ny) = bounds
    g = np.zeros((nx, ny))
    sx = (x1 - x0) / nx
    sy = (y1 - y0) / ny
    for x, y, v in pts:
        i = int(round((x - x0 - sx / 2.0) / sx)) % nx
        j = int(round((y - y0 - sy / 2.0) / sy)) % ny
        g[i, j] = v
    return (x0, sx, nx), (y0, sy, ny), g


GRIDS = {k: load_grid(os.path.join(HERE, v)) for k, v in TABLES.items()}


def lookup(kind, phi, psi):
    (x0, sx, nx), (y0, sy, ny), g = GRIDS[kind]
    fx = (phi - x0) / sx - 0.5
    fy = (psi - y0) / sy - 0.5
    i0 = int(math.floor(fx)); j0 = int(math.floor(fy))
    tx = fx - i0; ty = fy - j0
    i0 %= nx; j0 %= ny
    i1 = (i0 + 1) % nx; j1 = (j0 + 1) % ny
    return (g[i0, j0] * (1 - tx) * (1 - ty) + g[i1, j0] * tx * (1 - ty) +
            g[i0, j1] * (1 - tx) * ty + g[i1, j1] * tx * ty)


def classify(kind, value):
    if value >= FAVOURED_CUT:
        return "Favoured"
    if value >= ALLOWED_CUT.get(kind, DEFAULT_ALLOWED):
        return "Allowed"
    return "Outlier"


def dihedral(p0, p1, p2, p3):
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return math.degrees(math.atan2(y, x))


def read_backbone(path, chain=None):
    res = {}
    order = []
    for line in io.open(path, encoding="utf-8", errors="replace"):
        if not line.startswith("ATOM"):
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        ch = line[21]
        if chain and ch != chain:
            continue
        name = line[12:16].strip()
        if name not in ("N", "CA", "C"):
            continue
        key = (ch, int(line[22:26]), line[26])
        if key not in res:
            res[key] = {"name": line[17:20].strip()}
            order.append(key)
        res[key][name] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return order, res


def analyse(path, chain=None, lo=None, hi=None):
    order, res = read_backbone(path, chain)
    out = []
    for k in range(1, len(order) - 1):
        prev, cur, nxt = order[k - 1], order[k], order[k + 1]
        if cur[1] - prev[1] != 1 or nxt[1] - cur[1] != 1:
            continue
        if lo is not None and not (lo <= cur[1] <= hi):
            continue
        a, b, c = res[prev], res[cur], res[nxt]
        if not all(x in b for x in ("N", "CA", "C")) or "C" not in a or "N" not in c:
            continue
        phi = dihedral(a["C"], b["N"], b["CA"], b["C"])
        psi = dihedral(b["N"], b["CA"], b["C"], c["N"])
        nm = b["name"]
        if nm == "GLY":
            kind = "glycine"
        elif nm == "PRO":
            omega = dihedral(a["CA"], a["C"], b["N"], b["CA"]) if "CA" in a else 180.0
            kind = "cis-proline" if abs(omega) < 30 else "trans-proline"
        elif c["name"] == "PRO":
            kind = "pre-proline"
        elif nm in ("ILE", "VAL"):
            kind = "isoleucine or valine"
        else:
            kind = "general"
        v = lookup(kind, phi, psi)
        out.append((cur[1], nm, kind, phi, psi, v, classify(kind, v)))
    return out


if __name__ == "__main__":
    path = sys.argv[1]
    chain = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != "-" else None
    lo = int(sys.argv[3]) if len(sys.argv) > 3 else None
    hi = int(sys.argv[4]) if len(sys.argv) > 4 else None
    r = analyse(path, chain, lo, hi)
    n = len(r)
    fav = sum(1 for x in r if x[6] == "Favoured")
    allw = sum(1 for x in r if x[6] == "Allowed")
    out = [x for x in r if x[6] == "Outlier"]
    print("%s  chain=%s  residues scored: %d" % (os.path.basename(path), chain or "all", n))
    print("  Favoured %4d (%.2f%%)" % (fav, 100.0 * fav / n))
    print("  Allowed  %4d (%.2f%%)" % (allw, 100.0 * allw / n))
    print("  Outlier  %4d (%.2f%%)" % (len(out), 100.0 * len(out) / n))
    if out:
        print("  outliers:", ", ".join("%s%d" % (x[1], x[0]) for x in out[:12]))
