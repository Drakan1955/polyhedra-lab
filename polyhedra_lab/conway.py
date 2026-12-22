# SPDX-License-Identifier: GPL-3.0-or-later
"""Conway polyhedron operators (no Blender dependency).

The construction follows the "flag" scheme used by George Hart's
polyHedronisme: every operator describes the new polyhedron as a set of
named vertices plus directed edges ("flags") grouped by face.
"""

from . import core
from .core import (Poly, add, sub, mul, dot, unit, lerp, centroid, newell,
                   length, normalize_radius)

# letters understood in the notation, with a short description
OPERATORS = (
    ("d", "dual"), ("a", "ambo"), ("t", "truncate"), ("k", "kis"),
    ("j", "join"), ("n", "needle"), ("z", "zip"), ("e", "expand"),
    ("b", "bevel"), ("o", "ortho"), ("m", "meta"), ("g", "gyro"),
    ("s", "snub"),
)
SEED_LETTERS = {
    "T": "tetrahedron", "C": "cube", "O": "octahedron",
    "D": "dodecahedron", "I": "icosahedron",
}


class Params:
    def __init__(self, trunc=1.0 / 3.0, kis_height=0.3, max_verts=20000,
                 canon_each=0):
        self.trunc = min(max(trunc, 0.02), 0.49)
        self.kis_height = kis_height
        self.max_verts = max_verts
        self.canon_each = canon_each      # canonicalise after every primitive step


# --------------------------------------------------------------------------
class Flag:
    def __init__(self):
        self.verts = {}
        self.faces = {}

    def new_v(self, name, xyz):
        self.verts[name] = xyz

    def new_flag(self, face, v1, v2):
        self.faces.setdefault(face, {})[v1] = v2

    def to_poly(self):
        index = {name: i for i, name in enumerate(self.verts)}
        verts = list(self.verts.values())
        faces = []
        for m in self.faces.values():
            start = next(iter(m))
            cyc = [start]
            v = m[start]
            guard = 0
            while v != start:
                cyc.append(v)
                if v not in m:
                    raise ValueError("The mesh is not a closed manifold")
                v = m[v]
                guard += 1
                if guard > len(m) + 2:
                    raise ValueError("The mesh is not a closed manifold")
            faces.append(tuple(index[n] for n in cyc))
        return Poly(verts, faces)


def _face_info(P, f):
    pts = P.face_points(f)
    c = centroid(pts)
    n = unit(newell(pts))
    return pts, c, n


# --------------------------------------------------------------------------
# primitive operators
# --------------------------------------------------------------------------
def dual(P):
    left = [dict() for _ in P.verts]
    for i, f in enumerate(P.faces):
        v1 = f[-1]
        for v2 in f:
            left[v1][v2] = i
            v1 = v2
    # pole of each face plane with respect to a sphere of mean plane distance
    info = []
    for f in P.faces:
        pts, c, n = _face_info(P, f)
        d = dot(n, c)
        if d < 0:
            n = mul(n, -1.0)
            d = -d
        info.append((c, n, d))
    mean_d = sum(x[2] for x in info) / len(info)
    r2 = mean_d * mean_d
    fl = Flag()
    for i, (c, n, d) in enumerate(info):
        if d > 0.05 * mean_d:
            pos = mul(n, r2 / d)
        else:
            pos = c
        fl.new_v(("f", i), pos)
    for i, f in enumerate(P.faces):
        v1 = f[-1]
        for v2 in f:
            try:
                other = left[v2][v1]
            except KeyError:
                raise ValueError("The mesh is not a closed manifold")
            fl.new_flag(("v", v1), ("f", other), ("f", i))
            v1 = v2
    return fl.to_poly()


def ambo(P):
    fl = Flag()
    done = set()

    def mid(a, b):
        return ("m", a, b) if a < b else ("m", b, a)

    for i, f in enumerate(P.faces):
        n = len(f)
        for k in range(n):
            v1, v2, v3 = f[k - 1], f[k], f[(k + 1) % n]
            m12 = mid(v1, v2)
            if m12 not in done:
                done.add(m12)
                fl.new_v(m12, lerp(P.verts[v1], P.verts[v2], 0.5))
            fl.new_flag(("f", i), m12, mid(v2, v3))
            fl.new_flag(("v", v2), mid(v2, v3), m12)
    return fl.to_poly()


def truncate(P, t):
    fl = Flag()
    done = set()
    for f in P.faces:
        n = len(f)
        for k in range(n):
            a, b = f[k], f[(k + 1) % n]
            for x, y in ((a, b), (b, a)):
                if (x, y) not in done:
                    done.add((x, y))
                    fl.new_v(("e", x, y), lerp(P.verts[x], P.verts[y], t))
    for i, f in enumerate(P.faces):
        n = len(f)
        for k in range(n):
            v1, v2, v3 = f[k - 1], f[k], f[(k + 1) % n]
            fl.new_flag(("f", i), ("e", v1, v2), ("e", v2, v1))
            fl.new_flag(("f", i), ("e", v2, v1), ("e", v2, v3))
            fl.new_flag(("v", v2), ("e", v2, v3), ("e", v2, v1))
    return fl.to_poly()


def _safe_heights(P):
    """For each face the largest apex height (along its normal) that keeps the
    apex behind the planes of all neighbouring faces."""
    sign = 1.0 if core.signed_volume(P) >= 0 else -1.0
    planes = []
    for f in P.faces:
        pts = P.face_points(f)
        n = mul(unit(newell(pts)), sign)
        planes.append((centroid(pts), n))
    left = {}
    for i, f in enumerate(P.faces):
        m = len(f)
        for k in range(m):
            left[(f[k], f[(k + 1) % m])] = i
    out = []
    for i, f in enumerate(P.faces):
        c, n = planes[i]
        tmax = float("inf")
        m = len(f)
        for k in range(m):
            j = left.get((f[(k + 1) % m], f[k]))
            if j is None:
                continue
            cj, nj = planes[j]
            den = dot(nj, n)
            if den > 1e-9:
                t = dot(nj, sub(cj, c)) / den   # apex on the plane of face j
                if t > 0:
                    tmax = min(tmax, t)
        out.append((tmax, sign))
    return out


def _kis_once(P, heights):
    fl = Flag()
    for i, v in enumerate(P.verts):
        fl.new_v(("v", i), v)
    for i, f in enumerate(P.faces):
        pts, c, n = _face_info(P, f)
        fl.new_v(("a", i), add(c, mul(n, heights[i])))
        m = len(f)
        for k in range(m):
            v1, v2 = f[k], f[(k + 1) % m]
            tri = ("t", i, k)
            fl.new_flag(tri, ("v", v1), ("v", v2))
            fl.new_flag(tri, ("v", v2), ("a", i))
            fl.new_flag(tri, ("a", i), ("v", v1))
    return fl.to_poly()


def kis(P, h):
    """Kis with apex height h (in mean face radii).  On a convex solid the
    height is reduced when needed so that the result stays convex."""
    safe = _safe_heights(P)
    heights = []
    for i, f in enumerate(P.faces):
        pts, c, n = _face_info(P, f)
        r = sum(length(sub(p, c)) for p in pts) / len(pts)
        tmax, sign = safe[i]
        heights.append(sign * min(h * r, 0.85 * tmax))
    convex_in = core.convexity_defect(P) < 1e-6
    R = _kis_once(P, heights)
    if convex_in and h > 0:
        for _ in range(12):
            if core.convexity_defect(R) < 1e-9:
                break
            heights = [x * 0.75 for x in heights]
            R = _kis_once(P, heights)
    return R


def gyro(P):
    """Gyro.  Vertices keep their place; each face centre is lifted out of its
    face (like a low kis apex) so that the new pentagons are not flat."""
    safe = _safe_heights(P)
    fl = Flag()
    for i, v in enumerate(P.verts):
        fl.new_v(("v", i), v)
    for i, f in enumerate(P.faces):
        pts, c, n = _face_info(P, f)
        r = sum(length(sub(p, c)) for p in pts) / len(pts)
        tmax, sign = safe[i]
        fl.new_v(("c", i), add(c, mul(n, sign * min(0.3 * r, 0.5 * tmax))))
    done = set()
    for i, f in enumerate(P.faces):
        n = len(f)
        for k in range(n):
            v1, v2, v3 = f[k - 2], f[k - 1], f[k]
            if (v1, v2) not in done:
                done.add((v1, v2))
                fl.new_v(("g", v1, v2), lerp(P.verts[v1], P.verts[v2], 1.0 / 3.0))
            name = ("p", i, v1)
            fl.new_flag(name, ("c", i), ("g", v1, v2))
            fl.new_flag(name, ("g", v1, v2), ("g", v2, v1))
            fl.new_flag(name, ("g", v2, v1), ("v", v2))
            fl.new_flag(name, ("v", v2), ("g", v2, v3))
            fl.new_flag(name, ("g", v2, v3), ("c", i))
    return fl.to_poly()


# --------------------------------------------------------------------------
# composite operators and notation
# --------------------------------------------------------------------------
def apply_op(P, c, pr):
    if c == "d":
        r = dual(P)
    elif c == "a":
        r = ambo(P)
    elif c == "t":
        r = truncate(P, pr.trunc)
    elif c == "k":
        r = kis(P, pr.kis_height)
    elif c == "g":
        r = gyro(P)
    elif c == "j":
        return apply_op(apply_op(P, "a", pr), "d", pr)
    elif c == "n":
        return apply_op(apply_op(P, "t", pr), "d", pr)
    elif c == "z":
        return apply_op(apply_op(P, "k", pr), "d", pr)
    elif c == "e":
        return apply_op(apply_op(P, "a", pr), "a", pr)
    elif c == "b":
        return apply_op(apply_op(P, "a", pr), "t", pr)
    elif c == "o":
        return apply_op(apply_op(P, "j", pr), "j", pr)
    elif c == "m":
        return apply_op(apply_op(P, "j", pr), "k", pr)
    elif c == "s":
        return apply_op(apply_op(apply_op(P, "d", pr), "g", pr), "d", pr)
    else:
        raise ValueError("Unknown operator '%s'" % c)
    if len(r.verts) > pr.max_verts:
        raise ValueError("Too many vertices (limit %d)" % pr.max_verts)
    if pr.canon_each and c != "d":
        r = core.canonicalize(r, pr.canon_each, max_seconds=1.5)
    return normalize_radius(r)


def parse(text):
    """Return (seed_id or None, [operator letters in application order])."""
    s = "".join(text.split())
    seed = None
    if s and s[-1] in SEED_LETTERS:
        seed = SEED_LETTERS[s[-1]]
        s = s[:-1]
    valid = "".join(c for c, _ in OPERATORS)
    for ch in s:
        if ch not in valid:
            raise ValueError("Unknown symbol '%s' in the notation" % ch)
    return seed, list(reversed(s))
