# SPDX-License-Identifier: GPL-3.0-or-later
"""The 75 uniform polyhedra plus prisms and antiprisms (no Blender dependency).

Reflective solids come from the Wythoff construction with a general Schwarz
triangle (p q r), fractions allowed, so star polygons {n/d} appear on their
own.  The 19 solids that no single Wythoff vertex gives (snubs and a few
special ones) are stored in uniform_data.  Every solid has edge length 1.
"""

import math
from .core import (Poly, add, sub, mul, dot, cross, unit, length, newell,
                   centroid, orient_outward, mean_edge_length, scaled)
from .uniform_data import CATALOG, DATA

FAMILIES = [
    ("PLATONIC", "Platonic solids"),
    ("ARCHIMEDEAN", "Archimedean solids"),
    ("KEPLER", "Kepler-Poinsot solids"),
    ("STAR", "Uniform star polyhedra"),
    ("PRISM", "Prisms and antiprisms"),
]
_FAM_INDEX = {"PLATONIC": "PLATONIC", "ARCHIMEDEAN": "ARCHIMEDEAN",
              "KEPLER": "KEPLER", "STAR": "STAR"}

_INFO = {row[0]: row for row in CATALOG}
SOLIDS = [(row[0], row[1]) for row in CATALOG] + [("prism", "Prism"), ("antiprism", "Antiprism")]
SOLID_NAMES = dict(SOLIDS)
SOLID_FAMILY = {row[0]: row[2] for row in CATALOG}
SOLID_FAMILY["prism"] = SOLID_FAMILY["antiprism"] = "PRISM"


def solids_in_family(family):
    return [(i, n) for i, n in SOLIDS if SOLID_FAMILY[i] == family]


def is_convex(solid_id):
    """Conway operators make sense only on the convex solids."""
    return SOLID_FAMILY.get(solid_id) in ("PLATONIC", "ARCHIMEDEAN", "PRISM")


# --------------------------------------------------------------------------
# small 3x3 linear algebra
# --------------------------------------------------------------------------
def _mat_vec(m, v):
    return (m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
            m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
            m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2])


def _mat_mul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3))
                 for i in range(3))


def _mat_key(m):
    return tuple(int(round(m[i][j] * 1e4)) for i in range(3) for j in range(3))


def _vec_key(v):
    return (int(round(v[0] * 1e4)), int(round(v[1] * 1e4)), int(round(v[2] * 1e4)))


def _reflection(n):
    return tuple(tuple((1.0 if i == j else 0.0) - 2.0 * n[i] * n[j] for j in range(3))
                 for i in range(3))


def _cholesky(g):
    n = 3
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                L[i][j] = math.sqrt(g[i][i] - s)
            else:
                L[i][j] = (g[i][j] - s) / L[j][j]
    return L


def _inverse3(m):
    a, b, c = m[0]
    d, e, f = m[1]
    g, h, i = m[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return [[(e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det],
            [(f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det],
            [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det]]


def _closure(gens):
    ident = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    elems = {_mat_key(ident): ident}
    queue = [ident]
    while queue:
        m = queue.pop()
        for g in gens:
            n = _mat_mul(g, m)
            k = _mat_key(n)
            if k not in elems:
                elems[k] = n
                queue.append(n)
    return list(elems.values())


# --------------------------------------------------------------------------
_IDENT = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
_IDKEY = _mat_key(_IDENT)


def _closure_limited(gens, limit=130):
    elems = {_IDKEY: _IDENT}
    queue = [_IDENT]
    while queue:
        m = queue.pop()
        for g in gens:
            n = _mat_mul(g, m)
            k = _mat_key(n)
            if k not in elems:
                elems[k] = n
                queue.append(n)
                if len(elems) > limit:
                    return None
    return list(elems.values())


def wythoff(p, q, r, rings):
    """Wythoff construction for the Schwarz triangle (p q r); p, q, r may be
    fractions.  rings: which of the three mirrors carry a ring.  Faces can be
    star polygons (the vertex cycle winds several times round the centre)."""
    cab = math.cos(math.pi / r)
    cac = math.cos(math.pi / q)
    cbc = math.cos(math.pi / p)
    gram = [[1, -cab, -cac], [-cab, 1, -cbc], [-cac, -cbc, 1]]
    N = [tuple(row) for row in _cholesky(gram)]
    ginv = _inverse3(gram)
    duals = []
    for i in range(3):
        v = (0.0, 0.0, 0.0)
        for k in range(3):
            v = add(v, mul(N[k], ginv[i][k]))
        duals.append(v)
    pt = (0.0, 0.0, 0.0)
    for i in range(3):
        if rings[i]:
            pt = add(pt, duals[i])
    pt = unit(pt)
    R = [_reflection(n) for n in N]
    group = _closure_limited(R)
    if group is None:
        raise ValueError("infinite group")
    index, verts = {}, []
    for g in group:
        v = _mat_vec(g, pt)
        k = _vec_key(v)
        if k not in index:
            index[k] = len(verts)
            verts.append(v)

    def find(v):
        k = _vec_key(v)
        if k in index:
            return index[k]
        best, bi = 1e9, 0
        for i, w in enumerate(verts):
            d = length(sub(v, w))
            if d < best:
                best, bi = d, i
        return bi

    perms = [[find(_mat_vec(g, v)) for v in verts] for g in group]
    faces, seen = [], set()
    for i in range(3):
        j, k = [x for x in range(3) if x != i]
        cyc = [find(pt)]
        g = _IDENT
        for step in range(1, 400):
            g = _mat_mul(g, R[j if step % 2 == 1 else k])
            if _mat_key(g) == _IDKEY:
                break
            cyc.append(find(_mat_vec(g, pt)))
        c2 = [cyc[0]]
        for x in cyc[1:]:
            if x != c2[-1]:
                c2.append(x)
        while len(c2) > 1 and c2[0] == c2[-1]:
            c2.pop()
        if len(c2) < 3:
            continue
        for perm in perms:
            f = [perm[v] for v in c2]
            m = len(f)
            edges = frozenset((min(f[t], f[(t + 1) % m]), max(f[t], f[(t + 1) % m]))
                              for t in range(m))
            if edges in seen:
                continue
            seen.add(edges)
            faces.append(tuple(f))
    P = Poly(verts, faces)
    return scaled(P, 1.0 / mean_edge_length(P))


def orient_faces(P):
    """Turn every face so that its normal looks away from the centre.  Faces
    through the centre (the hemi faces) keep their orientation."""
    faces = []
    for f in P.faces:
        pts = P.face_points(f)
        n = newell(pts)
        ln = length(n)
        if ln > 1e-9:
            d = dot(n, centroid(pts)) / ln
            if d < -1e-6:
                f = tuple(reversed(f))
        faces.append(f)
    return Poly(P.verts, faces)


def prism(n):
    r = 1.0 / (2.0 * math.sin(math.pi / n))
    verts = []
    for z in (0.5, -0.5):
        for i in range(n):
            a = 2.0 * math.pi * i / n
            verts.append((r * math.cos(a), r * math.sin(a), z))
    faces = [tuple(range(n)), tuple(range(2 * n - 1, n - 1, -1))]
    for i in range(n):
        j = (i + 1) % n
        faces.append((i, i + n, j + n, j))
    return orient_outward(Poly(verts, faces))


def antiprism(n):
    r = 1.0 / (2.0 * math.sin(math.pi / (2.0 * n)))
    # circumradius for edge 1 of the n-gon is 1/(2 sin(pi/n)); the lateral
    # edges give the height
    r = 1.0 / (2.0 * math.sin(math.pi / n))
    h2 = 1.0 - 2.0 * r * r * (1.0 - math.cos(math.pi / n))
    h = math.sqrt(max(h2, 1e-12))
    verts = []
    for i in range(n):
        a = 2.0 * math.pi * i / n
        verts.append((r * math.cos(a), r * math.sin(a), h / 2.0))
    for i in range(n):
        a = 2.0 * math.pi * (i + 0.5) / n
        verts.append((r * math.cos(a), r * math.sin(a), -h / 2.0))
    faces = [tuple(range(n)), tuple(range(2 * n - 1, n - 1, -1))]
    for i in range(n):
        j = (i + 1) % n
        faces.append((i, n + i, j))
        faces.append((n + i, n + j, j))
    return orient_outward(Poly(verts, faces))


_cache = {}


def build_solid(solid_id, n_sides=5):
    if solid_id == "prism":
        return prism(max(3, int(n_sides)))
    if solid_id == "antiprism":
        return antiprism(max(3, int(n_sides)))
    if solid_id not in _INFO:
        raise ValueError("Unknown solid '%s'" % solid_id)
    if solid_id not in _cache:
        _sid, _name, _fam, kind, tri, rings = _INFO[solid_id]
        if kind == "W":
            p, q, r = [a / b for a, b in tri]
            P = wythoff(p, q, r, rings)
        else:
            verts, faces = DATA[solid_id]
            P = Poly(verts, faces)
        _cache[solid_id] = orient_faces(P)
    P = _cache[solid_id]
    return Poly(P.verts, P.faces)
