# SPDX-License-Identifier: GPL-3.0-or-later
"""Turn a Poly into plain vertex/face lists for the three render modes.

Every function returns (verts, faces, material_indices) as plain Python
lists, so the geometry can be tested without Blender.
"""

import math
from .core import (add, sub, mul, dot, cross, unit, length, centroid, newell,
                   mean_edge_length)

MAX_FACE_MATERIALS = 12
STAR_OFFSET = MAX_FACE_MATERIALS     # star faces use the slots 12..23


def face_material(n_sides, star=False):
    k = min(max(n_sides - 3, 0), MAX_FACE_MATERIALS - 1)
    return k + STAR_OFFSET if star else k


# --------------------------------------------------------------------------
# star polygons {n/d}
# --------------------------------------------------------------------------
def _normal(pts):
    n = newell(pts)
    if length(n) > 1e-9:
        return unit(n)
    return unit(cross(sub(pts[1], pts[0]), sub(pts[2], pts[1])))


def face_density(pts):
    """Winding number d of the closed vertex cycle (1 for ordinary polygons)."""
    n = _normal(pts)
    m = len(pts)
    tot = 0.0
    for t in range(m):
        e1 = sub(pts[(t + 1) % m], pts[t])
        e2 = sub(pts[(t + 2) % m], pts[(t + 1) % m])
        tot += math.atan2(dot(cross(e1, e2), n), dot(e1, e2))
    return max(1, abs(int(round(tot / (2.0 * math.pi)))))


def face_kind(P, f):
    """(n, d): the face is the polygon {n/d}."""
    return len(f), face_density([P.verts[i] for i in f])


def kind_histogram(P):
    h = {}
    for f in P.faces:
        k = face_kind(P, f)
        h[k] = h.get(k, 0) + 1
    return h


def kind_text(h):
    parts = []
    for (n, d), c in sorted(h.items(), key=lambda kv: (kv[0][0] / kv[0][1], kv[0][0])):
        parts.append("%d\u00d7{%d/%d}" % (c, n, d) if d > 1 else "%d\u00d7{%d}" % (c, n))
    return ", ".join(parts)


def _winding(pt, poly):
    w = 0
    m = len(poly)
    x, y = pt
    for i in range(m):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % m]
        if y0 <= y:
            if y1 > y and (x1 - x0) * (y - y0) - (x - x0) * (y1 - y0) > 0:
                w += 1
        elif y1 <= y and (x1 - x0) * (y - y0) - (x - x0) * (y1 - y0) < 0:
            w -= 1
    return w


def star_outline(pts):
    """Outer outline of a self-crossing planar polygon as a list of 3D points
    (tips plus the crossing points), or None when the polygon is simple."""
    m = len(pts)
    n = _normal(pts)
    u, w = _basis(n)
    org = pts[0]
    p2 = [(dot(sub(p, org), u), dot(sub(p, org), w)) for p in pts]
    cuts = [[] for _ in range(m)]      # per edge: (t, x, y)
    found = False
    for i in range(m):
        ax, ay = p2[i]
        bx, by = p2[(i + 1) % m]
        rx, ry = bx - ax, by - ay
        for j in range(i + 2, m):
            if i == 0 and j == m - 1:
                continue
            cx, cy = p2[j]
            dx, dy = p2[(j + 1) % m]
            sx, sy = dx - cx, dy - cy
            den = rx * sy - ry * sx
            if abs(den) < 1e-12:
                continue
            t = ((cx - ax) * sy - (cy - ay) * sx) / den
            s = ((cx - ax) * ry - (cy - ay) * rx) / den
            e = 1e-7
            if e < t < 1 - e and e < s < 1 - e:
                found = True
                cuts[i].append((t, ax + t * rx, ay + t * ry))
                cuts[j].append((s, cx + s * sx, cy + s * sy))
    if not found:
        return None
    ids, coords = {}, []

    def node(x, y):
        k = (round(x * 1e6), round(y * 1e6))
        if k not in ids:
            ids[k] = len(coords)
            coords.append((x, y))
        return ids[k]

    segs = []
    for i in range(m):
        ax, ay = p2[i]
        bx, by = p2[(i + 1) % m]
        chain = [(0.0, ax, ay)] + sorted(cuts[i]) + [(1.0, bx, by)]
        for a, b in zip(chain[:-1], chain[1:]):
            segs.append((node(a[1], a[2]), node(b[1], b[2])))
    size = max(max(abs(c) for xy in p2 for c in xy), 1e-9)
    eps = 1e-5 * size
    adj = {}
    for a, b in segs:
        if a == b:
            continue
        (ax, ay), (bx, by) = coords[a], coords[b]
        mx, my = 0.5 * (ax + bx), 0.5 * (ay + by)
        dx, dy = bx - ax, by - ay
        ln = math.hypot(dx, dy)
        nx, ny = -dy / ln, dx / ln
        w1 = _winding((mx + nx * eps, my + ny * eps), p2)
        w2 = _winding((mx - nx * eps, my - ny * eps), p2)
        if (w1 != 0) != (w2 != 0):
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
    if not adj:
        return None
    start = min(adj)
    cyc = [start]
    prev, cur = None, start
    for _ in range(len(adj) + 2):
        nxt = [x for x in adj[cur] if x != prev]
        if not nxt:
            break
        nxt = nxt[0]
        if nxt == start:
            break
        cyc.append(nxt)
        prev, cur = cur, nxt
    if len(cyc) < 3:
        return None
    out = [add(org, add(mul(u, coords[i][0]), mul(w, coords[i][1]))) for i in cyc]
    # same orientation as the original (net) face normal
    if dot(newell(out), newell(pts)) < 0:
        out.reverse()
    return out


def render_faces(P):
    """Return (verts, faces, mats) where star faces are replaced by their
    outline.  verts begins with P.verts."""
    verts = [tuple(v) for v in P.verts]
    key = {}
    for i, v in enumerate(verts):
        key[(round(v[0] * 1e6), round(v[1] * 1e6), round(v[2] * 1e6))] = i
    faces, mats = [], []
    for f in P.faces:
        pts = [P.verts[i] for i in f]
        out = star_outline(pts) if len(f) >= 5 and face_density(pts) > 1 else None
        if out is None:
            faces.append(tuple(f))
            mats.append(face_material(len(f)))
            continue
        idx = []
        for p in out:
            k = (round(p[0] * 1e6), round(p[1] * 1e6), round(p[2] * 1e6))
            i = key.get(k)
            if i is None:
                i = len(verts)
                verts.append(tuple(p))
            idx.append(i)
        faces.append(tuple(idx))
        mats.append(face_material(len(f), True))
    return verts, faces, mats


# --------------------------------------------------------------------------
def mesh_solid(P):
    return render_faces(P)


# --------------------------------------------------------------------------
_PHI = (1.0 + math.sqrt(5.0)) / 2.0
_ICO_V = [(-1, _PHI, 0), (1, _PHI, 0), (-1, -_PHI, 0), (1, -_PHI, 0),
          (0, -1, _PHI), (0, 1, _PHI), (0, -1, -_PHI), (0, 1, -_PHI),
          (_PHI, 0, -1), (_PHI, 0, 1), (-_PHI, 0, -1), (-_PHI, 0, 1)]
_ICO_F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
          (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
          (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
          (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
_sphere_cache = {}


def unit_sphere(detail):
    """Geodesic sphere (radius 1), outward-facing triangles."""
    detail = max(0, min(int(detail), 4))
    if detail in _sphere_cache:
        return _sphere_cache[detail]
    verts = [unit(v) for v in _ICO_V]
    faces = list(_ICO_F)
    for _ in range(detail):
        cache = {}

        def mid(a, b):
            key = (a, b) if a < b else (b, a)
            if key not in cache:
                cache[key] = len(verts)
                verts.append(unit(add(verts[a], verts[b])))
            return cache[key]

        new = []
        for a, b, c in faces:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            new += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        faces = new
    _sphere_cache[detail] = (verts, faces)
    return verts, faces


def _basis(d):
    a = (1.0, 0.0, 0.0) if abs(d[0]) < 0.9 else (0.0, 1.0, 0.0)
    u = unit(cross(d, a))
    w = cross(d, u)
    return u, w


def edges_solid(P, edge_r, vert_r, sides=8, detail=2):
    """Tubes along the edges, spheres on the vertices.
    edge_r / vert_r are fractions of the mean edge length (vert_r 0: no balls)."""
    unit_len = mean_edge_length(P)
    rad = edge_r * unit_len
    vrad = vert_r * unit_len
    sides = max(3, int(sides))
    verts, faces, mats = [], [], []
    caps = vrad < rad * 1.001
    for a, b in P.edge_list():
        pa, pb = P.verts[a], P.verts[b]
        d = sub(pb, pa)
        L = length(d)
        if L < 1e-9:
            continue
        d = mul(d, 1.0 / L)
        u, w = _basis(d)
        base = len(verts)
        for end in (pa, pb):
            for k in range(sides):
                ang = 2.0 * math.pi * k / sides
                off = add(mul(u, math.cos(ang) * rad), mul(w, math.sin(ang) * rad))
                verts.append(add(end, off))
        for k in range(sides):
            k2 = (k + 1) % sides
            faces.append((base + k, base + k2, base + sides + k2, base + sides + k))
            mats.append(0)
        if caps:
            faces.append(tuple(reversed(range(base, base + sides))))
            mats.append(0)
            faces.append(tuple(range(base + sides, base + 2 * sides)))
            mats.append(0)
    if vrad > 1e-9:
        sv, sf = unit_sphere(detail)
        for p in P.verts:
            base = len(verts)
            for v in sv:
                verts.append((p[0] + v[0] * vrad, p[1] + v[1] * vrad, p[2] + v[2] * vrad))
            for f in sf:
                faces.append((f[0] + base, f[1] + base, f[2] + base))
                mats.append(1)
    return verts, faces, mats


# --------------------------------------------------------------------------
def _inset(pts, n, d):
    """Offset a planar polygon inwards by d (mitred corners)."""
    m = len(pts)
    ins = []
    for i in range(m):
        e = unit(sub(pts[(i + 1) % m], pts[i]))
        ins.append(unit(cross(n, e)))
    out = []
    for i in range(m):
        m0, m1 = ins[i - 1], ins[i]
        k = 1.0 + dot(m0, m1)
        if k < 0.25:
            k = 0.25
        out.append(add(pts[i], mul(add(m0, m1), d / k)))
    return out


def panels_solid(P, gap=0.1, thick=0.1):
    """One slab per face.  gap and thick are fractions of the mean edge length."""
    unit_len = mean_edge_length(P)
    g = 0.5 * gap * unit_len
    t = thick * unit_len
    verts, faces, mats = [], [], []
    for f in P.faces:
        pts = [P.verts[i] for i in f]
        star = len(f) >= 5 and face_density(pts) > 1
        out = star_outline(pts) if star else None
        mat = face_material(len(f), out is not None)
        if out is not None:
            pts = out
        n = _normal(pts)
        c = centroid(pts)
        m = len(pts)
        if out is not None:
            # concave outline: a small offset relative to its shortest side
            inr = 0.35 * min(length(sub(pts[(i + 1) % m], pts[i])) for i in range(m))
        else:
            # keep the offset smaller than the smallest in-radius
            inr = min(abs(dot(sub(c, pts[i]), unit(cross(n, unit(sub(pts[(i + 1) % m], pts[i]))))))
                      for i in range(m))
        d = min(g, 0.9 * inr)
        top = _inset(pts, n, d) if d > 1e-9 else pts
        base = len(verts)
        verts.extend(top)
        if t > 1e-9:
            down = mul(n, -t)
            verts.extend(add(p, down) for p in top)
            faces.append(tuple(range(base, base + m)))
            faces.append(tuple(range(base + 2 * m - 1, base + m - 1, -1)))
            mats += [mat, mat]
            for i in range(m):
                j = (i + 1) % m
                faces.append((base + i, base + m + i, base + m + j, base + j))
                mats.append(mat)
        else:
            faces.append(tuple(range(base, base + m)))
            mats.append(mat)
    return verts, faces, mats
