# SPDX-License-Identifier: GPL-3.0-or-later
"""Basic geometry helpers and the Poly container (no Blender dependency)."""

import math
import time


# --------------------------------------------------------------------------
# tiny vector helpers (tuples of 3 floats)
# --------------------------------------------------------------------------
def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def mul(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def length(a):
    return math.sqrt(dot(a, a))


def unit(a):
    n = length(a)
    return mul(a, 1.0 / n) if n > 1e-12 else a


def lerp(a, b, t):
    return (a[0] + (b[0] - a[0]) * t,
            a[1] + (b[1] - a[1]) * t,
            a[2] + (b[2] - a[2]) * t)


def centroid(pts):
    n = float(len(pts))
    return (sum(p[0] for p in pts) / n,
            sum(p[1] for p in pts) / n,
            sum(p[2] for p in pts) / n)


def newell(pts):
    """Unnormalised polygon normal (Newell's method)."""
    nx = ny = nz = 0.0
    n = len(pts)
    for i in range(n):
        a = pts[i]
        b = pts[(i + 1) % n]
        nx += (a[1] - b[1]) * (a[2] + b[2])
        ny += (a[2] - b[2]) * (a[0] + b[0])
        nz += (a[0] - b[0]) * (a[1] + b[1])
    return (nx, ny, nz)


# --------------------------------------------------------------------------
# polyhedron container
# --------------------------------------------------------------------------
class Poly:
    """Vertices (xyz tuples) and faces (tuples of vertex indices)."""

    __slots__ = ("verts", "faces")

    def __init__(self, verts, faces):
        self.verts = [tuple(float(c) for c in v) for v in verts]
        self.faces = [tuple(int(i) for i in f) for f in faces]

    def edge_list(self):
        seen = set()
        for f in self.faces:
            n = len(f)
            for i in range(n):
                a, b = f[i], f[(i + 1) % n]
                seen.add((a, b) if a < b else (b, a))
        return sorted(seen)

    def stats(self):
        return len(self.verts), len(self.edge_list()), len(self.faces)

    def face_histogram(self):
        h = {}
        for f in self.faces:
            h[len(f)] = h.get(len(f), 0) + 1
        return dict(sorted(h.items()))

    def face_points(self, f):
        return [self.verts[i] for i in f]


def mean_radius(P):
    return sum(length(v) for v in P.verts) / len(P.verts)


def mean_edge_length(P):
    edges = P.edge_list()
    if not edges:
        return 1.0
    return sum(length(sub(P.verts[a], P.verts[b])) for a, b in edges) / len(edges)


def scaled(P, s):
    return Poly([mul(v, s) for v in P.verts], P.faces)


def normalize_radius(P):
    r = mean_radius(P)
    return scaled(P, 1.0 / r) if r > 1e-12 else P


def recentre(P):
    c = centroid(P.verts)
    return Poly([sub(v, c) for v in P.verts], P.faces)


def orient_outward(P):
    """Reverse faces whose normal points to the centre (valid for convex solids)."""
    c = centroid(P.verts)
    faces = []
    for f in P.faces:
        pts = P.face_points(f)
        n = newell(pts)
        if dot(n, sub(centroid(pts), c)) < 0:
            f = tuple(reversed(f))
        faces.append(f)
    return Poly(P.verts, faces)


def scale_to(P, mode, size):
    """mode 'EDGE': mean edge length = size; 'RADIUS': farthest vertex = size."""
    if mode == 'EDGE':
        cur = mean_edge_length(P)
    else:
        cur = max(length(v) for v in P.verts)
    return scaled(P, size / cur) if cur > 1e-12 else P


# --------------------------------------------------------------------------
# canonicalisation (planar faces, edges tangent to a common sphere)
# --------------------------------------------------------------------------
def _tangent_point(a, b):
    d = sub(b, a)
    dd = dot(d, d)
    if dd < 1e-18:
        return a
    t = -dot(a, d) / dd
    return add(a, mul(d, t))


def signed_volume(P):
    v = 0.0
    for f in P.faces:
        a = P.verts[f[0]]
        for k in range(1, len(f) - 1):
            v += dot(a, cross(P.verts[f[k]], P.verts[f[k + 1]]))
    return v / 6.0


def convexity_defect(P):
    """Largest local convexity violation, relative to the mean edge length.

    For every edge the vertices of the two neighbouring faces must lie behind
    the plane of the other face.  0 means locally convex; faces are assumed to
    be oriented consistently."""
    sign = 1.0 if signed_volume(P) >= 0 else -1.0
    planes = []
    for f in P.faces:
        pts = [P.verts[i] for i in f]
        n = unit(newell(pts))
        n = mul(n, sign)
        planes.append((n, dot(n, centroid(pts))))
    left = {}
    for i, f in enumerate(P.faces):
        m = len(f)
        for k in range(m):
            left[(f[k], f[(k + 1) % m])] = i
    scale = mean_edge_length(P)
    worst = 0.0
    # every face must look away from the centre (the solid contains the origin)
    for n, d in planes:
        if d < 0.02 * scale:
            worst = max(worst, 0.02 * scale - d + 0.1 * scale)
    for i, f in enumerate(P.faces):
        m = len(f)
        for k in range(m):
            j = left.get((f[(k + 1) % m], f[k]))
            if j is None:
                continue
            n, d = planes[i]
            for w in P.faces[j]:
                x = dot(n, P.verts[w]) - d
                if x > worst:
                    worst = x
    if scale != scale or worst != worst:
        return float("inf")
    return worst / scale if scale > 1e-12 else float("inf")


def _hart_step(verts, edges, faces, deg=None, damp=1.0):
    new = [list(v) for v in verts]
    for a, b in edges:
        t = _tangent_point(verts[a], verts[b])
        c = mul(t, 0.5 * (1.0 - length(t)) * damp)
        for i in (a, b):
            w = 1.0 if deg is None else 3.0 / max(deg[i], 3)
            new[i][0] += c[0] * w
            new[i][1] += c[1] * w
            new[i][2] += c[2] * w
    verts = [tuple(v) for v in new]
    tp = [_tangent_point(verts[a], verts[b]) for a, b in edges]
    c = centroid(tp)
    verts = [sub(v, c) for v in verts]
    acc = [[0.0, 0.0, 0.0] for _ in verts]
    cnt = [0] * len(verts)
    for f in faces:
        pts = [verts[i] for i in f]
        n = unit(newell(pts))
        cen = centroid(pts)
        for i in f:
            d = dot(sub(cen, verts[i]), n)
            acc[i][0] += n[0] * d
            acc[i][1] += n[1] * d
            acc[i][2] += n[2] * d
            cnt[i] += 1
    return [add(v, mul(tuple(acc[i]), 1.0 / cnt[i])) if cnt[i] else v
            for i, v in enumerate(verts)]


def canonicalize(P, iterations=100, tol=1e-9, max_seconds=5.0):
    """Iterative canonical form: tangent edges, centred, planar faces.

    The steps are damped by the vertex valence, which keeps the iteration
    stable on pointed solids.  Every few steps the local convexity of the
    result is measured and the best state seen is returned, so a run that
    drifts into a self-intersecting shape never replaces a good one.  When the
    requested number of steps leaves the solid still slightly non-convex, the
    iteration goes on (up to 6 times as many steps, within max_seconds)."""
    edges = P.edge_list()
    faces = P.faces
    verts = [tuple(v) for v in P.verts]
    if not edges:
        return P
    mean_t = sum(length(_tangent_point(verts[a], verts[b])) for a, b in edges) / len(edges)
    if mean_t > 1e-9:
        verts = [mul(v, 1.0 / mean_t) for v in verts]
    deg = [0] * len(verts)
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
    best = Poly(verts, faces)
    best_d = convexity_defect(best)
    n_it = max(1, iterations)
    check = max(5, n_it // 12)
    t0 = time.perf_counter()
    it = 0
    while True:
        old = verts
        verts = _hart_step(verts, edges, faces, deg)
        it += 1
        change = max(length(sub(a, b)) for a, b in zip(old, verts))
        if change != change:        # NaN: the iteration broke down
            break
        last = it >= n_it
        if it % check == 0 or change < tol or last:
            d = convexity_defect(Poly(verts, faces))
            if d <= best_d + 1e-12:
                best, best_d = Poly(verts, faces), d
        if change < tol:
            break
        if last:
            # carry on only while the solid is still visibly non-convex
            if best_d <= 2e-3 or it >= 6 * n_it or time.perf_counter() - t0 > max_seconds:
                break
            n_it = min(6 * iterations, it + check)
    return best
