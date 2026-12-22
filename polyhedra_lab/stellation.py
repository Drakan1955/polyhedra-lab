# SPDX-License-Identifier: GPL-3.0-or-later
"""Stellations of a convex polyhedron (no Blender dependency).

Method (Miller's rules, as used by Coxeter, Du Val, Flather and Petrie, 1938)
--------------------------------------------------------------------------
1. The face planes of P cut space into convex cells.  Only the bounded cells
   matter; they are found by walking from the core across 2D facets.  A cell is
   identified by its sign vector: the set of planes it lies outside of (a bit
   mask), so the core is 0 and crossing plane i flips bit i.
2. The cells are grouped into orbits under the rotation group G+ of P (rules
   ii-iii: the same parts in every plane, with the symmetry of the face).
   A stellation is a non-empty union of orbits such that
     (a) no excluded cell is shut in: every empty bounded cell can be reached
         from outside through empty cells (rule iv: every face part is on the
         outside).  A set with closed cavities is the same solid as the set
         with the cavities filled, so only the filled form is kept;
     (b) the parts cannot be split into two sets that each make a solid with
         the full symmetry of the whole (rule v): the face-connected pieces of
         the set form one single orbit under the symmetry group of the set.
         An enantiomorphic pair with no common part is therefore allowed.
   Mirror images are counted once; .symmetric is False for the chiral ones.
   Pieces may touch only along edges or corners (several of the 59 icosahedra
   do), so "connected to the core" is NOT required: the core may be empty.
3. The surface of a stellation is made of the facets between a filled and an
   empty cell, oriented towards the empty side; facets of the same plane and
   orientation that share edges are merged into one polygon when the merged
   region is a simple polygon, and straight-through vertices that no other
   face needs are dropped.

Public API
----------
StellationEnumerator(P, name=None, limit=None, merge=True, max_candidates=None,
                     include_main=True)
    .run()          generator yielding progress floats 0..1 (for a modal timer;
                    no step takes more than about 0.5 s, even for the snub
                    dodecahedron)
    .results        list of Stellation, sorted, original first (after run)
    .exhaustive     True when every stellation was listed
    .orbit_count, .cell_count, .plane_count, .candidates_checked, .pattern
stellations(P, limit=None, name=None, merge=True) -> list of Stellation
count_stellations(P) -> (total, symmetric, chiral)
main_sequence(P, name=None, merge=True) -> list of Stellation (core + layers)

Every subset of the cell orbits is tested, in increasing order of its bit mask
(orbits are numbered from the core outwards).  With up to
FULL_ENUMERATION_MAX_ORBITS orbits that is exhaustive (all Platonic solids and
the truncated tetrahedron, cuboctahedron, truncated octahedron, truncated cube).
The other Archimedean solids have 50 to 1940 orbits and billions of
stellations (R. Webb's enumeration), so the search stops at `limit`
(DEFAULT_LIMIT when none is given): it lists the stellations made of the inner
orbits, and then, if include_main, the main sequence (core plus complete
layers) is appended, so a limited result can hold a few more than `limit`.
"""

import math
from .core import Poly, sub, dot, cross, length, unit, centroid, newell

_EPS = 1e-8
_MAX_SUBSETS_STEP = 4000      # subsets tested between two progress yields
FULL_ENUMERATION_MAX_ORBITS = 16   # above this, 2^orbits subsets: use a limit
DEFAULT_LIMIT = 200                # limit applied automatically above that


class Stellation:
    __slots__ = ("poly", "cells", "label", "symmetric")

    def __init__(self, poly, cells, label, symmetric=True):
        self.poly = poly
        self.cells = tuple(cells)
        self.label = label
        self.symmetric = symmetric


# --------------------------------------------------------------------------
# small linear algebra
# --------------------------------------------------------------------------
def _det3(a, b, c):
    return dot(a, cross(b, c))


def _solve3(n1, d1, n2, d2, n3, d3):
    """Point on three planes n.x = d (None when they do not meet in a point)."""
    det = _det3(n1, n2, n3)
    if abs(det) < 1e-9:
        return None
    c23 = cross(n2, n3)
    c31 = cross(n3, n1)
    c12 = cross(n1, n2)
    return tuple((d1 * c23[k] + d2 * c31[k] + d3 * c12[k]) / det for k in range(3))


def _mat_from_cols(a, b, c):
    return ((a[0], b[0], c[0]), (a[1], b[1], c[1]), (a[2], b[2], c[2]))


def _mat_inv(m):
    a, b, c = m[0]
    d, e, f = m[1]
    g, h, i = m[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if abs(det) < 1e-12:
        return None
    return (((e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det),
            ((f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det),
            ((d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det))


def _mat_mul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3))
                 for i in range(3))


def _mat_vec(m, v):
    return (m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
            m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
            m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2])


def _mat_det(m):
    return _det3(m[0], m[1], m[2])


def _key(v, scale):
    s = 1e5 / scale
    return (int(round(v[0] * s)), int(round(v[1] * s)), int(round(v[2] * s)))


# --------------------------------------------------------------------------
# symmetry group of a convex polyhedron
# --------------------------------------------------------------------------
def symmetry_group(P):
    """All orthogonal matrices that map the vertex set of P onto itself
    (P centred at the origin)."""
    verts = P.verts
    scale = max(length(v) for v in verts)
    vkeys = set(_key(v, scale) for v in verts)
    nbrs = [set() for _ in verts]
    for a, b in P.edge_list():
        nbrs[a].add(b)
        nbrs[b].add(a)
    # reference frame: vertex 0 and two of its neighbours
    a0 = 0
    ref = None
    nb = sorted(nbrs[a0])
    for i in range(len(nb)):
        for j in range(len(nb)):
            if i != j:
                m = _mat_from_cols(verts[a0], verts[nb[i]], verts[nb[j]])
                if abs(_mat_det(m)) > 1e-6 * scale ** 3:
                    ref = (nb[i], nb[j], m)
                    break
        if ref:
            break
    if ref is None:
        return [((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))]
    b0, c0, mref = ref
    inv = _mat_inv(mref)
    r0 = length(verts[a0])
    lab = length(sub(verts[b0], verts[a0]))
    lac = length(sub(verts[c0], verts[a0]))
    lbc = length(sub(verts[c0], verts[b0]))
    tol = 1e-6 * scale
    group = {}
    for a in range(len(verts)):
        if abs(length(verts[a]) - r0) > tol:
            continue
        for b in nbrs[a]:
            if abs(length(sub(verts[b], verts[a])) - lab) > tol:
                continue
            for c in nbrs[a]:
                if c == b or abs(length(sub(verts[c], verts[a])) - lac) > tol:
                    continue
                if abs(length(sub(verts[c], verts[b])) - lbc) > tol:
                    continue
                m = _mat_mul(_mat_from_cols(verts[a], verts[b], verts[c]), inv)
                # orthogonal?
                ok = True
                for i in range(3):
                    for j in range(3):
                        s = sum(m[i][k] * m[j][k] for k in range(3))
                        if abs(s - (1.0 if i == j else 0.0)) > 1e-6:
                            ok = False
                if not ok:
                    continue
                if all(_key(_mat_vec(m, v), scale) in vkeys for v in verts):
                    group[tuple(int(round(x * 1e5)) for row in m for x in row)] = m
    return list(group.values())


# --------------------------------------------------------------------------
# the stellation pattern: cells of the face-plane arrangement
# --------------------------------------------------------------------------
class Pattern:
    """Bounded cells of the arrangement of the face planes of P and their
    symmetry orbits.  Fill it by iterating Pattern(P).build() (a generator of
    progress values 0..1)."""

    def __init__(self, P):
        c = centroid(P.verts)
        self.offset = c
        self.P = Poly([sub(v, c) for v in P.verts], P.faces)
        self.scale = max(length(v) for v in self.P.verts)
        self.planes = []          # (unit normal, distance), distance > 0
        self.verts = []           # arrangement vertices (inside the box)
        self.vpos = []            # bit mask of planes the vertex is outside of
        self.vbox = []            # True when the vertex lies on the box
        self.cells = []           # sign masks of the bounded cells
        self.cell_index = {}      # mask -> index
        self.cell_verts = []      # vertex indices of each bounded cell
        self.facets = []          # per cell: list of (plane, neighbour, polygon)
        self.group = []
        self.rotations = []
        self.mirror = None        # one improper symmetry, or None (chiral P)
        self.orbits = []          # list of lists of cell indices
        self.cell_orbit = []
        self.orbit_adj = []       # bit mask of adjacent orbits
        self.orbit_out = []       # True when the orbit touches the outside
        self.rot_cell_perm = []   # per rotation: list cell -> cell
        self.mirror_orbit_perm = None

    # ------------------------------------------------------------------
    def build(self):
        P = self.P
        seen = {}
        for f in P.faces:
            pts = P.face_points(f)
            n = unit(newell(pts))
            d = dot(n, centroid(pts))
            if d < 0:
                n, d = (-n[0], -n[1], -n[2]), -d
            k = _key((n[0] * d, n[1] * d, n[2] * d), self.scale)
            if k not in seen:
                seen[k] = len(self.planes)
                self.planes.append((n, d))
        if any(d < 1e-6 * self.scale for n, d in self.planes):
            raise ValueError("The solid must be convex and contain its centre")
        nf = len(self.planes)
        yield 0.02
        # group and its action on the planes
        self.group = symmetry_group(P)
        self.rotations = [m for m in self.group if _mat_det(m) > 0]
        improper = [m for m in self.group if _mat_det(m) < 0]
        self.mirror = improper[0] if improper else None
        pkey = {_key(_plane_point(n, d), self.scale): i for i, (n, d) in enumerate(self.planes)}

        def plane_perm(m):
            out = []
            for n, d in self.planes:
                k = _key(_plane_point(_mat_vec(m, n), d), self.scale)
                if k not in pkey:
                    raise ValueError("symmetry does not map the planes")
                out.append(pkey[k])
            return out

        rot_pperm = [plane_perm(m) for m in self.rotations]
        mir_pperm = plane_perm(self.mirror) if self.mirror is not None else None
        yield 0.05
        # arrangement vertices: face planes plus a bounding box
        pts = []
        for i in range(nf):
            ni, di = self.planes[i]
            for j in range(i + 1, nf):
                nj, dj = self.planes[j]
                for k in range(j + 1, nf):
                    nk, dk = self.planes[k]
                    p = _solve3(ni, di, nj, dj, nk, dk)
                    if p is not None:
                        pts.append(p)
            if i % 4 == 0:
                yield 0.05 + 0.15 * i / nf
        big = max([length(p) for p in pts] + [self.scale])
        box = 2.0 * big + 1.0
        axes = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0),
                (-1.0, 0.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, -1.0))
        allplanes = list(self.planes) + [(a, box) for a in axes]
        for i in range(nf):
            ni, di = self.planes[i]
            for j in range(i + 1, nf):
                nj, dj = self.planes[j]
                for a in range(6):
                    p = _solve3(ni, di, nj, dj, axes[a], box)
                    if p is not None:
                        pts.append(p)
            for a in range(6):
                for b in range(a + 1, 6):
                    p = _solve3(ni, di, axes[a], box, axes[b], box)
                    if p is not None:
                        pts.append(p)
        for sx in (-box, box):
            for sy in (-box, box):
                for sz in (-box, box):
                    pts.append((sx, sy, sz))
        # each vertex is identified by the set of planes through it, which is
        # robust also for the far vertices of nearly parallel planes
        boxbits = ((1 << 6) - 1) << nf
        facebits = (1 << nf) - 1
        index = {}
        zlist = []
        npts = len(pts)
        for q, p in enumerate(pts):
            if q % 3000 == 2999:
                yield 0.2 + 0.05 * q / npts
            eps = _EPS * (self.scale + length(p))
            pos = zero = 0
            for t, (n, d) in enumerate(allplanes):
                s = dot(n, p) - d
                if s > eps:
                    pos |= 1 << t
                elif s >= -eps:
                    zero |= 1 << t
            if pos & boxbits or zero in index:
                continue
            index[zero] = len(self.verts)
            self.verts.append(p)
            self.vpos.append(pos)
            self.vbox.append(bool(zero & boxbits))
            zlist.append([t for t in range(nf) if zero >> t & 1])
        yield 0.25
        # cells around each vertex: its sign mask with any subset of the planes
        # through it flipped (inverted index mask -> vertices)
        cellmap = {}
        for v, zs in enumerate(zlist):
            if v % 5000 == 4999:
                yield 0.25
            if len(zs) > 16:
                raise ValueError("Too many face planes through one point")
            base = self.vpos[v] & facebits
            subs = [0]
            for t in zs:
                subs += [m | (1 << t) for m in subs]
            for m in subs:
                cellmap.setdefault(base | m, []).append(v)
        vbox = self.vbox

        def cell_vertices(mask):
            return cellmap.get(mask, ())

        def bounded(vs):
            return len(vs) >= 4 and not any(vbox[v] for v in vs)

        core = cell_vertices(0)
        if not bounded(core):
            raise ValueError("The core is not bounded")
        todo = [0]
        self.cell_index[0] = 0
        self.cells.append(0)
        self.cell_verts.append(list(core))
        raw_facets = []
        head = 0
        while head < len(todo):
            mask = todo[head]
            head += 1
            vs = self.cell_verts[self.cell_index[mask]]
            byplane = {}
            for v in vs:
                for i in zlist[v]:
                    byplane.setdefault(i, []).append(v)
            flist = []
            for i in sorted(byplane):
                on = byplane[i]
                if len(on) < 3 or not _is_2d([self.verts[v] for v in on]):
                    continue
                bit = 1 << i
                nmask = mask ^ bit
                if nmask not in self.cell_index:
                    nvs = cell_vertices(nmask)
                    if bounded(nvs):
                        self.cell_index[nmask] = len(self.cells)
                        self.cells.append(nmask)
                        self.cell_verts.append(list(nvs))
                        todo.append(nmask)
                    else:
                        self.cell_index.setdefault(nmask, -1)
                flist.append((i, nmask, on))
            raw_facets.append(flist)
            if head % 16 == 0:
                yield 0.25 + 0.55 * min(1.0, head / max(1.0, len(todo) * 1.2))
        cellmap.clear()
        self.vrep = _weld(self.verts, self.scale)
        yield 0.82
        # facets: (plane, neighbour cell index or -1, ordered polygon)
        for ci, flist in enumerate(raw_facets):
            out = []
            mask = self.cells[ci]
            for i, nmask, on in flist:
                nb = self.cell_index.get(nmask, -1)
                n = self.planes[i][0]
                # outward normal of this cell on plane i
                if mask & (1 << i):
                    n = (-n[0], -n[1], -n[2])
                out.append((i, nb, _order_polygon(on, self.verts, n)))
            self.facets.append(out)
            if ci % 3000 == 2999:
                yield 0.82 + 0.03 * ci / len(raw_facets)
        yield 0.85
        # orbits under the rotation group
        nc = len(self.cells)

        def tables(perm):
            """Byte lookup tables: the image of a mask is the OR of one entry
            per byte of the mask."""
            out = []
            for base in range(0, len(perm), 8):
                tab = [0] * 256
                for b in range(256):
                    m = 0
                    for t in range(8):
                        if b >> t & 1 and base + t < len(perm):
                            m |= 1 << perm[base + t]
                    tab[b] = m
                out.append(tab)
            return out

        def map_mask(mask, tabs):
            out = 0
            k = 0
            while mask:
                out |= tabs[k][mask & 255]
                mask >>= 8
                k += 1
            return out

        rot_tabs = [tables(pp) for pp in rot_pperm]
        mir_tabs = tables(mir_pperm) if mir_pperm is not None else None
        self._mir_tabs = mir_tabs
        self._map_mask = map_mask
        cidx = self.cell_index
        self.rot_cell_perm = []
        for r, tabs in enumerate(rot_tabs):
            row = []
            for c0 in range(0, nc, 20000):
                row.extend(cidx[map_mask(mk, tabs)] for mk in self.cells[c0:c0 + 20000])
                if nc > 2000:
                    yield 0.85 + 0.1 * (r + c0 / float(nc)) / len(rot_tabs)
            self.rot_cell_perm.append(row)
        self.cell_orbit = [-1] * nc
        for ci in range(nc):
            if self.cell_orbit[ci] >= 0:
                continue
            o = len(self.orbits)
            members = sorted(set(perm[ci] for perm in self.rot_cell_perm))
            for m in members:
                self.cell_orbit[m] = o
            self.orbits.append(members)
        no = len(self.orbits)
        self.orbit_adj = [0] * no
        self.orbit_out = [False] * no
        for ci in range(nc):
            o = self.cell_orbit[ci]
            for i, nb, poly in self.facets[ci]:
                if nb < 0:
                    self.orbit_out[o] = True
                else:
                    self.orbit_adj[o] |= 1 << self.cell_orbit[nb]
        # layers: distance of each cell from the core across facets
        depth = [-1] * nc
        depth[0] = 0
        todo = [0]
        head = 0
        while head < len(todo):
            c = todo[head]
            head += 1
            for i, nb, poly in self.facets[c]:
                if nb >= 0 and depth[nb] < 0:
                    depth[nb] = depth[c] + 1
                    todo.append(nb)
        self.orbit_depth = [depth[orb[0]] for orb in self.orbits]
        if mir_pperm is not None:
            self.mirror_orbit_perm = [
                self.cell_orbit[self.cell_index[map_mask(self.cells[orb[0]], mir_tabs)]]
                for orb in self.orbits]
        yield 1.0

    # ------------------------------------------------------------------
    def cells_of(self, omask):
        out = []
        o = 0
        m = omask
        while m:
            if m & 1:
                out.extend(self.orbits[o])
            m >>= 1
            o += 1
        return out

    def mirror_mask(self, omask):
        if self.mirror_orbit_perm is None:
            return omask
        out = 0
        for o, p in enumerate(self.mirror_orbit_perm):
            if omask >> o & 1:
                out |= 1 << p
        return out

    def layer_count(self):
        return max(self.orbit_depth) + 1

    def fill_cavities(self, omask):
        """The set plus every empty orbit that cannot be reached from outside."""
        no = len(self.orbits)
        empty = ((1 << no) - 1) & ~omask
        reach = 0
        for o in range(no):
            if empty >> o & 1 and self.orbit_out[o]:
                reach |= 1 << o
        frontier = reach
        while frontier:
            new = 0
            for o in range(no):
                if frontier >> o & 1:
                    new |= self.orbit_adj[o]
            new &= empty & ~reach
            reach |= new
            frontier = new
        return omask | (empty & ~reach)

    def main_sequence(self):
        """Orbit masks of the core plus its first k complete layers."""
        out = []
        for k in range(self.layer_count()):
            m = 0
            for o, d in enumerate(self.orbit_depth):
                if d <= k:
                    m |= 1 << o
            m = self.fill_cavities(m)
            if m not in out:
                out.append(m)
        return out

    def no_cavity(self, omask):
        """True when every empty orbit can be reached from outside."""
        no = len(self.orbits)
        empty = ((1 << no) - 1) & ~omask
        reach = 0
        for o in range(no):
            if empty >> o & 1 and self.orbit_out[o]:
                reach |= 1 << o
        frontier = reach
        while frontier:
            new = 0
            m = frontier
            o = 0
            while m:
                if m & 1:
                    new |= self.orbit_adj[o]
                m >>= 1
                o += 1
            new &= empty & ~reach
            reach |= new
            frontier = new
        return reach == empty

    def one_piece_orbit(self, omask, full_group):
        """Rule v: the face-connected pieces form one orbit under the symmetry
        group of the set (rotations, plus the mirror images when full_group)."""
        cells = self.cells_of(omask)
        inset = set(cells)
        start = cells[0]
        piece = {start}
        stack = [start]
        while stack:
            c = stack.pop()
            for i, nb, poly in self.facets[c]:
                if nb >= 0 and nb in inset and nb not in piece:
                    piece.add(nb)
                    stack.append(nb)
        if len(piece) == len(inset):
            return True
        covered = set()
        for perm in self.rot_cell_perm:
            for c in piece:
                covered.add(perm[c])
        if full_group and self.mirror is not None and len(covered) < len(inset):
            mirrored = self._mirror_cells(piece)
            for perm in self.rot_cell_perm:
                for c in mirrored:
                    covered.add(perm[c])
        return len(covered) == len(inset)

    def _mirror_cells(self, cells):
        return [self.cell_index[self._map_mask(self.cells[c], self._mir_tabs)] for c in cells]

    # ------------------------------------------------------------------
    def surface(self, omask, merge=True):
        """Outer surface of the union of the given orbits, as a Poly."""
        inset = set(self.cells_of(omask))
        groups = {}
        for c in inset:
            mask = self.cells[c]
            for i, nb, poly in self.facets[c]:
                if nb >= 0 and nb in inset:
                    continue
                side = 1 if mask >> i & 1 else 0
                poly = _clean([self.vrep[v] for v in poly])
                if poly:
                    groups.setdefault((i, side), []).append(poly)
        faces = []
        for (i, side), polys in sorted(groups.items()):
            if merge:
                faces.extend(_merge_polygons(polys))
            else:
                faces.extend(polys)
        if merge:
            faces = _drop_straight_vertices(faces, self.verts)
        used = sorted(set(v for f in faces for v in f))
        remap = {v: k for k, v in enumerate(used)}
        off = self.offset
        verts = [tuple(self.verts[v][t] + off[t] for t in range(3)) for v in used]
        return Poly(verts, [tuple(remap[v] for v in f) for f in faces])


def _plane_point(n, d):
    return (n[0] * d, n[1] * d, n[2] * d)


# --------------------------------------------------------------------------
# polygons
# --------------------------------------------------------------------------
def _weld(verts, scale):
    """Representative of every vertex after welding the ones closer than a tiny
    relative tolerance (near-coincident vertices of nearly degenerate plane
    triples, e.g. in the snub dodecahedron, would leave micro-cracks).
    Sweep along a generic direction, so no symmetry plane bunches the keys."""
    rel = 2e-7
    axis = unit((0.5389, 0.6181, 0.5722))
    order = sorted(range(len(verts)), key=lambda v: dot(verts[v], axis))
    proj = [dot(verts[v], axis) for v in order]
    rep = list(range(len(verts)))
    for k, v in enumerate(order):
        p = verts[v]
        tol = rel * (scale + length(p))
        j = k - 1
        while j >= 0 and proj[k] - proj[j] <= tol:
            w = order[j]
            if rep[w] == w and length(sub(verts[w], p)) <= tol:
                rep[v] = w
                break
            j -= 1
    return rep


def _clean(poly):
    """Drop consecutive repeated vertices; None if fewer than 3 remain."""
    out = []
    for v in poly:
        if not out or out[-1] != v:
            out.append(v)
    while len(out) > 1 and out[0] == out[-1]:
        out.pop()
    return tuple(out) if len(set(out)) >= 3 else None


def _is_2d(pts):
    a = pts[0]
    far = max(pts, key=lambda p: length(sub(p, a)))
    ab = sub(far, a)
    lab = length(ab)
    if lab < 1e-9:
        return False
    for p in pts:
        if length(cross(ab, sub(p, a))) > 1e-7 * lab * max(1.0, lab):
            return True
    return False


def _order_polygon(vids, verts, n):
    """Convex polygon through the given vertices, counter-clockwise about n."""
    pts = [verts[v] for v in vids]
    c = centroid(pts)
    u = unit(sub(pts[0], c))
    w = cross(n, u)
    ang = []
    for v, p in zip(vids, pts):
        d = sub(p, c)
        ang.append((math.atan2(dot(d, w), dot(d, u)), v))
    ang.sort()
    return tuple(v for a, v in ang)


def _merge_polygons(polys):
    """Merge polygons (same plane and orientation) that share edges.  A merged
    region is kept as one polygon only when its boundary is a single simple
    loop; otherwise its polygons are kept separate."""
    n = len(polys)
    edge_owner = {}
    for k, f in enumerate(polys):
        m = len(f)
        for t in range(m):
            edge_owner.setdefault((f[t], f[(t + 1) % m]), []).append(k)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (a, b), ks in edge_owner.items():
        for k2 in edge_owner.get((b, a), ()):
            for k in ks:
                ra, rb = find(k), find(k2)
                if ra != rb:
                    parent[ra] = rb
    regions = {}
    for k in range(n):
        regions.setdefault(find(k), []).append(k)
    out = []
    for ks in regions.values():
        if len(ks) == 1:
            out.append(polys[ks[0]])
            continue
        edges = set()
        for k in ks:
            f = polys[k]
            m = len(f)
            for t in range(m):
                edges.add((f[t], f[(t + 1) % m]))
        boundary = [(a, b) for (a, b) in edges if (b, a) not in edges]
        nxt = {}
        simple = True
        for a, b in boundary:
            if a in nxt:
                simple = False
                break
            nxt[a] = b
        loop = []
        if simple and boundary:
            start = boundary[0][0]
            v = start
            while True:
                loop.append(v)
                v = nxt[v]
                if v == start or len(loop) > len(boundary):
                    break
            simple = len(loop) == len(boundary)
        if simple:
            out.append(tuple(loop))
        else:
            out.extend(polys[k] for k in ks)
    return out


def _drop_straight_vertices(faces, verts):
    """Remove vertices that lie on a straight line in every face that uses them
    (no T-junction can appear)."""
    straight = {}
    for f in faces:
        m = len(f)
        for t in range(m):
            a, b, c = verts[f[t - 1]], verts[f[t]], verts[f[(t + 1) % m]]
            e1, e2 = sub(b, a), sub(c, b)
            s = length(cross(e1, e2)) <= 1e-9 * length(e1) * length(e2) + 1e-15
            v = f[t]
            straight[v] = straight.get(v, True) and s
    drop = set(v for v, s in straight.items() if s)
    if not drop:
        return faces
    out = []
    for f in faces:
        g = tuple(v for v in f if v not in drop)
        out.append(g if len(g) >= 3 else f)
    return out


# --------------------------------------------------------------------------
# enumeration
# --------------------------------------------------------------------------
class StellationEnumerator:
    """Step-wise enumeration: iterate run() (each item is a progress value in
    0..1), then read .results.  Nothing is computed before run() is used."""

    def __init__(self, P, name=None, limit=None, merge=True, max_candidates=None,
                 include_main=True):
        self.P = P
        self.include_main = include_main
        self.name = name or "Stellation"
        self.limit = limit
        self.merge = merge
        self.max_candidates = max_candidates
        self.exhaustive = False
        self.pattern = Pattern(P)
        self.results = []
        self.masks = []            # (orbit mask, symmetric) of each stellation
        self.candidates_checked = 0
        self.done = False

    @property
    def orbit_count(self):
        return len(self.pattern.orbits)

    @property
    def cell_count(self):
        return len(self.pattern.cells)

    @property
    def plane_count(self):
        return len(self.pattern.planes)

    def run(self):
        pat = self.pattern
        for p in pat.build():
            yield 0.3 * p
        no = len(pat.orbits)
        total = 1 << no
        found = []
        limit = self.limit
        if limit is None and no > FULL_ENUMERATION_MAX_ORBITS:
            limit = DEFAULT_LIMIT
        self.exhaustive = True
        for omask in range(1, total):
            self.candidates_checked += 1
            if self.candidates_checked % _MAX_SUBSETS_STEP == 0:
                frac = omask / total
                if limit:
                    frac = max(frac, len(found) / float(limit))
                yield 0.3 + 0.6 * frac
            if self.max_candidates and self.candidates_checked > self.max_candidates:
                self.exhaustive = False
                break
            mirror = pat.mirror_mask(omask)
            if mirror < omask:
                continue                      # its mirror image was already seen
            if not pat.no_cavity(omask):
                continue
            full = mirror == omask
            piece_ok = pat.one_piece_orbit(omask, full)
            if len(pat.cells) > 2000:
                frac = len(found) / float(limit) if limit else omask / total
                yield 0.3 + 0.6 * frac        # this check walks many cells
            if not piece_ok:
                continue
            found.append((omask, full))
            if limit is not None and len(found) >= limit:
                self.exhaustive = omask == total - 1
                break
        if not self.exhaustive and self.include_main:
            have = set(m for m, f in found)
            for m in pat.main_sequence():
                if m not in have and pat.one_piece_orbit(m, pat.mirror_mask(m) == m):
                    found.append((m, pat.mirror_mask(m) == m))
                    have.add(m)
                yield 0.9
        # build the surfaces and sort: original first, then by size
        items = []
        for k, (omask, full) in enumerate(found):
            poly = pat.surface(omask, self.merge)
            r = max(length(sub(v, pat.offset)) for v in poly.verts)
            ncell = len(pat.cells_of(omask))
            items.append((0 if omask == 1 else 1, round(r, 6), ncell, omask, full, poly))
            yield 0.9 + 0.1 * k / len(found)
        items.sort(key=lambda t: t[:4])
        for k, (first, r, ncell, omask, full, poly) in enumerate(items):
            label = self.name if k == 0 else "%s #%d" % (self.name, k)
            self.results.append(Stellation(poly, pat.cells_of(omask), label, full))
            self.masks.append((omask, full))
        self.done = True
        yield 1.0


def stellations(P, limit=None, name=None, merge=True):
    """All fully symmetric stellations of the convex solid P (the original solid
    first).  Mirror pairs are given once (symmetric=False)."""
    job = StellationEnumerator(P, name, limit, merge)
    for _ in job.run():
        pass
    return job.results


def count_stellations(P):
    """(total, with mirror symmetry, chiral) without building the surfaces."""
    pat = Pattern(P)
    for _ in pat.build():
        pass
    if len(pat.orbits) > FULL_ENUMERATION_MAX_ORBITS:
        raise ValueError("%d cell orbits: too many stellations to count"
                         % len(pat.orbits))
    tot = sym = 0
    for omask in range(1, 1 << len(pat.orbits)):
        mirror = pat.mirror_mask(omask)
        if mirror < omask or not pat.no_cavity(omask):
            continue
        full = mirror == omask
        if pat.one_piece_orbit(omask, full):
            tot += 1
            sym += full
    return tot, sym, tot - sym


def main_sequence(P, name=None, merge=True):
    """Only the main sequence: the core, then the core with its first 1, 2, ...
    complete layers of cells (for the icosahedron: Coxeter's A, B, ..., H).
    Cheap also for the solids with too many stellations to list."""
    pat = Pattern(P)
    for _ in pat.build():
        pass
    name = name or "Stellation"
    out = []
    for k, m in enumerate(pat.main_sequence()):
        label = name if k == 0 else "%s layer %d" % (name, k)
        out.append(Stellation(pat.surface(m, merge), pat.cells_of(m), label,
                              pat.mirror_mask(m) == m))
    return out
