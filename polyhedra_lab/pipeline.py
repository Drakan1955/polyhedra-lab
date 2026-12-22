# SPDX-License-Identifier: GPL-3.0-or-later
"""From the panel settings to plain geometry lists (no Blender dependency)."""

from . import uniform, conway, core, build, stellation

# stellations are kept per solid (computed once; see ops.POLYLAB_OT_stellate)
STELLATION_CACHE = {}
# solids with few cell orbits: quick enough to be computed on the spot
QUICK_STELLATION = ("tetrahedron", "cube", "octahedron", "dodecahedron", "icosahedron",
                    "truncated_tetrahedron", "cuboctahedron", "truncated_octahedron",
                    "truncated_cube")


def can_stellate(solid_id):
    return uniform.SOLID_FAMILY.get(solid_id) in ("PLATONIC", "ARCHIMEDEAN")


def stellation_results(solid_id):
    """Cached list of Stellation for the solid; quick solids are computed on demand."""
    if solid_id not in STELLATION_CACHE:
        if solid_id not in QUICK_STELLATION:
            raise ValueError("Compute the stellations first (button 'Compute')")
        P = uniform.build_solid(solid_id)
        STELLATION_CACHE[solid_id] = stellation.stellations(
            P, name=uniform.SOLID_NAMES.get(solid_id, solid_id))
    return STELLATION_CACHE[solid_id]


LAST_WARN = False


def make_poly(s):
    """Return (Poly, label) for a settings object with the polylab attributes."""
    seed_letter, ops = conway.parse(s.conway)
    seed_id = seed_letter or s.solid
    if ops and not (seed_letter or uniform.is_convex(seed_id)):
        raise ValueError("Conway operators need a convex starting solid")
    stell_label = None
    if getattr(s, "use_stellation", False):
        if ops or seed_letter:
            raise ValueError("Stellations cannot be combined with Conway operators")
        if not can_stellate(seed_id):
            raise ValueError("Stellations need a convex Platonic or Archimedean solid")
        res = stellation_results(seed_id)
        k = min(max(s.stell_index, 0), len(res) - 1)
        P = res[k].poly
        stell_label = res[k].label
    else:
        P = uniform.build_solid(seed_id, s.n_sides)
    P = core.normalize_radius(core.recentre(P))
    canon = bool(ops) and s.canonicalize
    params = conway.Params(s.trunc_depth, s.kis_height, canon_each=40 if canon else 0)
    for c in ops:
        P = conway.apply_op(P, c, params)
    global LAST_WARN
    LAST_WARN = False
    if canon:
        P = core.canonicalize(P, s.canon_iter)
        LAST_WARN = core.convexity_defect(P) > 0.02
    P = core.recentre(P)
    P = core.scale_to(P, s.scale_mode, s.size)
    label = stell_label or uniform.SOLID_NAMES.get(seed_id, seed_id)
    if seed_id in ("prism", "antiprism"):
        label = "%s %d" % (label, s.n_sides)
    text = "".join(s.conway.split())
    if text:
        label = "%s (%s)" % (label, text)
    return P, label


def make_geometry(s):
    """Return a dict: verts, faces, mats, kind ('faces' or 'edges'), label, info."""
    P, label = make_poly(s)
    V, E, F = P.stats()
    hist = build.kind_text(build.kind_histogram(P))
    mode = s.render_mode
    if mode == 'EDGES':
        verts, faces, mats = build.edges_solid(
            P, s.edge_radius, s.vertex_radius, s.tube_sides, s.sphere_detail)
        kind = 'edges'
    elif mode == 'PANELS':
        verts, faces, mats = build.panels_solid(P, s.panel_gap, s.panel_thick)
        kind = 'faces'
    else:
        verts, faces, mats = build.mesh_solid(P)
        kind = 'faces'
    return {"verts": verts, "faces": faces, "mats": mats, "kind": kind,
            "label": label, "counts": (V, E, F), "hist": hist, "warn": LAST_WARN}
