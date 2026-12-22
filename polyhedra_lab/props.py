# SPDX-License-Identifier: GPL-3.0-or-later
import bpy
from bpy.props import (BoolProperty, EnumProperty, FloatProperty, IntProperty,
                       PointerProperty, StringProperty)

from . import uniform


_ITEMS = {fam: [(i, n, "") for i, n in uniform.solids_in_family(fam)]
          for fam, _label in uniform.FAMILIES}
_FAMILY_ITEMS = [(f, n, "") for f, n in uniform.FAMILIES]


def _solid_items(self, _context):
    return _ITEMS[self.family]


def _family_changed(self, _context):
    self.solid = _ITEMS[self.family][0][0]


def _stellation_changed(self, _context):
    if self.use_stellation and "".join(self.conway.split()):
        self.use_stellation = False


class PolyLabSettings(bpy.types.PropertyGroup):
    family: EnumProperty(
        name="Family", description="Group of solids to choose from",
        items=_FAMILY_ITEMS, default="PLATONIC", update=_family_changed)
    solid: EnumProperty(
        name="Solid", description="Starting solid", items=_solid_items)
    n_sides: IntProperty(
        name="Sides", description="Number of sides of the prism or antiprism",
        default=5, min=3, max=40)
    conway: StringProperty(
        name="Notation",
        description="Conway operators applied right to left, e.g. 'tkI'. "
                    "A final capital letter (T C O D I) replaces the starting solid",
        default="")
    trunc_depth: FloatProperty(
        name="Truncation", description="How deep 't' cuts the corners (1/3 is regular)",
        default=1.0 / 3.0, min=0.05, max=0.49)
    kis_height: FloatProperty(
        name="Kis height", description="Height of the pyramids raised by 'k'",
        default=0.3, min=-0.9, max=3.0)
    canonicalize: BoolProperty(
        name="Canonicalize",
        description="Make the faces planar and the shape harmonious after the operators",
        default=True)
    canon_iter: IntProperty(
        name="Iterations", description="Maximum canonicalization steps",
        default=150, min=10, max=1000)
    scale_mode: EnumProperty(
        name="Size by", items=[("RADIUS", "Radius", "Farthest vertex at the given size"),
                               ("EDGE", "Edge", "Mean edge length equal to the given size")],
        default="RADIUS")
    size: FloatProperty(name="Size", default=1.0, min=0.001, soft_max=100.0, unit='LENGTH')
    render_mode: EnumProperty(
        name="Render",
        items=[("MESH", "Mesh", "Plain faces"),
               ("EDGES", "Edges", "Tubes on the edges and balls on the vertices"),
               ("PANELS", "Panels", "A separate slab for every face")],
        default="MESH")
    edge_radius: FloatProperty(
        name="Edge radius", description="Tube radius, as a fraction of the mean edge length",
        default=0.04, min=0.002, max=0.5)
    vertex_radius: FloatProperty(
        name="Vertex radius", description="Ball radius as a fraction of the mean edge length (0: no balls)",
        default=0.07, min=0.0, max=0.8)
    tube_sides: IntProperty(name="Tube sides", default=8, min=3, max=32)
    sphere_detail: IntProperty(name="Ball detail", default=2, min=0, max=4)
    panel_gap: FloatProperty(
        name="Gap", description="Space between panels, as a fraction of the mean edge length",
        default=0.1, min=0.0, max=0.9)
    panel_thick: FloatProperty(
        name="Thickness", description="Panel thickness, as a fraction of the mean edge length (0: flat)",
        default=0.1, min=0.0, max=1.0)
    use_materials: BoolProperty(
        name="Materials", description="Colour the faces by number of sides", default=True)
    use_stellation: BoolProperty(
        name="Stellation",
        description="Show a stellation of the solid instead of the solid itself",
        default=False, update=_stellation_changed)
    stell_index: IntProperty(
        name="Stellation number", description="Which stellation to show (0 is the solid itself)",
        default=1, min=0, soft_max=300)
    info_stell: StringProperty(default="")
    info_v: IntProperty(default=0)
    info_e: IntProperty(default=0)
    info_f: IntProperty(default=0)
    info_faces: StringProperty(default="")
    info_warn: BoolProperty(default=False)


def register():
    bpy.utils.register_class(PolyLabSettings)
    bpy.types.Scene.polylab = PointerProperty(type=PolyLabSettings)


def unregister():
    del bpy.types.Scene.polylab
    bpy.utils.unregister_class(PolyLabSettings)
