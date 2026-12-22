# SPDX-License-Identifier: GPL-3.0-or-later
import bpy

import textwrap

from . import conway


def _note(layout, text, icon='INFO'):
    """Info text that wraps over several lines (the panel can be narrow)."""
    text = bpy.app.translations.pgettext_iface(text)
    for k, line in enumerate(textwrap.wrap(text, 30) or [""]):
        layout.label(text=line, icon=icon if k == 0 else 'BLANK1')


class POLYLAB_PT_main(bpy.types.Panel):
    bl_label = "Polyhedra Lab"
    bl_idname = "POLYLAB_PT_main"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = "Polyhedra Lab"

    def draw(self, context):
        s = context.scene.polylab
        layout = self.layout

        box = layout.box()
        box.label(text="Solid")
        box.prop(s, "family", text="")
        box.prop(s, "solid", text="")
        if s.solid in ("prism", "antiprism"):
            box.prop(s, "n_sides")

        box = layout.box()
        box.label(text="Stellation")
        has_conway = bool("".join(s.conway.split()))
        row = box.row()
        row.enabled = not has_conway
        row.prop(s, "use_stellation")
        if has_conway and not s.use_stellation:
            _note(box, "Clear the Conway notation to use stellations")
        if s.use_stellation:
            row = box.row(align=True)
            row.prop(s, "stell_index", text="Number")
            row.operator("polylab.stellate", icon='SORTTIME')
            if s.info_stell:
                box.label(text="%s: %s" % (bpy.app.translations.pgettext_iface("Stellations found"), s.info_stell))

        box = layout.box()
        box.label(text="Conway notation")
        if s.use_stellation:
            _note(box, "Turn off Stellation to use Conway operators")
        box.enabled = not s.use_stellation
        box.prop(s, "conway", text="")
        grid = box.grid_flow(row_major=True, columns=5, align=True)
        for letter, _name in conway.OPERATORS:
            grid.operator("polylab.add_op", text=letter).op = letter
        row = box.row(align=True)
        row.operator("polylab.edit_notation", text="Undo last", icon='LOOP_BACK').clear = False
        row.operator("polylab.edit_notation", text="Clear", icon='X').clear = True
        col = box.column(align=True)
        col.prop(s, "trunc_depth")
        col.prop(s, "kis_height")
        col.prop(s, "canonicalize")
        if s.canonicalize:
            col.prop(s, "canon_iter")

        box = layout.box()
        box.label(text="Render")
        box.row().prop(s, "render_mode", expand=True)
        col = box.column(align=True)
        if s.render_mode == 'EDGES':
            col.prop(s, "edge_radius")
            col.prop(s, "vertex_radius")
            col.prop(s, "tube_sides")
            col.prop(s, "sphere_detail")
        elif s.render_mode == 'PANELS':
            col.prop(s, "panel_gap")
            col.prop(s, "panel_thick")
        box.prop(s, "use_materials")
        row = box.row(align=True)
        row.prop(s, "scale_mode", text="")
        row.prop(s, "size", text="")

        row = layout.row(align=True)
        row.scale_y = 1.4
        row.operator("polylab.generate", icon='MESH_ICOSPHERE')
        row.operator("polylab.update", icon='FILE_REFRESH')

        if s.info_v:
            box = layout.box()
            box.label(text="V %d   E %d   F %d   (V\u2212E+F = %d)"
                      % (s.info_v, s.info_e, s.info_f, s.info_v - s.info_e + s.info_f))
            box.label(text="%s: %s" % (bpy.app.translations.pgettext_iface("Faces"), s.info_faces))
            if s.info_warn:
                _note(box, "The solid is not fully convex: try fewer operators or more iterations", 'ERROR')


def register():
    bpy.utils.register_class(POLYLAB_PT_main)


def unregister():
    bpy.utils.unregister_class(POLYLAB_PT_main)
