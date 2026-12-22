# SPDX-License-Identifier: GPL-3.0-or-later
import bpy
from bpy.props import BoolProperty, StringProperty

from . import conway, mats, pipeline, stellation, uniform

_OP_HELP = dict(conway.OPERATORS)


def _build_mesh(context, replace):
    s = context.scene.polylab
    data = pipeline.make_geometry(s)
    name = "PolyLab_" + data["label"]
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(data["verts"], [], data["faces"])
    mesh.update()
    if data["mats"]:
        try:
            mesh.polygons.foreach_set("material_index", data["mats"])
        except Exception:
            pass
    if data["kind"] == 'edges':
        try:
            mesh.polygons.foreach_set("use_smooth", [True] * len(mesh.polygons))
        except Exception:
            pass
    if s.use_materials:
        if data["kind"] == 'edges':
            mlist = mats.edge_materials()
        else:
            mlist = mats.face_materials(max(data["mats"]) + 1 if data["mats"] else 1)
        for m in mlist:
            mesh.materials.append(m)

    obj = context.active_object if replace else None
    if obj is not None and obj.type == 'MESH' and obj.get("polylab"):
        old = obj.data
        obj.data = mesh
        obj.name = name
        if old.users == 0:
            bpy.data.meshes.remove(old)
    else:
        obj = bpy.data.objects.new(name, mesh)
        context.collection.objects.link(obj)
        obj.location = context.scene.cursor.location
        for o in context.selected_objects:
            o.select_set(False)
        obj.select_set(True)
        context.view_layer.objects.active = obj
    obj["polylab"] = True
    s.info_v, s.info_e, s.info_f = data["counts"]
    s.info_faces = data["hist"]
    s.info_warn = data["warn"]
    return obj


class POLYLAB_OT_generate(bpy.types.Operator):
    bl_idname = "polylab.generate"
    bl_label = "Generate"
    bl_description = "Create a new polyhedron object"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        try:
            _build_mesh(context, False)
        except ValueError as exc:
            self.report({'ERROR'}, str(exc))
            return {'CANCELLED'}
        return {'FINISHED'}


class POLYLAB_OT_update(bpy.types.Operator):
    bl_idname = "polylab.update"
    bl_label = "Update Active"
    bl_description = "Rebuild the active Polyhedra Lab object with the current settings"
    bl_options = {'REGISTER', 'UNDO'}

    @classmethod
    def poll(cls, context):
        o = context.active_object
        return o is not None and o.type == 'MESH' and bool(o.get("polylab"))

    def execute(self, context):
        try:
            _build_mesh(context, True)
        except ValueError as exc:
            self.report({'ERROR'}, str(exc))
            return {'CANCELLED'}
        return {'FINISHED'}


class POLYLAB_OT_add_op(bpy.types.Operator):
    bl_idname = "polylab.add_op"
    bl_label = "Add Operator"
    bl_options = {'INTERNAL'}

    op: StringProperty()

    @classmethod
    def description(cls, context, properties):
        return _OP_HELP.get(properties.op, "")

    @classmethod
    def poll(cls, context):
        if context.scene.polylab.use_stellation:
            cls.poll_message_set("Turn off Stellation to use Conway operators")
            return False
        return True

    def execute(self, context):
        s = context.scene.polylab
        text = "".join(s.conway.split())
        # a new operator is applied last, so it goes to the left
        s.conway = self.op + text
        return {'FINISHED'}


class POLYLAB_OT_edit_notation(bpy.types.Operator):
    bl_idname = "polylab.edit_notation"
    bl_label = "Edit Notation"
    bl_options = {'INTERNAL'}

    clear: BoolProperty(default=False)

    @classmethod
    def description(cls, context, properties):
        return "Clear the notation" if properties.clear else "Remove the last operator applied"

    @classmethod
    def poll(cls, context):
        if context.scene.polylab.use_stellation:
            cls.poll_message_set("Turn off Stellation to use Conway operators")
            return False
        return True

    def execute(self, context):
        s = context.scene.polylab
        text = "".join(s.conway.split())
        if self.clear:
            s.conway = ""
        elif text and text[0] not in "TCODI":
            s.conway = text[1:]
        return {'FINISHED'}


class POLYLAB_OT_stellate(bpy.types.Operator):
    """Compute the stellations of the chosen solid (Esc cancels)"""
    bl_idname = "polylab.stellate"
    bl_label = "Compute"
    bl_description = "Compute the stellations of the chosen solid (Esc cancels)"
    bl_options = {'REGISTER'}

    _timer = None
    _job = None
    _gen = None
    _solid = ""

    def execute(self, context):
        s = context.scene.polylab
        if not pipeline.can_stellate(s.solid):
            self.report({'ERROR'}, "Stellations need a convex Platonic or Archimedean solid")
            return {'CANCELLED'}
        self._solid = s.solid
        P = uniform.build_solid(s.solid)
        self._job = stellation.StellationEnumerator(P, uniform.SOLID_NAMES.get(s.solid, s.solid))
        self._gen = self._job.run()
        wm = context.window_manager
        wm.progress_begin(0, 100)
        self._timer = wm.event_timer_add(0.05, window=context.window)
        wm.modal_handler_add(self)
        return {'RUNNING_MODAL'}

    def _finish(self, context, ok):
        wm = context.window_manager
        if self._timer is not None:
            wm.event_timer_remove(self._timer)
            self._timer = None
        wm.progress_end()
        self._gen = None
        context.area.tag_redraw() if context.area else None
        return {'FINISHED'} if ok else {'CANCELLED'}

    def modal(self, context, event):
        if event.type == 'ESC':
            return self._finish(context, False)
        if event.type != 'TIMER':
            return {'PASS_THROUGH'}
        import time
        t0 = time.perf_counter()
        wm = context.window_manager
        try:
            while time.perf_counter() - t0 < 0.04:
                frac = next(self._gen)
                wm.progress_update(int(100 * frac))
        except StopIteration:
            res = self._job.results
            pipeline.STELLATION_CACHE[self._solid] = res
            s = context.scene.polylab
            s.info_stell = "%d" % len(res) + ("" if self._job.exhaustive else "+")
            return self._finish(context, True)
        except Exception as exc:
            self.report({'ERROR'}, str(exc))
            return self._finish(context, False)
        return {'RUNNING_MODAL'}

    def cancel(self, context):
        self._finish(context, False)


classes = (POLYLAB_OT_stellate, POLYLAB_OT_generate, POLYLAB_OT_update, POLYLAB_OT_add_op,
           POLYLAB_OT_edit_notation)


def register():
    for c in classes:
        bpy.utils.register_class(c)


def unregister():
    for c in reversed(classes):
        bpy.utils.unregister_class(c)
