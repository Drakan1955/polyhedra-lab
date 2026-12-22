# SPDX-License-Identifier: GPL-3.0-or-later
import colorsys
import bpy

from .build import MAX_FACE_MATERIALS


def _get(name, rgb, metallic=0.0, rough=0.45):
    mat = bpy.data.materials.get(name)
    if mat is not None:
        return mat
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (rgb[0], rgb[1], rgb[2], 1.0)
    try:
        mat.use_nodes = True
    except Exception:
        pass
    tree = getattr(mat, "node_tree", None)
    if tree:
        bsdf = tree.nodes.get("Principled BSDF")
        if bsdf:
            bsdf.inputs["Base Color"].default_value = (rgb[0], rgb[1], rgb[2], 1.0)
            bsdf.inputs["Metallic"].default_value = metallic
            bsdf.inputs["Roughness"].default_value = rough
    return mat


def face_materials(count):
    out = []
    for k in range(min(count, MAX_FACE_MATERIALS)):
        rgb = colorsys.hsv_to_rgb((0.02 + 0.083 * k) % 1.0, 0.55, 0.9)
        out.append(_get("PolyLab_Sides_%02d" % (k + 3), rgb))
    for k in range(MAX_FACE_MATERIALS, min(count, 2 * MAX_FACE_MATERIALS)):
        j = k - MAX_FACE_MATERIALS
        rgb = colorsys.hsv_to_rgb((0.55 + 0.083 * j) % 1.0, 0.7, 0.8)
        out.append(_get("PolyLab_Star_%02d" % (j + 3), rgb))
    return out


def edge_materials():
    return [_get("PolyLab_Edges", (0.75, 0.75, 0.78), 0.9, 0.3),
            _get("PolyLab_Vertices", (0.9, 0.7, 0.2), 0.8, 0.3)]
