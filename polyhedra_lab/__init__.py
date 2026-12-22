# SPDX-License-Identifier: GPL-3.0-or-later

bl_info = {
    "name": "Polyhedra Lab",
    "author": "Drakan",
    "version": (1, 0, 0),
    "blender": (4, 2, 0),
    "location": "View3D > Sidebar > Polyhedra Lab",
    "description": "Uniform polyhedra, stellations and Conway notation",
    "category": "Add Mesh",
}

_modules = None


def register():
    global _modules
    from . import props, ops, ui, polyhedra_lab_i18n
    _modules = (polyhedra_lab_i18n, props, ops, ui)
    for m in _modules:
        m.register()


def unregister():
    global _modules
    if _modules:
        for m in reversed(_modules):
            m.unregister()
    _modules = None
