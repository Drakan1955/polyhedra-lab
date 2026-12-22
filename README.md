# Polyhedra Lab — Uniform polyhedra, stellations and Conway notation for Blender

Polyhedra Lab is a Blender addon that builds polyhedra as real meshes: the **75 uniform polyhedra**, the **stellations** of the convex ones, and anything you can describe with **Conway notation**.

[Italiano](README.it.md) · Manuals (PDF) in `docs/`.

## Features

- All **75 uniform polyhedra** in five families: Platonic, Archimedean, Kepler-Poinsot, uniform star polyhedra, plus prisms and antiprisms with any number of sides. Star faces ({5/2}, {8/3}, {10/3}…) are drawn as stars.
- **Stellations** of the convex Platonic and Archimedean solids, following Miller's rules: 2 for the octahedron, 4 for the dodecahedron, 59 for the icosahedron. Larger Archimedean solids have billions of stellations, so the search is limited to a few hundred.
- **Conway notation** read right to left (`d a t k j n z e b o m g s`, final capital letter `T C O D I` to choose the seed), with adjustable truncation and kis height and a canonicalization step that makes the faces flat.
- Three renderings: **Mesh**, **Edges** (tubes and balls) and **Panels** (one slab per face, with gap and thickness).
- Faces coloured by number of sides, with separate materials for star faces.
- English interface with Italian translation.

## Install

Requires **Blender 4.2 LTS or later**.

- From Blender Extensions: *Edit > Preferences > Get Extensions*, search for "Polyhedra Lab", *Install*.
- From a zip: download it from the [Releases](../../releases) page, then *Install from Disk…*.

The panel is in the 3D Viewport sidebar (**N**), tab *Polyhedra Lab*.

## Notes

- Conway operators work on convex solids only; stellations and Conway notation cannot be used together.
- Some stellations have parts that touch only along an edge, so the mesh is not always manifold.
- The number of stellations of the icosahedron (59) agrees with Coxeter, Du Val, Flather and Petrie (1938). Counts for the Archimedean solids were compared with the tables by Robert Webb (software3d.com).

## License

GPL-3.0-or-later. Author: Drakan.
