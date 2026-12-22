"""Builds the -extension zip from the working package folder (run on the PC).
Usage: python crea_zip_extension.py <path to the polyhedra_lab folder> <version> <LICENSE file>
The result is written next to this script: polyhedra_lab_v<version>-extension.zip
(no bl_info, blender_manifest.toml and LICENSE.txt beside the modules, files at the zip root)."""
import os, re, sys, zipfile

src, version, lic = sys.argv[1], sys.argv[2], sys.argv[3]
here = os.path.dirname(os.path.abspath(__file__))
manifest = open(os.path.join(here, "blender_manifest.toml"), encoding="utf-8").read()
manifest = re.sub(r'^version = ".*"', 'version = "%s"' % version, manifest, flags=re.M)
out = os.path.join(here, "polyhedra_lab_v%s-extension.zip" % version.replace(".", "_"))
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
    for name in sorted(os.listdir(src)):
        if not name.endswith(".py"):
            continue
        text = open(os.path.join(src, name), encoding="utf-8").read()
        if name == "__init__.py":
            text = re.sub(r"bl_info\s*=\s*\{.*?\n\}\n", "", text, flags=re.S)
        z.writestr(name, text)
    z.writestr("blender_manifest.toml", manifest)
    z.write(lic, "LICENSE.txt")
print(out)
