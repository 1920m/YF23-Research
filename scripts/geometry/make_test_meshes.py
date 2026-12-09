"""Write the small test meshes used by physics/tests (Gate 0 step 0.3).

cube_translated.glb: unit cube [0,1]^3 placed by a NODE transform +2 m in x, so the loader's
node-transform handling is tested (expected centroid 2.5, 0.5, 0.5; volume 1; area 6).
Run: .venv\Scripts\python.exe scripts\geometry\make_test_meshes.py
"""
import json, os, struct
import numpy as np
import trimesh

out = os.path.join(os.path.dirname(__file__), "..", "..", "physics", "tests", "data", "cube_translated.glb")
box = trimesh.creation.box(extents=[1, 1, 1])
box.apply_translation([0.5, 0.5, 0.5])
T = np.eye(4); T[0, 3] = 2.0
scene = trimesh.Scene()
scene.add_geometry(box, node_name="cube", geom_name="cube", transform=T)
data = scene.export(file_type="glb")
open(out, "wb").write(data)

# Show what was written: the node transform must be stored, not baked into the vertices.
n = struct.unpack_from("<I", data, 12)[0]
gltf = json.loads(data[20:20 + n])
print("nodes:", [{k: v for k, v in nd.items() if k in ("name", "matrix", "translation")} for nd in gltf["nodes"]])
print("position min/max:", [(a.get("min"), a.get("max")) for a in gltf["accessors"] if "min" in a])
print("wrote", os.path.normpath(out), len(data), "bytes")
