"""Gate 2 visual: the intermediate-axis (Dzhanibekov) flip computed by yf23_physics, as a Blender animation.

A generic brick with principal moments 1 : 2 : 2.5 spins about its intermediate axis (y) with a 1e-4 rad/s
disturbance; the attitude comes from validation/gate2_rigid_body/results/tumble.json (DP5(4), rtol 1e-13).
This is NOT the YF-23 (its inertia arrives in Gate 8). Run headless, writes blender/live/gate2_tumble.blend,
which live_view.py appends into the open Blender:
  blender -b --factory-startup --python blender/scripts/gate2_tumble.py
"""
import json
import math
import os

import bpy

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
data = json.load(open(os.path.join(ROOT, "validation", "gate2_rigid_body", "results", "tumble.json")))

bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
fps = 30
scene.render.fps = fps
scene.frame_start, scene.frame_end = 1, len(data["t"])

col = bpy.data.collections.new("Gate2 tumble")
scene.collection.children.link(col)

# Box a x b x c with I_xx : I_yy : I_zz = (b^2 + c^2) : (a^2 + c^2) : (a^2 + b^2) = 1 : 2 : 2.5
a, b, c = math.sqrt(1.75), math.sqrt(0.75), math.sqrt(0.25)
bpy.ops.mesh.primitive_cube_add(size=1.0, location=(0.0, 0.0, 3.0))
brick = bpy.context.active_object
brick.name = "tumble_brick"
brick.scale = (a, b, c)
bpy.ops.object.transform_apply(location=False, rotation=False, scale=True)
for o in list(brick.users_collection):
    o.objects.unlink(brick)
col.objects.link(brick)

mats = []
for name, rgb in (("x_face", (0.75, 0.2, 0.15)), ("y_face", (0.15, 0.45, 0.8)), ("z_face", (0.9, 0.8, 0.3))):
    m = bpy.data.materials.new(name)
    m.diffuse_color = (*rgb, 1.0)
    m.use_nodes = True
    m.node_tree.nodes["Principled BSDF"].inputs["Base Color"].default_value = (*rgb, 1.0)
    brick.data.materials.append(m)
    mats.append(m)
for poly in brick.data.polygons:  # colour faces by their normal axis: the spin axis (y) is blue
    n = poly.normal
    poly.material_index = max(range(3), key=lambda i: abs(n[i]))

brick.rotation_mode = "QUATERNION"
for k, q in enumerate(data["q"]):  # body axes drawn directly in Blender world axes (display only)
    brick.rotation_quaternion = q
    brick.keyframe_insert("rotation_quaternion", frame=k + 1)

bpy.ops.object.text_add(location=(-3.2, 0.0, 5.2), rotation=(math.pi / 2, 0.0, 0.0))
label = bpy.context.active_object
label.data.body = "Gate 2: spin about the intermediate axis is unstable (I = 1 : 2 : 2.5)"
label.data.size = 0.28
for o in list(label.users_collection):
    o.objects.unlink(label)
col.objects.link(label)

out = os.path.join(ROOT, "blender", "live", "gate2_tumble.blend")
os.makedirs(os.path.dirname(out), exist_ok=True)
bpy.ops.wm.save_as_mainfile(filepath=out)
print("wrote", out, "frames", len(data["t"]))
