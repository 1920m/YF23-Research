"""Gate 3 visual: the vortex-lattice solution on the YF-23 trapezoid (alpha = 5 deg), computed by yf23_physics.

Reads validation/gate3_vlm/results/yf23_panels.json (16 x 64 panels, frame G = Blender coordinates). Builds, 2 m
above the model so it does not hide inside the GLB wing:
  - the lattice, each panel coloured by its pressure jump dCp (viridis, clipped at the 95th percentile: the leading
    edge row is singular in thin-wing theory);
  - a "loading curtain" along the 1/4-chord line whose height is the lift per unit span (spanwise loading);
  - one arrow for the resultant lift at the centre of pressure.
Run headless, writes blender/live/gate3_vlm.blend, which live_view.py appends into the open Blender:
  blender -b --factory-startup --python blender/scripts/gate3_vlm.py
"""
import json
import os

import bmesh
import bpy

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
d = json.load(open(os.path.join(ROOT, "validation", "gate3_vlm", "results", "yf23_panels.json")))
Z0 = 2.0
VIRIDIS = [(0.267, 0.005, 0.329), (0.229, 0.322, 0.546), (0.128, 0.567, 0.551), (0.369, 0.789, 0.383), (0.993, 0.906, 0.144)]


def viridis(t):
    t = min(max(t, 0.0), 1.0) * (len(VIRIDIS) - 1)
    i = min(int(t), len(VIRIDIS) - 2)
    f = t - i
    return tuple(VIRIDIS[i][k] * (1 - f) + VIRIDIS[i + 1][k] * f for k in range(3)) + (1.0,)


def emissive_vertex_colour_material(name, attr):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    em = nt.nodes.new("ShaderNodeEmission")
    ca = nt.nodes.new("ShaderNodeVertexColor")
    ca.layer_name = attr
    nt.links.new(ca.outputs["Color"], em.inputs["Color"])
    nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    return m


def flat_material(name, rgba):
    m = bpy.data.materials.new(name)
    m.diffuse_color = rgba
    m.use_nodes = True
    m.node_tree.nodes["Principled BSDF"].inputs["Base Color"].default_value = rgba
    return m


bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
col = bpy.data.collections.new("Gate3 VLM")
scene.collection.children.link(col)

# 1) lattice coloured by dCp
panels = d["panels"]
dcp = sorted(p["dCp"] for p in panels)
vmax = dcp[int(0.95 * len(dcp))]
bm = bmesh.new()
colour = bm.loops.layers.color.new("dCp")
for p in panels:
    verts = [bm.verts.new((c[0], c[1], c[2] + Z0)) for c in p["corners_G"]]
    face = bm.faces.new(verts)
    for loop in face.loops:
        loop[colour] = viridis(p["dCp"] / vmax)
mesh = bpy.data.meshes.new("vlm_lattice")
bm.to_mesh(mesh)
bm.free()
lattice = bpy.data.objects.new("vlm_lattice_dCp", mesh)
lattice.data.materials.append(emissive_vertex_colour_material("dCp_viridis", "dCp"))
col.objects.link(lattice)

# 2) loading curtain: lift per unit span l(y)/q = sum over the chord of F_z / strip width, at the 1/4-chord line
nc = 1 + max(p["i"] for p in panels)
ns = 1 + max(p["j"] for p in panels)
grid = {(p["i"], p["j"]): p for p in panels}
pts = []
for j in range(ns):
    le = grid[(0, j)]["corners_G"]
    te = grid[(nc - 1, j)]["corners_G"]
    y0, y1 = le[0][1], le[1][1]
    lift = sum(grid[(i, j)]["force_over_q_m2"][2] for i in range(nc)) / (y1 - y0)  # m (= c * c_l)
    xq = lambda k: le[k][0] + 0.25 * (te[3 - k][0] - le[k][0])  # 1/4 chord at the strip's two edges
    pts.append(((xq(0), y0), (xq(1), y1), lift))
SCALE = 0.6  # metres of curtain per metre of c*c_l
bm = bmesh.new()
for (x0, y0), (x1, y1), l in pts:
    a, b = bm.verts.new((x0, y0, Z0)), bm.verts.new((x1, y1, Z0))
    c, e = bm.verts.new((x1, y1, Z0 + SCALE * l)), bm.verts.new((x0, y0, Z0 + SCALE * l))
    bm.faces.new((a, b, c, e))
mesh = bpy.data.meshes.new("spanwise_loading")
bm.to_mesh(mesh)
bm.free()
curtain = bpy.data.objects.new("spanwise_loading_c_cl", mesh)
curtain.data.materials.append(flat_material("loading", (0.85, 0.35, 0.2, 1.0)))
col.objects.link(curtain)

# 3) resultant lift arrow at the centre of pressure (x_cp = x_ref - Cm/CL c_ref, on the centreline)
ref = d["reference"]
x_cp = ref["x_ref_m"] - d["Cm"] / d["CL"] * ref["c_m"]
L = 15.0 * d["CL"]  # arrow length: 15 m per unit CL
arrow_mat = flat_material("lift_arrow", (0.1, 0.55, 0.95, 1.0))
bpy.ops.mesh.primitive_cylinder_add(radius=0.08, depth=L, location=(x_cp, 0.0, Z0 + L / 2))
shaft = bpy.context.active_object
bpy.ops.mesh.primitive_cone_add(radius1=0.3, depth=0.8, location=(x_cp, 0.0, Z0 + L + 0.4))
head = bpy.context.active_object
for ob, name in ((shaft, "lift_arrow_shaft"), (head, "lift_arrow_head")):
    ob.name = name
    ob.data.materials.append(arrow_mat)
    for c in list(ob.users_collection):
        c.objects.unlink(ob)
    col.objects.link(ob)

out = os.path.join(ROOT, "blender", "live", "gate3_vlm.blend")
os.makedirs(os.path.dirname(out), exist_ok=True)
bpy.ops.wm.save_as_mainfile(filepath=out)
print(f"wrote {out}: {len(panels)} panels, dCp clipped at {vmax:.3f}, x_cp = {x_cp:.3f} m, CL = {d['CL']:.4f}")
