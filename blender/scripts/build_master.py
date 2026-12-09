"""Gate 0 step 0.4: build blender/yf23_master.blend from the GLB and render reference views.

Run (does not touch an open Blender window):
  "C:\\Program Files\\Blender Foundation\\Blender 5.0\\blender.exe" --background --factory-startup ^
      --python blender/scripts/build_master.py

Frames: the GLB stores geometry-frame G coordinates (x aft, y right, z up) directly. Blender's glTF
importer always converts glTF y-up to Blender z-up, mapping (x, y, z) -> (x, -z, y). We undo it with a
-90 deg rotation about x, baked into the mesh data, so Blender coordinates ARE G coordinates.
Export back with export_yup=False.

Licence: yf23_master.blend is derived from the FlightGear YF-23 by Lee Elliott (GPLv2+); see
data/yf23/geometry/COPYING-GPLv2.txt. Renders go to blender/renders/ (not tracked; rerun to regenerate).
"""
import json
import math
import os

import bpy
import mathutils

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
GLB = os.path.join(ROOT, "data", "yf23", "geometry", "yf23_fgfs_full.glb")
SPECS = os.path.join(ROOT, "data", "yf23", "yf23_specs.json")
OUT_BLEND = os.path.join(ROOT, "blender", "yf23_master.blend")
OUT_RENDERS = os.path.join(ROOT, "blender", "renders")

# Colours per part group (Workbench object colour). Control surfaces stand out so they can be checked.
GROUPS = [
    ("Gear", ("UC-",), (0.25, 0.25, 0.27, 1)),
    ("Cockpit", ("CPT-", "GLASS-"), (0.35, 0.55, 0.75, 1)),
    ("Ailerons", ("WING-L-Aileron", "WING-R-Aileron"), (0.95, 0.55, 0.15, 1)),
    ("Flaps", ("WING-L-Flap", "WING-R-Flap"), (0.95, 0.80, 0.20, 1)),
    ("Slats", ("WING-L-Slat", "WING-R-Slat"), (0.30, 0.75, 0.45, 1)),
    ("Tails", ("ELEV-",), (0.55, 0.45, 0.75, 1)),
    ("Wing", ("WING-",), (0.62, 0.64, 0.67, 1)),
    ("Fuselage", ("FUS-",), (0.70, 0.71, 0.73, 1)),
]


def clear_scene():
    for obj in list(bpy.data.objects):
        bpy.data.objects.remove(obj, do_unlink=True)


def import_glb_in_G():
    bpy.ops.import_scene.gltf(filepath=GLB)
    fix = mathutils.Matrix.Rotation(math.radians(-90.0), 4, "X")
    meshes = [o for o in bpy.data.objects if o.type == "MESH"]
    for o in meshes:  # bake world transform + frame fix into the vertex data
        if o.data.users > 1:
            o.data = o.data.copy()
        world = o.matrix_world.copy()
        o.parent = None
        o.data.transform(fix @ world)
        o.matrix_world = mathutils.Matrix.Identity(4)
    for o in [o for o in bpy.data.objects if o.type != "MESH"]:
        bpy.data.objects.remove(o, do_unlink=True)  # empties left by the importer
    return meshes


def group_into_collections(meshes):
    scene_col = bpy.context.scene.collection
    cols = {}
    for name, _, colour in GROUPS:
        c = bpy.data.collections.new(name)
        scene_col.children.link(c)
        cols[name] = (c, colour)
    for o in meshes:
        for name, prefixes, _ in GROUPS:
            if o.name.startswith(prefixes):
                c, colour = cols[name]
                for old in list(o.users_collection):
                    old.objects.unlink(o)
                c.objects.link(o)
                o.color = colour
                break
    return cols


def bounds(objs):
    lo = [math.inf] * 3
    hi = [-math.inf] * 3
    for o in objs:
        for v in o.data.vertices:
            for k in range(3):
                lo[k] = min(lo[k], v.co[k])
                hi[k] = max(hi[k], v.co[k])
    return lo, hi


def curve_polyline(name, pts, colour, radius=0.03, collection=None):
    cu = bpy.data.curves.new(name, "CURVE")
    cu.dimensions = "3D"
    cu.bevel_depth = radius
    sp = cu.splines.new("POLY")
    sp.points.add(len(pts) - 1)
    for p, xyz in zip(sp.points, pts):
        p.co = (*xyz, 1.0)
    ob = bpy.data.objects.new(name, cu)
    ob.color = colour
    (collection or bpy.context.scene.collection).objects.link(ob)
    return ob


def text(name, body, loc, size, colour, rot=(0, 0, 0), collection=None):
    cu = bpy.data.curves.new(name, "FONT")
    cu.body = body
    cu.size = size
    ob = bpy.data.objects.new(name, cu)
    ob.location = loc
    ob.rotation_euler = rot
    ob.color = colour
    (collection or bpy.context.scene.collection).objects.link(ob)
    return ob


def planform_overlay():
    """Theoretical trapezoid from the specs (same formulas as physics/geometry/planform)."""
    s = json.load(open(SPECS, encoding="utf-8"))
    b = s["dimensions"]["span_m"]["value"]
    S = s["dimensions"]["wing_area_ft2"]["value"] * 0.3048**2
    tle = math.tan(math.radians(s["wing"]["le_sweep_deg"]["value"]))
    tte = math.tan(math.radians(s["wing"]["te_sweep_deg"]["value"]))
    x0 = s["wing"]["derived_wing"]["apex_x_m"]["value"]
    cr = S / b + b * (tle - tte) / 4
    ct = cr - b / 2 * (tle - tte)
    lam = ct / cr
    mac = 2 / 3 * cr * (1 + lam + lam * lam) / (1 + lam)
    ymac = b / 6 * (1 + 2 * lam) / (1 + lam)
    z = 3.0  # above everything, for the top view
    col = bpy.data.collections.new("Overlay_planform")
    bpy.context.scene.collection.children.link(col)
    red, blue = (0.85, 0.1, 0.1, 1), (0.1, 0.3, 0.9, 1)
    tip_le = x0 + b / 2 * tle
    pts = [(x0, 0, z), (tip_le, b / 2, z), (tip_le + ct, b / 2, z), (x0 + cr, 0, z),
           (tip_le + ct, -b / 2, z), (tip_le, -b / 2, z), (x0, 0, z)]
    curve_polyline("Trapezoid", pts, red, 0.04, col)
    xm = x0 + ymac * tle
    for side in (1, -1):
        curve_polyline(f"MAC_{side}", [(xm, side * ymac, z), (xm + mac, side * ymac, z)], blue, 0.05, col)
    curve_polyline("Half_chord", [(x0 + cr / 2, -b / 2 - 0.2, z), (x0 + cr / 2, b / 2 + 0.2, z)],
                   (0.2, 0.6, 0.2, 1), 0.02, col)
    return col, dict(cr=cr, ct=ct, mac=mac, ymac=ymac, mac_le_x=xm, S=S, b=b)


def axes_triad():
    col = bpy.data.collections.new("Overlay_axes")
    bpy.context.scene.collection.children.link(col)
    L = 2.0
    o = (-1.2, -5.8, 0.0)
    spec = [("x (aft)", (L, 0, 0), (0.85, 0.1, 0.1, 1)), ("y (right)", (0, L, 0), (0.1, 0.65, 0.1, 1)),
            ("z (up)", (0, 0, L), (0.1, 0.3, 0.9, 1))]
    for label, d, c in spec:
        tip = tuple(o[k] + d[k] for k in range(3))
        curve_polyline("axis_" + label, [o, tip], c, 0.06, col)
    text("label_x", "x aft", (o[0] + L + 0.2, o[1] - 0.25, 0), 0.6, (0.85, 0.1, 0.1, 1), collection=col)
    text("label_y", "y right", (o[0] - 0.6, o[1] + L + 0.2, 0), 0.6, (0.1, 0.65, 0.1, 1), collection=col)
    return col


def setup_render():
    sc = bpy.context.scene
    sc.unit_settings.system = "METRIC"
    sc.unit_settings.scale_length = 1.0
    sc.render.engine = "BLENDER_WORKBENCH"
    sc.display.shading.light = "STUDIO"
    sc.display.shading.color_type = "OBJECT"
    sc.display.shading.show_cavity = True
    sc.display.shading.show_object_outline = True
    sc.display.shading.show_shadows = False
    sc.render.resolution_x = 1800
    sc.render.resolution_y = 1000
    sc.render.film_transparent = False
    sc.world = sc.world or bpy.data.worlds.new("World")
    sc.view_settings.view_transform = "Standard"
    sc.render.image_settings.color_mode = "RGB"
    sc.render.image_settings.compression = 100


def camera(name, loc, rot_deg, ortho_scale=None, lens=50):
    cam = bpy.data.cameras.new(name)
    if ortho_scale:
        cam.type = "ORTHO"
        cam.ortho_scale = ortho_scale
    else:
        cam.lens = lens
    cam.clip_end = 500
    ob = bpy.data.objects.new(name, cam)
    ob.location = loc
    ob.rotation_euler = [math.radians(a) for a in rot_deg]
    bpy.context.scene.collection.objects.link(ob)
    return ob


def render(cam, filename, hide=()):
    sc = bpy.context.scene
    sc.camera = cam
    hidden = []
    for c in hide:
        if not c.hide_render:
            c.hide_render = True
            hidden.append(c)
    sc.render.filepath = os.path.join(OUT_RENDERS, filename)
    bpy.ops.render.render(write_still=True)
    for c in hidden:
        c.hide_render = False
    print("RENDERED", filename)


def main():
    clear_scene()
    meshes = import_glb_in_G()
    cols = group_into_collections(meshes)
    lo, hi = bounds(meshes)
    print("BOUNDS-G x [%.3f, %.3f] y [%.3f, %.3f] z [%.3f, %.3f]" % (lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))
    # Must match the C++ measurement (validation/gate0_geometry/results/glb_measure.json).
    ref = json.load(open(os.path.join(ROOT, "validation", "gate0_geometry", "results", "glb_measure.json")))
    for k, axis in enumerate(("length", "span", "height")):
        d = hi[k] - lo[k]
        assert abs(d - ref["overall"][axis]["mesh_m"]) < 1e-4, (axis, d)
    print("BOUNDS-MATCH-CPP yes")

    overlay, pf = planform_overlay()
    axes = axes_triad()
    setup_render()
    os.makedirs(OUT_RENDERS, exist_ok=True)
    cx = (lo[0] + hi[0]) / 2
    gear = cols["Gear"][0]

    # Top view: camera above looking down -z; nose on the left (image right = +x aft, image up = +y).
    top = camera("Cam_top", (cx, 0, 30), (0, 0, 0), ortho_scale=25.5)
    render(top, "yf23_top_planform.png", hide=(gear,))
    render(top, "yf23_top.png", hide=(gear, overlay))
    # Side view from the left (-y) looking along +y; nose on the left.
    side = camera("Cam_side", (cx, -40, 0), (90, 0, 0), ortho_scale=23)
    render(side, "yf23_side.png", hide=(overlay, axes))
    # Front view from ahead of the nose (-x), looking aft (+x); the left wing appears on the right.
    front = camera("Cam_front", (-40, 0, 0), (90, 0, -90), ortho_scale=15)
    render(front, "yf23_front.png", hide=(overlay, axes))
    # Three-quarter perspective from ahead, left and above, aimed at (10, 0, 0).
    q = camera("Cam_3q", (-12, -22, 10), (72, 0, -45), lens=60)
    render(q, "yf23_threequarter.png", hide=(overlay, axes))

    print("PLANFORM", json.dumps({k: round(v, 4) for k, v in pf.items()}))
    bpy.context.scene.camera = q
    bpy.ops.wm.save_as_mainfile(filepath=OUT_BLEND, compress=True)
    print("SAVED", OUT_BLEND)


main()
