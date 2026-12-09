"""Live view of the YF-23 master model inside an open Blender window.

Paste into Blender's Python Console (one line):
  p=r"C:\\Users\\CondorS\\YF23-Research\\YF23-Research\\blender\\scripts\\live_view.py"; exec(open(p).read(), {"__file__": p})

It appends blender/yf23_master.blend (and every .blend in blender/live/) into a collection "YF23 live",
without touching anything else in your scene. A timer then checks the files every 2 s: when Claude's
background scripts rewrite one of them, it is reloaded, so the model updates live.
Stop with:  bpy.app.timers.unregister(bpy.app.driver_namespace["yf23_live_timer"])
Coordinates are the project's geometry frame G (x aft from the nose, y right, z up, metres).
"""
import glob
import os

import bpy

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SOURCES = lambda: [os.path.join(ROOT, "blender", "yf23_master.blend")] + sorted(
    glob.glob(os.path.join(ROOT, "blender", "live", "*.blend")))
PARENT = "YF23 live"
_stamps = {}


def _remove_tree(col):
    for child in list(col.children):
        _remove_tree(child)
    for ob in list(col.objects):
        bpy.data.objects.remove(ob, do_unlink=True)
    bpy.data.collections.remove(col)


def _parent():
    col = bpy.data.collections.get(PARENT)
    if col is None:
        col = bpy.data.collections.new(PARENT)
        bpy.context.scene.collection.children.link(col)
    return col


def _load(path):
    """(Re)append every top-level collection of `path` under PARENT/<file name>."""
    name = os.path.splitext(os.path.basename(path))[0]
    parent = _parent()
    old = parent.children.get(name)
    if old is not None:
        _remove_tree(old)
    holder = bpy.data.collections.new(name)
    parent.children.link(holder)
    with bpy.data.libraries.load(path, link=False) as (src, dst):
        dst.collections = list(src.collections)
    nested = {c.name for c in dst.collections for c in c.children}
    for c in dst.collections:
        if c is not None and c.name not in nested:
            holder.children.link(c)
    bpy.data.orphans_purge(do_local_ids=True, do_linked_ids=True, do_recursive=True)
    print("[YF23 live] loaded", path)


def _shade_and_frame():
    for window in bpy.context.window_manager.windows:
        for area in window.screen.areas:
            if area.type != "VIEW_3D":
                continue
            shading = area.spaces.active.shading
            shading.type = "SOLID"
            shading.color_type = "OBJECT"
            shading.show_cavity = True
            area.spaces.active.clip_end = 1000
            region = next(r for r in area.regions if r.type == "WINDOW")
            with bpy.context.temp_override(window=window, area=area, region=region):
                bpy.ops.view3d.view_all()


def _tick():
    try:
        for path in SOURCES():
            if not os.path.exists(path):
                continue
            stamp = os.path.getmtime(path)
            if _stamps.get(path) != stamp:
                # Wait until the writer has finished: the stamp must be stable for one tick.
                if _stamps.get(path + "#pending") == stamp:
                    _load(path)
                    _stamps[path] = stamp
                else:
                    _stamps[path + "#pending"] = stamp
    except Exception as exc:  # keep the timer alive
        print("[YF23 live] error:", exc)
    return 2.0


old = bpy.app.driver_namespace.get("yf23_live_timer")
if old is not None and bpy.app.timers.is_registered(old):
    bpy.app.timers.unregister(old)
for p in SOURCES():
    if os.path.exists(p):
        _load(p)
        _stamps[p] = _stamps[p + "#pending"] = os.path.getmtime(p)
_shade_and_frame()
bpy.app.driver_namespace["yf23_live_timer"] = _tick
bpy.app.timers.register(_tick, first_interval=2.0, persistent=True)
print("[YF23 live] watching", len(SOURCES()), "file(s); edits by Claude appear within a few seconds")
