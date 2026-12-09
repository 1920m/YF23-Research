"""Convert a FlightGear AC3D (.ac) model into OBJ / GLB / STL with trimesh.

Usage:
    python ac3d_convert.py <model.ac> <out_dir>

AC3D is a plain-text format: a tree of OBJECTs, each with its own
local transform (rot = 3x3 matrix, loc = translation), a vertex list
and a list of polygon "surfaces" that index into it. Child objects
inherit their parents' transforms.
"""
import sys
import os
import json
import numpy as np
import trimesh


def parse_ac(path):
    with open(path, "r", errors="replace") as f:
        lines = [ln.strip() for ln in f]
    i = 0
    materials = []
    while not lines[i].startswith("OBJECT"):
        if lines[i].startswith("MATERIAL"):
            parts = lines[i].split()
            rgb = [float(x) for x in parts[parts.index("rgb") + 1:parts.index("rgb") + 4]]
            materials.append(rgb)
        i += 1

    def read_object(i, parent_rot, parent_loc, out):
        assert lines[i].startswith("OBJECT"), lines[i]
        name, rot, loc = "", np.eye(3), np.zeros(3)
        verts, faces, mats = None, [], []
        i += 1
        while True:
            ln = lines[i]
            key = ln.split(" ", 1)[0]
            if key == "name":
                name = ln.split(" ", 1)[1].strip('"')
                i += 1
            elif key == "rot":
                rot = np.array([float(x) for x in ln.split()[1:10]]).reshape(3, 3)
                i += 1
            elif key == "loc":
                loc = np.array([float(x) for x in ln.split()[1:4]])
                i += 1
            elif key == "data":
                n = int(ln.split()[1])
                i += 1
                consumed = 0
                while consumed < n:  # data block may span lines
                    consumed += len(lines[i]) + 1
                    i += 1
            elif key == "numvert":
                n = int(ln.split()[1])
                verts = np.array([[float(x) for x in lines[i + 1 + k].split()[:3]] for k in range(n)])
                i += n + 1
            elif key == "numsurf":
                n = int(ln.split()[1])
                i += 1
                for _ in range(n):
                    flags = int(lines[i].split()[1], 0)
                    i += 1
                    mat = 0
                    if lines[i].startswith("mat"):
                        mat = int(lines[i].split()[1])
                        i += 1
                    nref = int(lines[i].split()[1])
                    idx = [int(lines[i + 1 + k].split()[0]) for k in range(nref)]
                    i += nref + 1
                    if (flags & 0xF) == 0 and nref >= 3:  # polygon (not a line)
                        for k in range(1, nref - 1):  # fan triangulation
                            faces.append([idx[0], idx[k], idx[k + 1]])
                            mats.append(mat)
            elif key == "kids":
                nkids = int(ln.split()[1])
                i += 1
                world_rot = parent_rot @ rot
                world_loc = parent_rot @ loc + parent_loc
                if verts is not None and faces:
                    v = verts @ world_rot.T + world_loc
                    out.append((name, v, np.array(faces), mats))
                for _ in range(nkids):
                    i = read_object(i, world_rot, world_loc, out)
                return i
            else:
                i += 1  # texture, texrep, crease, url, ...

    out = []
    read_object(i, np.eye(3), np.zeros(3), out)
    return out, materials


def main(src, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    parts, materials = parse_ac(src)
    scene = trimesh.Scene()
    summary = {}
    for name, v, f, mats in parts:
        m = trimesh.Trimesh(vertices=v, faces=f, process=False)
        rgb = materials[mats[0]] if materials and mats[0] < len(materials) else [0.5, 0.5, 0.5]
        m.visual.face_colors = (np.array(rgb + [1.0]) * 255).astype(np.uint8)
        key = name
        n = 2
        while key in summary:
            key = f"{name}_{n}"
            n += 1
        scene.add_geometry(m, node_name=key, geom_name=key)
        summary[key] = {"faces": int(len(f)), "verts": int(len(v))}
    lo, hi = scene.bounds
    print("parts:", len(parts), "bounds min", lo.round(3), "max", hi.round(3), "extent", (hi - lo).round(3))
    base = os.path.join(out_dir, "yf23_fgfs")
    scene.export(base + ".glb")
    scene.export(base + ".obj")
    with open(base + "_parts.json", "w") as fp:
        json.dump(summary, fp, indent=1)
    return scene


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
