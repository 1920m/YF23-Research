# PROTOTYPE from the first study pack. Paths assume it is run from the folder holding the converted FlightGear model;
# it will be rewritten as a proper tool when we do Gate 0 together.
"""Turn the converted FlightGear YF-23 into usable geometry files.

Body frame used everywhere in this project (same as OpenVSP):
  x = aft from the nose tip (m), y = to the right wing (m), z = up (m)
"""
import numpy as np, trimesh, json, scipy.ndimage as ndi
from skimage import measure

s = trimesh.load("geometry/yf23_fgfs.glb")
T = np.array([[1, 0, 0, 10.0], [0, 0, -1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])  # AC (x aft, y up, z side) -> body
parts = {}
for name, g in s.geometry.items():
    g = g.copy(); g.apply_transform(T); parts[name] = g
scene = trimesh.Scene()
for n, g in parts.items(): scene.add_geometry(g, node_name=n, geom_name=n)
scene.export("geometry/yf23_fgfs_full.glb"); scene.export("geometry/yf23_fgfs_full.obj")

skip = ("UC-", "CPT-")  # landing gear + cockpit interior/pilot
air = trimesh.util.concatenate([g for n, g in parts.items() if not n.startswith(skip)])
gearup = trimesh.util.concatenate([g for n, g in parts.items() if not n.startswith(skip) or n.startswith("CPT-Canopy")])
air.export("geometry/yf23_airframe_surface.stl")
lo, hi = air.bounds
print("airframe extent (m): length %.2f span %.2f height %.2f" % tuple(hi - lo))
print("watertight raw:", air.is_watertight)

# --- Printable solid: voxelise the surface shell, fill the inside, re-mesh ---
pitch = 0.02  # m  (0.28 mm at 1:72)
shell = gearup  # airframe + canopy frame and glass, no gear or cockpit interior
pts, _ = trimesh.sample.sample_surface(shell, int(shell.area / pitch**2 * 6), seed=1)
pts = np.vstack([pts, shell.vertices])
origin = shell.bounds[0] - 4 * pitch
idx = np.floor((pts - origin) / pitch).astype(int)
shape = idx.max(0) + 5
grid = np.zeros(shape, bool); grid[tuple(idx.T)] = True
print("grid", shape, "surface area m2 %.0f" % shell.area)
closed = ndi.binary_closing(grid, structure=np.ones((3, 3, 3)), iterations=2)
# fill each cross-section (y-z plane) separately: the intakes, nozzles are open
# at the ends, so a 3D flood fill leaks, but every slice is a closed loop
solid = np.stack([ndi.binary_fill_holes(sl) for sl in closed])
# a few slices have tiny gaps and stay empty: bridge them from their neighbours along x
solid |= ndi.binary_closing(solid, structure=np.ones((9, 1, 1)))
print("voxels: shell %d, after fill %d" % (closed.sum(), solid.sum()))
np.save("/tmp/solid.npy", solid)
verts, faces, _, _ = measure.marching_cubes(solid.astype(np.uint8), 0.5)
verts = verts * pitch + origin + pitch / 2
solid_mesh = trimesh.Trimesh(verts, faces)
trimesh.smoothing.filter_taubin(solid_mesh, iterations=10)
if solid_mesh.volume < 0: solid_mesh.invert()
import manifold3d
man = manifold3d.Manifold(manifold3d.Mesh(vert_properties=np.asarray(solid_mesh.vertices, np.float32), tri_verts=np.asarray(solid_mesh.faces, np.uint32)))
print("manifold status:", man.status())
man = man.simplify(pitch * 0.15)
mm = man.to_mesh()
solid_mesh = trimesh.Trimesh(mm.vert_properties[:, :3], mm.tri_verts)
solid_mesh = max(solid_mesh.split(only_watertight=False), key=lambda m: len(m.faces))
print("solid watertight:", solid_mesh.is_watertight, "faces", len(solid_mesh.faces), "volume m3 %.2f" % solid_mesh.volume)
for scale, tag in [(1/72, "1-72"), (1/48, "1-48")]:
    m = solid_mesh.copy(); m.apply_scale(scale * 1000)  # mm
    m.apply_translation(-m.bounds[0])
    m.export(f"geometry/yf23_print_solid_{tag}_mm.stl")
    print(tag, "size mm", (m.bounds[1] - m.bounds[0]).round(1))
json.dump({"frame": "x aft from nose, y right, z up, metres", "pitch_m": pitch}, open("geometry/frame.json", "w"))
