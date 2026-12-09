"""Render top / side / front orthographic views of a mesh to PNG (no GPU needed)."""
import sys, numpy as np, trimesh, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

def render(mesh, out, title=""):
    v, f = mesh.vertices, mesh.faces
    fig, axs = plt.subplots(1, 3, figsize=(18, 6))
    views = [("Top (x aft from nose, y span)", 0, 1, 2), ("Side (x aft from nose, z up)", 0, 2, 1), ("Front (y span, z up)", 1, 2, 0)]
    for ax, (t, a, b, depth) in zip(axs, views):
        tri = v[f]
        order = np.argsort(tri[:, :, depth].mean(1))
        n = mesh.face_normals[order]
        shade = 0.35 + 0.6 * np.abs(n[:, depth])
        polys = tri[order][:, :, [a, b]]
        ax.add_collection(PolyCollection(polys, facecolors=plt.cm.Greys_r(shade * 0.85), edgecolors="none"))
        ax.set_xlim(v[:, a].min() - .5, v[:, a].max() + .5); ax.set_ylim(v[:, b].min() - .5, v[:, b].max() + .5)
        ax.set_aspect("equal"); ax.set_title(t); ax.grid(alpha=.3)
    fig.suptitle(title); fig.tight_layout(); fig.savefig(out, dpi=110)

if __name__ == "__main__":
    m = trimesh.load(sys.argv[1], force="mesh")
    render(m, sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "")
