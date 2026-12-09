#pragma once
// Triangle meshes: GLB loading and measurement (Gate 0 step 0.3).
// Our GLB files store geometry-frame (G) coordinates in metres directly; the loader applies the
// glTF node transforms but NO y-up -> z-up conversion (docs/CONVENTIONS.md section 5).
#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace yf23::geometry {

struct MeshPart {
    std::string name;         // glTF node name (or mesh name if the node has none)
    std::size_t first = 0;    // first triangle index
    std::size_t count = 0;    // number of triangles
};

struct TriangleMesh {
    std::vector<Eigen::Vector3d> vertices;
    std::vector<std::array<std::uint32_t, 3>> triangles;
    std::vector<MeshPart> parts;  // one per glTF node that holds a mesh
};

// The triangles of one part as a mesh of their own (shares no storage with the input).
TriangleMesh extract_part(const TriangleMesh& mesh, const MeshPart& part);

// All triangle primitives of the default scene, node transforms applied. Throws std::runtime_error.
TriangleMesh load_glb(const std::filesystem::path& path);

struct MeshProperties {
    Eigen::Vector3d min, max;      // axis-aligned bounds
    double area_m2;                // total surface area
    double volume_m3;              // divergence theorem: sum of a.(b x c)/6. Meaningful only if closed
    Eigen::Vector3d centroid;      // volume centroid (only if closed and volume != 0)
    bool closed;                   // every edge shared by exactly two triangles (after welding)
    std::size_t open_edges;        // edges used by one triangle
    std::size_t nonmanifold_edges; // edges used by more than two triangles
};

// weld_tol_m: vertices closer than this (per axis grid) count as one for the edge topology.
MeshProperties measure(const TriangleMesh& mesh, double weld_tol_m = 1e-6);

}  // namespace yf23::geometry
