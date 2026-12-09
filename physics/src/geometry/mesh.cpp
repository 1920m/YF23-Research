#include <yf23_physics/geometry/mesh.hpp>

#include <Eigen/Geometry>

#if defined(_MSC_VER)
#pragma warning(push, 0)
#endif
#define TINYGLTF_IMPLEMENTATION
#define TINYGLTF_NO_STB_IMAGE
#define TINYGLTF_NO_STB_IMAGE_WRITE
#define TINYGLTF_NO_EXTERNAL_IMAGE
#include <tiny_gltf.h>
#if defined(_MSC_VER)
#pragma warning(pop)
#endif

#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace yf23::geometry {
namespace {

Eigen::Matrix4d node_matrix(const tinygltf::Node& n) {
    Eigen::Matrix4d M = Eigen::Matrix4d::Identity();
    if (n.matrix.size() == 16) {  // glTF stores column-major
        for (int c = 0; c < 4; ++c)
            for (int r = 0; r < 4; ++r) M(r, c) = n.matrix[static_cast<std::size_t>(c * 4 + r)];
        return M;
    }
    Eigen::Vector3d t = Eigen::Vector3d::Zero(), s = Eigen::Vector3d::Ones();
    Eigen::Quaterniond q = Eigen::Quaterniond::Identity();
    if (n.translation.size() == 3) t = {n.translation[0], n.translation[1], n.translation[2]};
    if (n.scale.size() == 3) s = {n.scale[0], n.scale[1], n.scale[2]};
    if (n.rotation.size() == 4) q = Eigen::Quaterniond(n.rotation[3], n.rotation[0], n.rotation[1], n.rotation[2]);  // x,y,z,w
    M.topLeftCorner<3, 3>() = q.normalized().toRotationMatrix() * s.asDiagonal();
    M.topRightCorner<3, 1>() = t;
    return M;
}

// Pointer to element i of an accessor, with bounds checking.
const unsigned char* element(const tinygltf::Model& m, const tinygltf::Accessor& a, std::size_t i, std::size_t elem_bytes) {
    if (a.sparse.isSparse) throw std::runtime_error("load_glb: sparse accessors are not supported");
    const auto& view = m.bufferViews.at(static_cast<std::size_t>(a.bufferView));
    const auto& buf = m.buffers.at(static_cast<std::size_t>(view.buffer));
    const int stride = a.ByteStride(view);
    if (stride <= 0) throw std::runtime_error("load_glb: invalid byte stride");
    const std::size_t off = view.byteOffset + a.byteOffset + i * static_cast<std::size_t>(stride);
    if (off + elem_bytes > buf.data.size()) throw std::runtime_error("load_glb: accessor reads past the buffer");
    return buf.data.data() + off;
}

void add_primitive(const tinygltf::Model& m, const tinygltf::Primitive& p, const Eigen::Matrix4d& M, TriangleMesh& out) {
    if (p.mode != TINYGLTF_MODE_TRIANGLES && p.mode != -1) return;  // points/lines carry no surface
    const auto it = p.attributes.find("POSITION");
    if (it == p.attributes.end()) return;
    const auto& pa = m.accessors.at(static_cast<std::size_t>(it->second));
    if (pa.componentType != TINYGLTF_COMPONENT_TYPE_FLOAT || pa.type != TINYGLTF_TYPE_VEC3)
        throw std::runtime_error("load_glb: POSITION must be float VEC3");

    const auto base = static_cast<std::uint32_t>(out.vertices.size());
    for (std::size_t i = 0; i < pa.count; ++i) {
        float xyz[3];
        std::memcpy(xyz, element(m, pa, i, sizeof xyz), sizeof xyz);
        const Eigen::Vector4d v = M * Eigen::Vector4d(xyz[0], xyz[1], xyz[2], 1.0);
        out.vertices.emplace_back(v.head<3>());
    }

    std::vector<std::uint32_t> idx;
    if (p.indices >= 0) {
        const auto& ia = m.accessors.at(static_cast<std::size_t>(p.indices));
        for (std::size_t i = 0; i < ia.count; ++i) {
            switch (ia.componentType) {
                case TINYGLTF_COMPONENT_TYPE_UNSIGNED_BYTE: idx.push_back(*element(m, ia, i, 1)); break;
                case TINYGLTF_COMPONENT_TYPE_UNSIGNED_SHORT: { std::uint16_t v; std::memcpy(&v, element(m, ia, i, 2), 2); idx.push_back(v); break; }
                case TINYGLTF_COMPONENT_TYPE_UNSIGNED_INT: { std::uint32_t v; std::memcpy(&v, element(m, ia, i, 4), 4); idx.push_back(v); break; }
                default: throw std::runtime_error("load_glb: unsupported index type");
            }
        }
    } else {
        for (std::size_t i = 0; i < pa.count; ++i) idx.push_back(static_cast<std::uint32_t>(i));
    }
    if (idx.size() % 3 != 0) throw std::runtime_error("load_glb: index count is not a multiple of 3");
    for (std::size_t i = 0; i < idx.size(); i += 3) {
        if (idx[i] >= pa.count || idx[i + 1] >= pa.count || idx[i + 2] >= pa.count)
            throw std::runtime_error("load_glb: index out of range");
        out.triangles.push_back({base + idx[i], base + idx[i + 1], base + idx[i + 2]});
    }
}

void add_node(const tinygltf::Model& m, int node, const Eigen::Matrix4d& parent, TriangleMesh& out, int depth) {
    if (depth > 64) throw std::runtime_error("load_glb: node hierarchy too deep (cycle?)");
    const auto& n = m.nodes.at(static_cast<std::size_t>(node));
    const Eigen::Matrix4d M = parent * node_matrix(n);
    if (n.mesh >= 0) {
        const auto& mesh = m.meshes.at(static_cast<std::size_t>(n.mesh));
        MeshPart part{n.name.empty() ? mesh.name : n.name, out.triangles.size(), 0};
        for (const auto& p : mesh.primitives) add_primitive(m, p, M, out);
        part.count = out.triangles.size() - part.first;
        if (part.count > 0) out.parts.push_back(std::move(part));
    }
    for (int child : n.children) add_node(m, child, M, out, depth + 1);
}

}  // namespace

TriangleMesh load_glb(const std::filesystem::path& path) {
    tinygltf::Model model;
    tinygltf::TinyGLTF loader;
    loader.SetImageLoader([](tinygltf::Image*, const int, std::string*, std::string*, int, int,
                             const unsigned char*, int, void*) { return true; },  // textures are not needed
                          nullptr);
    std::string err, warn;
    if (!loader.LoadBinaryFromFile(&model, &err, &warn, path.string()))
        throw std::runtime_error("load_glb: cannot load " + path.string() + ": " + err);
    if (model.scenes.empty()) throw std::runtime_error("load_glb: file has no scene");
    const auto& scene = model.scenes.at(static_cast<std::size_t>(model.defaultScene >= 0 ? model.defaultScene : 0));
    TriangleMesh out;
    for (int node : scene.nodes) add_node(model, node, Eigen::Matrix4d::Identity(), out, 0);
    if (out.triangles.empty()) throw std::runtime_error("load_glb: no triangles in " + path.string());
    return out;
}

TriangleMesh extract_part(const TriangleMesh& mesh, const MeshPart& part) {
    if (part.first + part.count > mesh.triangles.size()) throw std::out_of_range("extract_part: part outside the mesh");
    TriangleMesh out;
    std::unordered_map<std::uint32_t, std::uint32_t> remap;
    for (std::size_t i = part.first; i < part.first + part.count; ++i) {
        std::array<std::uint32_t, 3> t{};
        for (std::size_t k = 0; k < 3; ++k) {
            const auto v = mesh.triangles[i][k];
            const auto [it, inserted] = remap.try_emplace(v, static_cast<std::uint32_t>(out.vertices.size()));
            if (inserted) out.vertices.push_back(mesh.vertices[v]);
            t[k] = it->second;
        }
        out.triangles.push_back(t);
    }
    out.parts.push_back({part.name, 0, out.triangles.size()});
    return out;
}

MeshProperties measure(const TriangleMesh& mesh, double weld_tol_m) {
    MeshProperties r{};
    const double inf = std::numeric_limits<double>::infinity();
    r.min = Eigen::Vector3d::Constant(inf);
    r.max = Eigen::Vector3d::Constant(-inf);
    for (const auto& v : mesh.vertices) { r.min = r.min.cwiseMin(v); r.max = r.max.cwiseMax(v); }

    Eigen::Vector3d moment = Eigen::Vector3d::Zero();
    for (const auto& t : mesh.triangles) {
        const auto& a = mesh.vertices[t[0]];
        const auto& b = mesh.vertices[t[1]];
        const auto& c = mesh.vertices[t[2]];
        r.area_m2 += 0.5 * (b - a).cross(c - a).norm();
        const double v6 = a.dot(b.cross(c));      // 6 x signed volume of the tetrahedron (origin, a, b, c)
        r.volume_m3 += v6 / 6.0;
        moment += v6 / 6.0 * (a + b + c) / 4.0;   // its centroid is (0 + a + b + c)/4
    }
    r.centroid = r.volume_m3 != 0.0 ? Eigen::Vector3d(moment / r.volume_m3) : Eigen::Vector3d::Constant(std::nan(""));

    // Edge topology on welded vertices: duplicated vertices (split normals, UV seams) count as one.
    std::map<std::array<long long, 3>, std::uint32_t> weld;
    std::vector<std::uint32_t> id(mesh.vertices.size());
    for (std::size_t i = 0; i < mesh.vertices.size(); ++i) {
        const auto& v = mesh.vertices[i];
        const std::array<long long, 3> key{std::llround(v.x() / weld_tol_m), std::llround(v.y() / weld_tol_m),
                                           std::llround(v.z() / weld_tol_m)};
        id[i] = weld.try_emplace(key, static_cast<std::uint32_t>(weld.size())).first->second;
    }
    std::unordered_map<std::uint64_t, int> edges;
    for (const auto& t : mesh.triangles) {
        for (int k = 0; k < 3; ++k) {
            std::uint64_t a = id[t[static_cast<std::size_t>(k)]], b = id[t[static_cast<std::size_t>((k + 1) % 3)]];
            if (a == b) continue;  // degenerate after welding
            if (a > b) std::swap(a, b);
            ++edges[(a << 32) | b];
        }
    }
    for (const auto& [e, n] : edges) {
        if (n == 1) ++r.open_edges;
        if (n > 2) ++r.nonmanifold_edges;
    }
    r.closed = r.open_edges == 0 && r.nonmanifold_edges == 0;
    return r;
}

}  // namespace yf23::geometry
