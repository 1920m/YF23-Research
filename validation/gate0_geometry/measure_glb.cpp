// Gate 0 step 0.3: measure the FlightGear-derived YF-23 mesh and compare its overall size with the
// published length, span and height. Evidence label: consistency check of a hobby model (class C);
// the published numbers are inputs elsewhere, so this is not validation.
// Run from the repo root: build\core-dev\validation\gate0_measure_glb.exe
#include "../common/run_meta.hpp"

#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/mesh.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>

namespace fs = std::filesystem;
using namespace yf23;

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    const fs::path glb = root / "data/yf23/geometry/yf23_fgfs_full.glb";
    const auto specs = data::Specs::from_file(root / "data/yf23/yf23_specs.json");

    const auto mesh = geometry::load_glb(glb);
    const auto whole = geometry::measure(mesh);
    const Eigen::Vector3d size = whole.max - whole.min;

    nlohmann::json out;
    out["meta"] = validation::run_meta("tinygltf load, node transforms applied; axis-aligned bounds; "
                                       "triangle areas; divergence-theorem volume per closed part");
    out["meta"]["datasets"] = {{"yf23_fgfs_full.glb", {{"bytes", fs::file_size(glb)}, {"frame", "G"}}},
                               {"yf23_specs.json", "dimensions/length_m, span_m, height_m (class B)"}};
    out["meta"]["tolerances"] = {{"weld_m", 1e-6}};
    out["meta"]["assumptions"] = {"R-001"};
    out["meta"]["evidence"] = "consistency check of a class-C hobby model against class-B published dimensions";

    std::printf("YF-23 mesh: %zu parts, %zu triangles, %zu vertices\n", mesh.parts.size(), mesh.triangles.size(),
                mesh.vertices.size());
    std::printf("bounds G: x [%.3f, %.3f]  y [%.3f, %.3f]  z [%.3f, %.3f] m\n", whole.min.x(), whole.max.x(),
                whole.min.y(), whole.max.y(), whole.min.z(), whole.max.z());
    std::printf("\n%-8s %10s %10s %9s\n", "", "mesh [m]", "spec [m]", "diff");

    const struct { const char* name; const char* key; double mesh; } dims[] = {
        {"length", "dimensions/length_m", size.x()},
        {"span", "dimensions/span_m", size.y()},
        {"height", "dimensions/height_m", size.z()},
    };
    for (const auto& d : dims) {
        const auto s = specs.number(d.key);
        const double rel = (d.mesh - s.si) / s.si;
        std::printf("%-8s %10.3f %10.3f %+8.2f%%\n", d.name, d.mesh, s.si, 100.0 * rel);
        out["overall"][d.name] = {{"mesh_m", d.mesh}, {"spec_m", s.si}, {"spec_class", std::string(1, s.cls)},
                                  {"rel_diff", rel}};
    }
    // Left-right symmetry of the model about y = 0 (should be ~0 for a symmetric model).
    out["overall"]["y_asymmetry_m"] = whole.max.y() + whole.min.y();
    out["overall"]["nose_x_m"] = whole.min.x();
    out["overall"]["surface_area_m2"] = whole.area_m2;
    out["overall"]["closed"] = whole.closed;
    out["overall"]["open_edges"] = whole.open_edges;
    out["overall"]["nonmanifold_edges"] = whole.nonmanifold_edges;
    std::printf("\ny asymmetry %.4f m, nose at x = %.4f m, surface area %.2f m2, open edges %zu, non-manifold %zu\n",
                whole.max.y() + whole.min.y(), whole.min.x(), whole.area_m2, whole.open_edges,
                whole.nonmanifold_edges);

    std::size_t n_closed = 0;
    std::printf("\n%-28s %6s %8s %8s %8s %9s %7s %9s\n", "part", "tris", "x0", "x1", "dy", "area", "closed", "vol");
    for (const auto& part : mesh.parts) {
        const auto p = geometry::measure(geometry::extract_part(mesh, part));
        n_closed += p.closed;
        nlohmann::json j = {{"name", part.name}, {"triangles", part.count},
                            {"min", {p.min.x(), p.min.y(), p.min.z()}}, {"max", {p.max.x(), p.max.y(), p.max.z()}},
                            {"area_m2", p.area_m2}, {"closed", p.closed}, {"open_edges", p.open_edges}};
        if (p.closed) j["volume_m3"] = p.volume_m3;
        out["parts"].push_back(j);
        std::printf("%-28.28s %6zu %8.3f %8.3f %8.3f %9.3f %7s %9s\n", part.name.c_str(), part.count, p.min.x(),
                    p.max.x(), p.max.y() - p.min.y(), p.area_m2, p.closed ? "yes" : "no",
                    p.closed ? std::format("{:.4f}", p.volume_m3).c_str() : "-");
    }
    std::printf("\n%zu of %zu parts are closed surfaces\n", n_closed, mesh.parts.size());

    const fs::path res = root / "validation/gate0_geometry/results";
    fs::create_directories(res);
    std::ofstream(res / "glb_measure.json") << out.dump(2) << '\n';
    std::printf("wrote %s\n", (res / "glb_measure.json").string().c_str());
}
