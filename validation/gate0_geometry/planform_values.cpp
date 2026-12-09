// Gate 0 step 0.1: write the YF-23 planform values computed by yf23_physics, with their classes,
// for the cross-checks (AeroSandbox, OpenVSP). Run from the repo root.
#include "../common/run_meta.hpp"

#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/planform.hpp>
#include <yf23_physics/geometry/yf23_wing.hpp>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

namespace fs = std::filesystem;
using namespace yf23;

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    const auto specs = data::Specs::from_file(root / "data/yf23/yf23_specs.json");
    const auto in = geometry::yf23_wing_input(specs);
    const geometry::TrapezoidalWing w(in.input);

    nlohmann::json out;
    out["meta"] = validation::run_meta("closed-form trapezoid (physics/geometry/planform), audited in "
                                       "scripts/audit/00_planform.py");
    out["meta"]["datasets"] = {{"yf23_specs.json", "span_m, wing_area_ft2, le/te_sweep_deg, apex_x_m"}};
    out["meta"]["assumptions"] = {"R-001", "R-002"};
    const std::string shape(1, in.shape_class), pos(1, in.position_class);
    const auto put = [&](const char* k, double v, const std::string& cls) {
        out["values"][k] = {{"value", v}, {"class", cls}};
        std::printf("%-14s %.15g  (class %s)\n", k, v, cls.c_str());
    };
    put("span_m", w.span(), shape);
    put("area_m2", w.area(), shape);
    put("root_chord_m", w.root_chord(), shape);
    put("tip_chord_m", w.tip_chord(), shape);
    put("taper_ratio", w.taper_ratio(), shape);
    put("aspect_ratio", w.aspect_ratio(), shape);
    put("mac_m", w.mac(), shape);
    put("mac_y_m", w.mac_y(), shape);
    put("mac_le_x_m", w.mac_le_x(), pos);
    put("apex_x_m", in.input.apex_x_m, pos);
    put("le_sweep_rad", in.input.le_sweep_rad, shape);
    put("te_sweep_rad", in.input.te_sweep_rad, shape);

    const fs::path res = root / "validation/gate0_geometry/results";
    fs::create_directories(res);
    std::ofstream(res / "planform.json") << out.dump(2) << '\n';
    std::printf("wrote %s\n", (res / "planform.json").string().c_str());
}
