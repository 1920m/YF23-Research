// Gate 1: write the yf23_physics USSA 1976 table (-5 km to 86 km, 500 m steps) for cross-checks and plots.
// Run from the repo root: build\core-dev\validation\gate1_atmosphere_table.exe
#include "../common/run_meta.hpp"

#include <yf23_physics/atmo/ussa1976.hpp>

#include <cstdio>
#include <filesystem>
#include <fstream>

namespace fs = std::filesystem;
namespace us = yf23::atmo::ussa1976;

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("USSA 1976 closed-form layers (physics/atmo/ussa1976), audited in "
                                             "scripts/audit/01_atmosphere.py");
    out["meta"]["assumptions"] = {"R-023"};
    out["columns"] = {"Z_m", "H_m", "T_K", "P_Pa", "rho_kg_m3", "a_m_s", "mu_Pa_s", "nu_m2_s", "g_m_s2"};
    for (double Z = us::Z_min_m; Z <= us::Z_max_m; Z += 500.0) {
        const auto s = us::at_geometric(Z);
        out["rows"].push_back({s.geometric_altitude_m, s.geopotential_altitude_m, s.temperature_K, s.pressure_Pa,
                               s.density_kg_m3, s.speed_of_sound_m_s, s.dynamic_viscosity_Pa_s,
                               s.kinematic_viscosity_m2_s, s.gravity_m_s2});
    }
    const fs::path res = root / "validation/gate1_atmosphere/results";
    fs::create_directories(res);
    std::ofstream(res / "ussa1976_table.json") << out.dump(1) << '\n';
    std::printf("wrote %zu rows to %s\n", out["rows"].size(), (res / "ussa1976_table.json").string().c_str());
}
