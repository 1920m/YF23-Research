// Gate 5 (part 1): linear compressibility.
//   gate5_compressible_report [repo_root] -> validation/gate5_compressible/results/compressible.json
// 1. 2D supersonic sections (verification cases): flat plate and 4 % diamond, linear (Ackeret), second-order
//    (Busemann) and shock-expansion theory: cl(alpha) at M = 2, zero-lift cd(M), and the per-panel Cp error of
//    the two approximations against shock-expansion as alpha -> 0 (observed orders).
// 2. YF-23 trapezoid (wing alone) at subsonic Mach numbers with the Prandtl-Glauert-Goethert vortex lattice:
//    CL_alpha, neutral point and span efficiency, Richardson-extrapolated on the Gate 3 mesh ladder at every Mach,
//    against the 1/beta rule and the Helmbold-Diederich (DATCOM) formula, which is semi-empirical (a cross-check
//    of trend, not a verification). Build with the core-rel preset.
#include "../common/run_meta.hpp"
#include "../gate3_vlm/planforms.hpp"

#include <yf23_physics/aero/gasdynamics.hpp>
#include <yf23_physics/aero/supersonic2d.hpp>
#include <yf23_physics/aero/vlm.hpp>
#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/yf23_wing.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <stdexcept>

namespace fs = std::filesystem;
namespace ae = yf23::aero;
using Eigen::Vector3d;
using std::numbers::pi;
using yf23::validation::gate3::Extrapolated;
using yf23::validation::gate3::richardson;

namespace {
constexpr double kDeg = pi / 180.0;
const char* name(ae::SupersonicTheory t) {
    return t == ae::SupersonicTheory::linear ? "linear" : t == ae::SupersonicTheory::second_order ? "second_order" : "shock_expansion";
}
constexpr ae::SupersonicTheory kTheories[] = {ae::SupersonicTheory::linear, ae::SupersonicTheory::second_order,
                                              ae::SupersonicTheory::shock_expansion};
nlohmann::json ex(const Extrapolated& x) { return {{"order", x.order}, {"value", x.value}, {"U", x.U}}; }
}  // namespace

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("yf23_physics aero::supersonic_section and aero::VortexLattice (Goethert kernel)");

    // ---------------------------------------------------------------- 1. 2D sections
    {
        auto& s2 = out["sections_2d"];
        s2["definitions"] = "chord 1; cm about the leading edge, nose up +; alpha in degrees";
        const ae::Polygon2D plate = ae::flat_plate_section(), dia = ae::diamond_section(0.04);
        for (int deg = 0; deg <= 22; ++deg) {  // M = 2: theta_max = 22.97 deg
            nlohmann::json row{{"alpha_deg", deg}};
            for (auto th : kTheories) row[name(th)] = ae::supersonic_section(plate, 2.0, deg * kDeg, th).cl;
            s2["flat_plate_M2_cl"].push_back(row);
        }
        for (double M = 1.1; M <= 4.0001; M += 0.05) {
            nlohmann::json row{{"M", M}};
            for (auto th : kTheories) {
                try {
                    row[name(th)] = ae::supersonic_section(dia, M, 0.0, th).cd;
                } catch (const std::invalid_argument&) {  // nose deflection above theta_max(M): detached bow shock
                    row[name(th)] = nullptr;
                }
            }
            row["nose_deflection_deg"] = std::atan(0.04) / kDeg;
            row["theta_max_deg"] = ae::gas::oblique_theta_max(M) / kDeg;
            row["ackeret_4t2_over_B"] = 4 * 0.04 * 0.04 / std::sqrt(M * M - 1);
            s2["diamond_t004_cd0"].push_back(row);
        }
        for (double a = 0.2; a >= 1e-3; a /= 2) {  // per-panel Cp error vs shock-expansion, flat plate, M = 2
            const auto se = ae::supersonic_section(plate, 2.0, a, ae::SupersonicTheory::shock_expansion);
            const auto li = ae::supersonic_section(plate, 2.0, a, ae::SupersonicTheory::linear);
            const auto bu = ae::supersonic_section(plate, 2.0, a, ae::SupersonicTheory::second_order);
            s2["cp_error_M2"].push_back({{"alpha_rad", a},
                                         {"linear_lower", std::abs(li.cp_lower[0] - se.cp_lower[0])},
                                         {"linear_upper", std::abs(li.cp_upper[0] - se.cp_upper[0])},
                                         {"second_order_lower", std::abs(bu.cp_lower[0] - se.cp_lower[0])},
                                         {"second_order_upper", std::abs(bu.cp_upper[0] - se.cp_upper[0])}});
        }
        const auto d4 = ae::supersonic_section(dia, 2.0, 0.0, ae::SupersonicTheory::shock_expansion);
        std::printf("diamond 4 %% at M 2, alpha 0: cd linear %.6f, second order %.6f, shock-expansion %.6f\n",
                    ae::supersonic_section(dia, 2.0, 0.0, ae::SupersonicTheory::linear).cd,
                    ae::supersonic_section(dia, 2.0, 0.0, ae::SupersonicTheory::second_order).cd, d4.cd);
    }

    // ---------------------------------------------------------------- 2. YF-23 trapezoid vs Mach
    const auto specs = yf23::data::Specs::from_file((root / "data/yf23/yf23_specs.json").string());
    const yf23::geometry::TrapezoidalWing w(yf23::geometry::yf23_wing_input(specs).input);
    const ae::Reference ref{w.area(), w.mac(), w.span(), Vector3d(w.mac_le_x() + 0.25 * w.mac(), 0, 0)};
    const double AR = w.aspect_ratio(), tan_c2 = w.tan_sweep_at_fraction(0.5);
    auto& yf = out["yf23_trapezoid"];
    yf["reference"] = {{"S_m2", w.area()}, {"mac_m", w.mac()}, {"b_m", w.span()}, {"AR", AR},
                       {"x_ref_m", ref.moment_ref_G.x()}, {"le_sweep_deg", std::atan(w.tan_sweep_at_fraction(0.0)) / kDeg},
                       {"half_chord_sweep_deg", std::atan(tan_c2) / kDeg}};
    yf["definitions"] = "CL_alpha = CL/sin(0.5 deg); x_np = x_ref - (Cm_alpha/CL_alpha) c_ref (frame G); "
                        "e = CL^2/(pi AR CDi_trefftz) at 2 deg; Goethert analogue: AR' = beta AR, tan(sweep') = tan(sweep)/beta; "
                        "Helmbold-Diederich (DATCOM, kappa = 1): 2 pi AR/(2 + sqrt(AR^2 beta^2 (1 + tan^2(half-chord sweep)/beta^2) + 4))";
    const double a = 0.5 * kDeg, a2 = 2.0 * kDeg;
    for (double M : {0.0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9}) {
        const double beta = std::sqrt(1 - M * M);
        double CLa_k[3], xnp_k[3], e_k[3];
        nlohmann::json meshes;
        for (int k = 0; k < 3; ++k) {
            const int nc = 8 << k, ns = 32 << k;
            const auto t0 = std::chrono::steady_clock::now();
            const ae::VortexLattice v({ae::trapezoid_surface(w, nc, ns)}, Vector3d::UnitX(), M);
            const auto r = v.solve({.alpha_rad = a}, ref), r2 = v.solve({.alpha_rad = a2}, ref);
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            CLa_k[k] = r.CL / std::sin(a);
            xnp_k[k] = ref.moment_ref_G.x() - (r.Cm / std::sin(a)) / CLa_k[k] * ref.chord_m;
            e_k[k] = r2.CL_trefftz * r2.CL_trefftz / (pi * AR * r2.CDi_trefftz);
            meshes.push_back({{"nc", nc}, {"ns", ns}, {"CL_alpha", CLa_k[k]}, {"x_np_m", xnp_k[k]}, {"e", e_k[k]}, {"seconds", sec}});
        }
        const Extrapolated CLa = richardson(CLa_k[0], CLa_k[1], CLa_k[2]), xnp = richardson(xnp_k[0], xnp_k[1], xnp_k[2]),
                           e = richardson(e_k[0], e_k[1], e_k[2]);
        const double helm = 2 * pi * AR / (2 + std::sqrt(AR * AR * beta * beta * (1 + tan_c2 * tan_c2 / (beta * beta)) + 4));
        yf["mach"].push_back({{"M", M}, {"beta", beta}, {"meshes", meshes}, {"CL_alpha", ex(CLa)}, {"x_np_m", ex(xnp)},
                              {"e", ex(e)}, {"analogue_AR", beta * AR},
                              {"analogue_le_sweep_deg", std::atan(w.tan_sweep_at_fraction(0.0) / beta) / kDeg},
                              {"helmbold_CL_alpha", helm}, {"cp_critical", M > 0 ? nlohmann::json(ae::gas::cp_critical(M)) : nlohmann::json()}});
        std::printf("M %.2f: CLa %.4f +- %.4f (p %.2f)  x_np %.4f +- %.4f m  e %.4f +- %.4f  Helmbold %.4f\n", M, CLa.value,
                    CLa.U, CLa.order, xnp.value, xnp.U, e.value, e.U, helm);
    }
    const fs::path res = root / "validation/gate5_compressible/results";
    fs::create_directories(res);
    std::ofstream(res / "compressible.json") << out.dump(1) << '\n';
    std::printf("wrote %s\n", (res / "compressible.json").string().c_str());
}
