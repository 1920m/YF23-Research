// Gate 3: vortex-lattice results for reference planforms and the YF-23 trapezoid, on a ladder of meshes.
//   gate3_vlm_report [repo_root]  -> validation/gate3_vlm/results/vlm_convergence.json
// Each case: CL_alpha (= CL / sin(alpha) at 0.5 deg), Cm_alpha about the reference point, neutral point,
// span efficiency e = CL^2 / (pi AR CDi) from the Trefftz plane; Richardson extrapolation (observed order) on the
// three finest meshes; Polhamus Kp = CL_alpha, Ki = 1/(pi AR e), Kv and CL(alpha) curves.
// Also writes yf23_panels.json: the YF-23 trapezoid at 16x64 panels, corners and loads at 5 deg (for figures and
// Blender). Build with the core-rel preset (Release).
#include "../common/run_meta.hpp"

#include <yf23_physics/aero/vlm.hpp>
#include <yf23_physics/data/specs.hpp>
#include <yf23_physics/geometry/yf23_wing.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <numbers>

namespace fs = std::filesystem;
namespace ae = yf23::aero;
using Eigen::Vector3d;
using std::numbers::pi;

namespace {
struct Case {
    std::string name;
    std::function<ae::Surface(int nc, int ns)> surface;
    ae::Reference ref;
    double AR, le_sweep_rad;
};

struct Extrapolated {
    double order, value, U;  // U = |finest - extrapolated|, the discretisation-error estimate
};
Extrapolated richardson(double f1, double f2, double f3) {  // ratio-2 ladder, coarse to fine
    const double d1 = f2 - f1, d2 = f3 - f2, p = std::log2(d1 / d2);
    const double ext = f3 + d2 / (std::pow(2.0, p) - 1.0);
    return {p, ext, std::abs(f3 - ext)};
}

// Straight-tapered planform from LE sweep, TE sweep and root chord, apex at the origin, cosine spanwise stations.
ae::Surface tapered(double b, double cr, double tan_le, double tan_te, int nc, int ns) {
    std::vector<ae::Section> sec;
    for (int j = 0; j <= ns; ++j) {
        double y = -0.5 * b * std::cos(pi * j / ns);
        if (2 * j == ns) y = 0.0;
        const double ay = std::abs(y), xle = ay * tan_le, xte = cr + ay * tan_te;
        sec.push_back({Vector3d(xle, y, 0.0), std::max(0.0, xte - xle), 0.0});
    }
    return ae::Surface::from_sections("wing", sec, nc, ae::Spacing::uniform);
}
}  // namespace

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    const auto specs = yf23::data::Specs::from_file((root / "data/yf23/yf23_specs.json").string());
    const yf23::geometry::TrapezoidalWing w(yf23::geometry::yf23_wing_input(specs).input);

    std::vector<Case> cases;
    // Rectangle AR 2 (b = 2, c = 1), reference at c/4.
    cases.push_back({"rectangle_AR2", [](int nc, int ns) { return tapered(2.0, 1.0, 0.0, 0.0, nc, ns); },
                     {2.0, 1.0, 2.0, Vector3d(0.25, 0, 0)}, 2.0, 0.0});
    // Deltas AR 1 and 2 (span 1, TE unswept), reference at the apex; c_ref = root chord.
    for (double AR : {1.0, 2.0}) {
        const double tl = 4.0 / AR, cr = 0.5 * tl;
        cases.push_back({"delta_AR" + std::to_string(static_cast<int>(AR)),
                         [tl, cr](int nc, int ns) { return tapered(1.0, cr, tl, 0.0, nc, ns); },
                         {0.5 * cr, cr, 1.0, Vector3d(0, 0, 0)}, AR, std::atan(tl)});
    }
    // YF-23 trapezoid through the centreline; reference at the MAC quarter chord.
    cases.push_back({"yf23_trapezoid", [&w](int nc, int ns) { return ae::trapezoid_surface(w, nc, ns); },
                     {w.area(), w.mac(), w.span(), Vector3d(w.mac_le_x() + 0.25 * w.mac(), 0, 0)},
                     w.aspect_ratio(), std::atan(w.tan_sweep_at_fraction(0.0))});

    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("yf23_physics aero::VortexLattice (vortex rings, fixed planar wake along x)");
    out["meta"]["definitions"] = "CL_alpha = CL/sin(0.5 deg); x_np = x_ref - (Cm_alpha/CL_alpha) c_ref (frame G); "
                                 "e = CL^2/(pi AR CDi_trefftz) at 2 deg";
    out["yf23_reference"] = {{"S_m2", w.area()}, {"mac_m", w.mac()}, {"b_m", w.span()}, {"mac_le_x_m", w.mac_le_x()}};
    const double a = 0.5 * pi / 180.0, a2 = 2.0 * pi / 180.0;
    for (const auto& c : cases) {
        double CLa_k[5], e_k[5], xnp_k[5];
        for (int k = 0; k < 5; ++k) {
            const int nc = 2 << k, ns = 8 << k;  // (2,8) ... (32,128)
            const auto t0 = std::chrono::steady_clock::now();
            const ae::VortexLattice v({c.surface(nc, ns)});
            const auto r = v.solve({.alpha_rad = a}, c.ref);
            const auto r2 = v.solve({.alpha_rad = a2}, c.ref);
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            const double CLa = r.CL / std::sin(a), Cma = r.Cm / std::sin(a);
            const double e = r2.CL_trefftz * r2.CL_trefftz / (pi * c.AR * r2.CDi_trefftz);
            CLa_k[k] = CLa;
            e_k[k] = e;
            xnp_k[k] = c.ref.moment_ref_G.x() - Cma / CLa * c.ref.chord_m;
            out["cases"][c.name].push_back({{"nc", nc}, {"ns", ns}, {"panels", v.panel_count()}, {"CL_alpha", CLa},
                                            {"Cm_alpha", Cma}, {"x_np_m", c.ref.moment_ref_G.x() - Cma / CLa * c.ref.chord_m},
                                            {"e_trefftz", e}, {"CL_trefftz_over_CL", r.CL_trefftz / r.CL}, {"seconds", sec}});
            std::printf("%-15s %2dx%-3d CLa %.5f  Cma %+.5f  e %.4f  (%.1f s)\n", c.name.c_str(), nc, ns, CLa, Cma, e, sec);
        }
        const Extrapolated Kp = richardson(CLa_k[2], CLa_k[3], CLa_k[4]), e = richardson(e_k[2], e_k[3], e_k[4]),
                           xnp = richardson(xnp_k[2], xnp_k[3], xnp_k[4]);
        const double Ki = 1.0 / (pi * c.AR * e.value);
        const ae::Polhamus pol = ae::polhamus(Kp.value, Ki, c.le_sweep_rad);
        auto ex = [](const Extrapolated& x) { return nlohmann::json{{"order", x.order}, {"value", x.value}, {"U", x.U}}; };
        nlohmann::json curve;
        for (int deg = 0; deg <= 40; deg += 2)
            curve.push_back({{"alpha_deg", deg}, {"CL_potential", pol.CL_potential(deg * pi / 180)}, {"CL_polhamus", pol.CL(deg * pi / 180)}});
        out["extrapolated"][c.name] = {{"CL_alpha", ex(Kp)}, {"e", ex(e)}, {"x_np_m", ex(xnp)},
                                       {"polhamus", {{"le_sweep_deg", c.le_sweep_rad * 180 / pi}, {"Kp", pol.Kp},
                                                     {"Ki", pol.Ki}, {"Kv", pol.Kv}, {"curve", curve}}}};
        std::printf("%-15s extrapolated: CLa %.4f (p %.2f, U %.1e)  e %.4f (p %.2f)  x_np %.4f  Kv %.4f (sweep %.1f deg)\n",
                    c.name.c_str(), Kp.value, Kp.order, Kp.U, e.value, e.order, xnp.value, pol.Kv, c.le_sweep_rad * 180 / pi);
    }
    const fs::path res = root / "validation/gate3_vlm/results";
    fs::create_directories(res);
    std::ofstream(res / "vlm_convergence.json") << out.dump(1) << '\n';
    std::printf("wrote %s\n", (res / "vlm_convergence.json").string().c_str());

    // YF-23 panel loads at 5 deg (linear model: scale with sin(alpha)), frame G.
    const auto& yc = cases.back();
    const ae::VortexLattice v({yc.surface(16, 64)});
    const double a5 = 5.0 * pi / 180.0;
    const auto r = v.solve({.alpha_rad = a5, .speed_m_s = 1.0, .density_kg_m3 = 1.0}, yc.ref);
    nlohmann::json panels;
    panels["meta"] = yf23::validation::run_meta("yf23_physics aero::VortexLattice, YF-23 trapezoid 16x64, alpha 5 deg");
    panels["meta"]["fields"] = "corners_G: 4 panel corners (LE-left, LE-right, TE-right, TE-left) in frame G (m); "
                               "dCp: lower - upper pressure coefficient; force_over_q_m2: panel force / dynamic pressure (G)";
    panels["alpha_deg"] = 5.0;
    panels["CL"] = r.CL;
    panels["Cm"] = r.Cm;
    panels["reference"] = {{"S_m2", yc.ref.area_m2}, {"c_m", yc.ref.chord_m}, {"b_m", yc.ref.span_m},
                           {"x_ref_m", yc.ref.moment_ref_G.x()}};
    const auto& sf = v.surfaces().front();
    for (int i = 0; i < sf.nc(); ++i) {
        for (int j = 0; j < sf.ns(); ++j) {
            const int k = i * sf.ns() + j;
            nlohmann::json cs;
            for (const auto& P : {sf.corner(i, j), sf.corner(i, j + 1), sf.corner(i + 1, j + 1), sf.corner(i + 1, j)})
                cs.push_back({P.x(), P.y(), P.z()});
            const Vector3d F = r.panel_force_G[static_cast<size_t>(k)] / 0.5;  // q = 1/2
            panels["panels"].push_back({{"i", i}, {"j", j}, {"corners_G", cs}, {"dCp", r.panel_dCp[static_cast<size_t>(k)]},
                                        {"force_over_q_m2", {F.x(), F.y(), F.z()}}});
        }
    }
    std::ofstream(res / "yf23_panels.json") << panels.dump() << '\n';
    std::printf("wrote %s (CL %.4f at 5 deg)\n", (res / "yf23_panels.json").string().c_str(), r.CL);
}
