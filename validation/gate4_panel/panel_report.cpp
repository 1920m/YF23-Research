// Gate 4: panel-method verification on bodies with exact solutions, on a ladder of meshes.
//   gate4_panel_report [repo_root]  -> validation/gate4_panel/results/panel_convergence.json
// Sphere and 4:1 prolate spheroid in axial flow (exact: mu = k V x, Cp = 1 - (1+k)^2 (1 - n_x^2), audit
// scripts/audit/04_panel.py); egg (radius x (1 + 0.3 x)) for d'Alembert. Errors: mu max norm / (k a), Cp area-
// weighted RMS and max, net axial force / (q pi b^2); observed orders between successive meshes; cost.
// Also the spheroid Cp along a meridian at 24 x 48 for the figure. Build with the core-rel preset (Release).
#include "../common/run_meta.hpp"

#include <yf23_physics/aero/panel.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <numbers>

namespace fs = std::filesystem;
namespace pn = yf23::aero::panel;
using Eigen::Vector3d;
using std::numbers::pi;

namespace {
double spheroid_k(double a, double b) {
    if (a <= b) return 0.5;
    const double e = std::sqrt(1 - b * b / (a * a));
    const double alpha0 = 2 * (1 - e * e) / (e * e * e) * (std::atanh(e) - e);
    return alpha0 / (2 - alpha0);
}
double exact_cp(double a, double b, double k, double x) {
    const double th = std::acos(std::clamp(x, -a, a) / a);
    const double nx = (std::cos(th) / a) / std::hypot(std::cos(th) / a, std::sin(th) / b);
    return 1 - (1 + k) * (1 + k) * (1 - nx * nx);
}
}  // namespace

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("yf23_physics aero::panel (constant source + doublet, Dirichlet, LSQ gradient)");
    out["meta"]["definitions"] = "mu_err = max|mu - k x|/(k a); cp_rms = sqrt(sum A (cp - cp_exact)^2 / sum A); "
                                 "cp_max = max|cp - cp_exact|; force = |F_x|/(q pi b^2); exact values at the surface "
                                 "point with the centroid's x; V = x_hat";
    struct Body {
        const char* name;
        double a, b, egg;
    };
    for (const Body& B : {Body{"sphere", 1.0, 1.0, 0.0}, Body{"spheroid_4to1", 2.0, 0.5, 0.0}, Body{"egg", 1.0, 1.0, 0.3}}) {
        const double k = spheroid_k(B.a, B.b);
        for (int lvl = 0; lvl < 4; ++lvl) {  // up to 48 x 96 = 4608 panels (dense N^2 memory, N^3 LU)
            const int nt = 6 << lvl, np = 12 << lvl;
            auto mesh = pn::Mesh::spheroid(B.a, B.b, nt, np);
            for (auto& v : mesh.vertices) {
                v.y() *= 1.0 + B.egg * v.x();
                v.z() *= 1.0 + B.egg * v.x();
            }
            const auto t0 = std::chrono::steady_clock::now();
            const pn::PanelMethod pm(mesh);
            const auto s = pm.solve(Vector3d::UnitX());
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            nlohmann::json row = {{"n_theta", nt}, {"n_phi", np}, {"panels", pm.size()}, {"seconds", sec},
                                  {"force", std::abs(s.force_over_q.x()) / (pi * B.b * B.b)}};
            if (B.egg == 0.0) {
                double mu = 0, rms = 0, mx = 0, area = 0;
                for (int i = 0; i < pm.size(); ++i) {
                    const double x = pm.centroids()[static_cast<size_t>(i)].x();
                    const double d = s.cp[static_cast<size_t>(i)] - exact_cp(B.a, B.b, k, x);
                    mu = std::max(mu, std::abs(s.mu(i) - k * x) / (k * B.a));
                    mx = std::max(mx, std::abs(d));
                    rms += pm.areas()[static_cast<size_t>(i)] * d * d;
                    area += pm.areas()[static_cast<size_t>(i)];
                }
                row["mu_err"] = mu;
                row["cp_rms"] = std::sqrt(rms / area);
                row["cp_max"] = mx;
                std::printf("%-14s %3dx%-3d N %5d  mu %.2e  cp_rms %.2e  cp_max %.2e  (%.1f s)\n", B.name, nt, np,
                            pm.size(), mu, std::sqrt(rms / area), mx, sec);
                if (lvl == 2 && B.a > B.b) {  // meridian phi = 0 for the figure
                    for (int i = 0; i < pm.size(); i += np)
                        out["spheroid_meridian"].push_back({{"x", pm.centroids()[static_cast<size_t>(i)].x()},
                                                            {"cp", s.cp[static_cast<size_t>(i)]},
                                                            {"cp_exact", exact_cp(B.a, B.b, k, pm.centroids()[static_cast<size_t>(i)].x())}});
                }
            } else {
                std::printf("%-14s %3dx%-3d N %5d  |Fx|/(q pi b^2) %.2e  (%.1f s)\n", B.name, nt, np, pm.size(),
                            row["force"].get<double>(), sec);
            }
            out["bodies"][B.name].push_back(row);
        }
        auto& rows = out["bodies"][B.name];
        for (const char* q : {"mu_err", "cp_rms", "cp_max", "force"}) {
            if (!rows[0].contains(q)) continue;
            nlohmann::json orders;
            for (size_t i = 0; i + 1 < rows.size(); ++i) orders.push_back(std::log2(rows[i][q].get<double>() / rows[i + 1][q].get<double>()));
            out["observed_order"][B.name][q] = orders;
        }
    }
    out["spheroid_k"] = spheroid_k(2.0, 0.5);
    const fs::path res = root / "validation/gate4_panel/results";
    fs::create_directories(res);
    std::ofstream(res / "panel_convergence.json") << out.dump(1) << '\n';
    std::printf("observed orders: %s\nwrote %s\n", out["observed_order"].dump().c_str(), (res / "panel_convergence.json").string().c_str());
}
