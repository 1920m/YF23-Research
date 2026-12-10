// Gate 3 validation: vortex lattice + Polhamus vortex lift against wind-tunnel data for sharp-edge delta wings.
//   gate3_polhamus_validation [repo_root] -> validation/gate3_vlm/results/polhamus_validation.json
// Data: NASA TN D-3767 Fig. 12 (refs. 4, 11, 12, 13 of that report), digitized by
// scripts/reference/digitize_polhamus_fig12.py into data/reference/gate3_vlm/polhamus_tnd3767/fig12_digitized.json.
// Model: Kp = dCL/da and e (Trefftz) from our vortex lattice, Richardson-extrapolated on (8,32), (16,64), (32,128);
// Ki = 1/(pi A e); Kv = (Kp - Kp^2 Ki)/cos(Lambda_LE); CL = Kp sin a cos^2 a + Kv cos a sin^2 a.
// Comparison error E = CL_model - CL_data. Validation uncertainty u_val = sqrt(u_num^2 + u_D^2): numerical
// (Richardson U propagated) and digitization (CL and alpha, the latter through the model slope). The experiments'
// own errors (balance, wall corrections, Reynolds number, finite thickness) are not given in TN D-3767 and are NOT
// included, so |E| >> u_val means model-form error plus unquantified experimental error.
// Cross-check (code vs code, not validation): our Kp, Kv against Polhamus's own (modified Multhopp lifting-surface
// theory), read from his plotted theory lines; and his theory scored against the same data, to separate the
// effect of our constants from the analogy itself. Build with core-rel.
#include "../common/run_meta.hpp"
#include "planforms.hpp"

#include <yf23_physics/aero/vlm.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <numbers>

namespace fs = std::filesystem;
namespace ae = yf23::aero;
namespace g3 = yf23::validation::gate3;
using std::numbers::pi;

namespace {
struct Stats {
    int n = 0;
    double sum = 0, sum2 = 0, max_abs = 0, rel2 = 0;
    int n_rel = 0;
    void add(double E, double CL_data, double alpha_deg) {
        ++n;
        sum += E;
        sum2 += E * E;
        max_abs = std::max(max_abs, std::abs(E));
        if (alpha_deg >= 5.0) {  // relative error only where CL is not near zero
            rel2 += (E / CL_data) * (E / CL_data);
            ++n_rel;
        }
    }
    nlohmann::json json() const {
        return {{"n", n}, {"mean_E", n ? sum / n : 0.0}, {"rms_E", n ? std::sqrt(sum2 / n) : 0.0}, {"max_abs_E", max_abs},
                {"rms_rel_E_alpha_ge_5deg", n_rel ? std::sqrt(rel2 / n_rel) : 0.0}};
    }
};
}  // namespace

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    const fs::path data_file = root / "data/reference/gate3_vlm/polhamus_tnd3767/fig12_digitized.json";
    std::ifstream in(data_file);
    if (!in) {
        std::fprintf(stderr, "cannot open %s\n", data_file.string().c_str());
        return 1;
    }
    const auto data = nlohmann::json::parse(in);

    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta(
        "yf23_physics aero::VortexLattice (Kp, e) + aero::polhamus; compared with digitized wind-tunnel CL(alpha)");
    out["meta"]["data_source"] = data["source"];
    out["meta"]["data_uncertainty"] = data["uncertainty"];
    out["meta"]["definitions"] = "E = CL_model - CL_data; u_num from Richardson U on Kp and e; u_D = hypot(u_CL, "
                                 "dCL/da * u_alpha); u_val = hypot(u_num, u_D); experimental errors not included";
    const double a_lin = 0.5 * pi / 180.0, a_tr = 2.0 * pi / 180.0;

    for (const auto& wing : data["wings"]) {
        const double A = wing["aspect_ratio"], sweep = std::atan(4.0 / A);
        double Kp_k[3], e_k[3];
        for (int k = 0; k < 3; ++k) {
            const int nc = 8 << k, ns = 32 << k;
            const ae::VortexLattice v({g3::delta(A, nc, ns)});
            const ae::Reference ref{1.0 / A, 2.0 / A, 1.0, Eigen::Vector3d::Zero()};
            const auto r = v.solve({.alpha_rad = a_lin}, ref);
            const auto r2 = v.solve({.alpha_rad = a_tr}, ref);
            Kp_k[k] = r.CL / std::sin(a_lin);
            e_k[k] = r2.CL_trefftz * r2.CL_trefftz / (pi * A * r2.CDi_trefftz);
        }
        const g3::Extrapolated Kp = g3::richardson(Kp_k[0], Kp_k[1], Kp_k[2]), e = g3::richardson(e_k[0], e_k[1], e_k[2]);
        const double Ki = 1.0 / (pi * A * e.value);
        const ae::Polhamus pol = ae::polhamus(Kp.value, Ki, sweep);
        // Kv = (Kp - Kp^2 Ki)/cos L with Ki = 1/(pi A e): propagate U_Kp and U_e (first order, absolute values).
        const double dKv_dKp = (1.0 - 2.0 * Kp.value * Ki) / std::cos(sweep);
        const double dKv_de = Kp.value * Kp.value * Ki / e.value / std::cos(sweep);
        const double U_Kv = std::abs(dKv_dKp) * Kp.U + std::abs(dKv_de) * e.U;

        const auto& th = wing["polhamus_theory_fit"];
        const ae::Polhamus his{th["Kp"].get<double>(), 0.0, th["Kv"].get<double>()};  // Ki not needed for CL

        nlohmann::json pts = nlohmann::json::array();
        Stats s_pol, s_pol_le20, s_pol_gt20, s_pot, s_lin, s_his;
        int within_2u = 0;
        for (const auto& p : wing["points"]) {
            const double ad = p["alpha_deg"], a = ad * pi / 180.0, CLd = p["CL"];
            const double sa = std::sin(a), ca = std::cos(a);
            const double CLm = pol.CL(a), CLpot = pol.CL_potential(a), CLlin = pol.Kp * a;
            const double slope = pol.Kp * (ca * ca * ca - 2.0 * sa * sa * ca) + pol.Kv * (2.0 * sa * ca * ca - sa * sa * sa);
            const double u_num = sa * ca * ca * Kp.U + ca * sa * sa * U_Kv;
            const double u_D = std::hypot(static_cast<double>(p["u_CL"]), slope * static_cast<double>(p["u_alpha_deg"]) * pi / 180.0);
            const double u_val = std::hypot(u_num, u_D), E = CLm - CLd;
            s_pol.add(E, CLd, ad);
            (ad <= 20.0 ? s_pol_le20 : s_pol_gt20).add(E, CLd, ad);
            s_pot.add(CLpot - CLd, CLd, ad);
            s_lin.add(CLlin - CLd, CLd, ad);
            s_his.add(his.CL(a) - CLd, CLd, ad);
            within_2u += std::abs(E) <= 2.0 * u_val;
            pts.push_back({{"alpha_deg", ad}, {"CL_data", CLd}, {"source_ref", p["source_ref"]}, {"CL_model", CLm},
                           {"CL_potential_only", CLpot}, {"CL_linear", CLlin}, {"CL_polhamus_1966", his.CL(a)}, {"E", E}, {"u_num", u_num}, {"u_D", u_D},
                           {"u_val", u_val}});
        }
        nlohmann::json curve;
        for (int d = 0; d <= 30; ++d)
            curve.push_back({{"alpha_deg", d}, {"CL_model", pol.CL(d * pi / 180)}, {"CL_potential_only", pol.CL_potential(d * pi / 180)}});
        char key[16];
        std::snprintf(key, sizeof key, "A%.1f", A);
        out["wings"][key] = {
            {"aspect_ratio", A}, {"le_sweep_deg", sweep * 180 / pi},
            {"Kp", {{"value", Kp.value}, {"U", Kp.U}, {"order", Kp.order}, {"ladder", Kp_k}}},
            {"e", {{"value", e.value}, {"U", e.U}, {"order", e.order}, {"ladder", e_k}}},
            {"Ki", Ki}, {"Kv", {{"value", pol.Kv}, {"U", U_Kv}}},
            {"stats_polhamus", s_pol.json()}, {"stats_polhamus_alpha_le_20", s_pol_le20.json()},
            {"stats_polhamus_alpha_gt_20", s_pol_gt20.json()}, {"stats_potential_only", s_pot.json()},
            {"stats_linear_Kp_alpha", s_lin.json()}, {"stats_polhamus_1966_constants", s_his.json()},
            {"cross_check_polhamus_1966",
             {{"Kp", th["Kp"]}, {"u_Kp", th["u_Kp"]}, {"Kv", th["Kv"]}, {"u_Kv", th["u_Kv"]},
              {"Kp_ours_minus_his_rel", Kp.value / th["Kp"].get<double>() - 1.0},
              {"Kv_ours_minus_his_rel", pol.Kv / th["Kv"].get<double>() - 1.0}}},
            {"points_within_2_u_val", within_2u}, {"points", pts}, {"curve", curve}};
        const auto j = s_pol.json(), jl = s_pol_le20.json(), jp = s_pot.json(), jn = s_lin.json(), jh = s_his.json();
        std::printf("A %.1f  sweep %.1f  Kp %.4f (U %.1e, p %.2f)  e %.4f  Ki %.4f  Kv %.3f (U %.1e) | n %2d  "
                    "Polhamus: mean E %+.3f  rms %.3f  max %.3f  rel %.1f%% (a<=20: %.1f%%) | potential only rel %.1f%% | "
                    "linear rel %.1f%% | within 2u_val: %d\n"
                    "        Polhamus 1966: Kp %.3f +- %.3f (ours %+.1f%%)  Kv %.3f +- %.3f (ours %+.1f%%)  "
                    "his theory vs data rel %.1f%%\n",
                    A, sweep * 180 / pi, Kp.value, Kp.U, Kp.order, e.value, Ki, pol.Kv, U_Kv, j["n"].get<int>(),
                    j["mean_E"].get<double>(), j["rms_E"].get<double>(), j["max_abs_E"].get<double>(),
                    100 * j["rms_rel_E_alpha_ge_5deg"].get<double>(), 100 * jl["rms_rel_E_alpha_ge_5deg"].get<double>(),
                    100 * jp["rms_rel_E_alpha_ge_5deg"].get<double>(), 100 * jn["rms_rel_E_alpha_ge_5deg"].get<double>(),
                    within_2u, th["Kp"].get<double>(), th["u_Kp"].get<double>(), 100 * (Kp.value / th["Kp"].get<double>() - 1),
                    th["Kv"].get<double>(), th["u_Kv"].get<double>(), 100 * (pol.Kv / th["Kv"].get<double>() - 1),
                    100 * jh["rms_rel_E_alpha_ge_5deg"].get<double>());
    }
    const fs::path res = root / "validation/gate3_vlm/results";
    fs::create_directories(res);
    std::ofstream(res / "polhamus_validation.json") << out.dump(1) << '\n';
    std::printf("wrote %s\n", (res / "polhamus_validation.json").string().c_str());
}
