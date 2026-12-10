// Gate 4 part 2: lifting wing with the Kutta wake (Morino condition mu_w = mu_upper - mu_lower).
//   gate4_lifting_report [repo_root]            -> validation/gate4_panel/results/lifting_wing.json
//   gate4_lifting_report [repo_root] --diag t [cusp]   chordwise ladder 8..96 at 16 strips (cusp: z *= 1 - x/c)
//   gate4_lifting_report [repo_root] --cap             tip-cap rows 1..16 at 16 x 32
// Rectangular wing, aspect ratio 6, NACA 00tt sections, flat tips, wake along x_G, Release build.
// Chordwise and spanwise errors differ in order and sign (diagnosis 2026-12-10: chordwise first order on thick
// sections, spanwise ~1.2), so each is extrapolated on its own ladder from a shared corner mesh, assuming they add:
//   f_inf = f(c0) + (Rc - f(c0)) + (Rs - f(c0)),  Rc, Rs = Richardson limits of the chordwise / spanwise ladders,
// with U = U_c + U_s + |cross|, cross = one off-ladder mesh minus the additive prediction (measured at t/c = 0.12).
// Thin-wing limit: quadratic in t/c through 0.12, 0.06, 0.03 at t = 0, against the Gate 3 vortex lattice.
#include "../common/run_meta.hpp"
#include "../gate3_vlm/planforms.hpp"

#include <yf23_physics/aero/panel.hpp>
#include <yf23_physics/aero/vlm.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <string>

namespace fs = std::filesystem;
namespace pn = yf23::aero::panel;
namespace ae = yf23::aero;
using yf23::validation::gate3::tapered;
using Eigen::Vector3d;
using std::numbers::pi;

namespace {
constexpr double kSpan = 6.0, kChord = 1.0, kArea = kSpan * kChord, kAR = kSpan * kSpan / kArea;
const double kAlpha = 1.0 * pi / 180.0;  // linear model: CL / sin(alpha) is the slope (pressure lift: + O(alpha^2))

struct Run {
    int nc, ns, N;
    double CLa_T, CLa_p, e, te_dcp_over_CL, seconds;
};

// cusp = true: z scaled by (1 - x/c), which keeps the leading edge and closes the trailing edge with zero angle.
Run run(double t, int nc, int ns, double wake_length = 0.0, nlohmann::json* detail = nullptr, bool cusp = false) {
    const auto t0 = std::chrono::steady_clock::now();
    auto mesh = pn::Mesh::wing({kSpan, kChord, kChord, 0.0, t}, nc, ns);
    if (cusp)
        for (auto& v : mesh.vertices) v.z() *= 1.0 - v.x() / kChord;
    const pn::PanelMethod pm(mesh, Vector3d::UnitX(), wake_length);
    const auto s = pm.solve(Vector3d(std::cos(kAlpha), 0.0, std::sin(kAlpha)));
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const double CL_T = s.trefftz_lift_over_q / kArea, CDi = s.trefftz_drag_over_q / kArea;
    const double CL_p = s.force_over_q.dot(Vector3d(-std::sin(kAlpha), 0.0, std::cos(kAlpha))) / kArea;
    // trailing-edge pressure jump on the two strips next to mid-span: the Morino condition fixes the potential jump,
    // not the pressure jump, so |Cp_u - Cp_l| shows how far the pressure Kutta condition is from holding
    double dcp = 0.0;
    for (int j : {ns / 2 - 1, ns / 2}) {
        const auto& w = pm.mesh().wake[static_cast<size_t>(j)];
        dcp = std::max(dcp, std::abs(s.cp[static_cast<size_t>(w.upper)] - s.cp[static_cast<size_t>(w.lower)]));
    }
    if (detail) {
        for (int j = 0; j < ns; ++j) {  // spanwise loading c_l c / c_ref = 2 Gamma / (V c_ref), Gamma = mu_w, V = 1
            const auto& w = pm.mesh().wake[static_cast<size_t>(j)];
            const double y = 0.5 * (pm.mesh().vertices[static_cast<size_t>(w.v0)].y() +
                                    pm.mesh().vertices[static_cast<size_t>(w.v1)].y());
            (*detail)["span_loading"].push_back({{"y", y}, {"cl_c_over_cref_per_rad", 2.0 * s.mu_wake(j) / kChord / std::sin(kAlpha)}});
        }
        // chordwise Cp on the strip just right of mid-span, at alpha = 5 deg (same LU, linear in V)
        const double a5 = 5.0 * pi / 180.0;
        const auto s5 = pm.solve(Vector3d(std::cos(a5), 0.0, std::sin(a5)));
        const int j = ns / 2;
        for (int m = 0; m < 2 * nc; ++m) {
            const auto i = static_cast<size_t>(j * 2 * nc + m);
            (*detail)["midspan_cp_alpha5"].push_back(
                {{"x", pm.centroids()[i].x()}, {"z", pm.centroids()[i].z()}, {"cp", s5.cp[i]}});
        }
        (*detail)["nc"] = nc;
        (*detail)["ns"] = ns;
    }
    return {nc, ns, pm.size(), CL_T / std::sin(kAlpha), CL_p / std::sin(kAlpha), CL_T * CL_T / (pi * kAR * CDi),
            dcp / CL_T, sec};
}

// Ratio-2 Richardson that never returns NaN: a non-monotone ladder is reported as such, with the finest value and
// the larger step as a (conservative) error bound.
struct Ext {
    double value, order, U;
    bool monotone;
};
Ext richardson(double f1, double f2, double f3) {
    const double d1 = f2 - f1, d2 = f3 - f2;
    if (!(d1 * d2 > 0.0) || std::abs(d2) >= std::abs(d1)) return {f3, 0.0, std::max(std::abs(d1), std::abs(d2)), false};
    const double p = std::log2(d1 / d2), ext = f3 + d2 / (std::pow(2.0, p) - 1.0);
    return {ext, p, std::abs(f3 - ext), true};
}
nlohmann::json to_json(const Ext& e) {
    return {{"value", e.value}, {"order", e.order}, {"U", e.U}, {"monotone", e.monotone}};
}
nlohmann::json to_json(const Run& r) {
    return {{"nc", r.nc}, {"ns", r.ns}, {"panels", r.N}, {"CLa_T", r.CLa_T}, {"CLa_p", r.CLa_p}, {"e", r.e},
            {"te_dcp_over_CL", r.te_dcp_over_CL}, {"seconds", r.seconds}};
}
void print(double t, const Run& r) {
    std::printf("t/c %.2f  %3dx%-3d N %5d  CLa_T %.5f  CLa_p %.5f  e %.4f  dCp_TE/CL %.3f  (%.1f s)\n", t, r.nc, r.ns, r.N,
                r.CLa_T, r.CLa_p, r.e, r.te_dcp_over_CL, r.seconds);
}

// Chordwise ladder nc = 24, 48, 96 at ns = 16; spanwise ladder ns = 16, 32, 64 at nc = 24; corner (24, 16).
constexpr int kNc[3] = {24, 48, 96}, kNs[3] = {16, 32, 64};
}  // namespace

int main(int argc, char** argv) {
    const fs::path root = argc > 1 ? fs::path(argv[1]) : fs::current_path();
    if (argc > 2 && std::string(argv[2]) == "--cap") {
        for (int nc : {1, 2, 4, 8, 16}) {
            const pn::PanelMethod pm(pn::Mesh::wing({kSpan, kChord, kChord, 0.0, 0.12}, 16, 32, nc));
            const auto s = pm.solve(Vector3d(std::cos(kAlpha), 0.0, std::sin(kAlpha)));
            std::printf("n_cap %2d: CLa_T %.5f\n", nc, s.trefftz_lift_over_q / kArea / std::sin(kAlpha));
        }
        return 0;
    }
    if (argc > 2 && std::string(argv[2]) == "--diag") {
        const double t = argc > 3 ? std::stod(argv[3]) : 0.12;
        const bool cusp = argc > 4 && std::string(argv[4]) == "cusp";
        for (int nc : {8, 16, 32, 64, 96}) print(t, run(t, nc, 16, 0.0, nullptr, cusp));
        return 0;
    }

    nlohmann::json out;
    out["meta"] = yf23::validation::run_meta("yf23_physics aero::panel with Kutta wake (Morino), wake along x_G");
    out["meta"]["case"] = "rectangular wing, span 6, chord 1 (AR 6), NACA 00tt (closed TE), flat tips with n_chord/8 "
                          "cap rows, cosine spacing chordwise (LE and TE) and spanwise (tips)";
    out["meta"]["definitions"] =
        "CLa_T = CL_Trefftz/sin(1 deg); CLa_p = CL_pressure/sin(1 deg), CL_pressure = F . (-sin a, 0, cos a)/(q S); "
        "e = CL_T^2/(pi AR CDi_T); te_dcp_over_CL = max |Cp_upper - Cp_lower| on the trailing-edge panels of the two "
        "mid-span strips / CL_T; nc panels per surface chordwise, ns spanwise strips";
    out["meta"]["extrapolation"] = "f_inf = Rc + Rs - f(24,16); Rc: Richardson of nc = 24, 48, 96 at ns = 16; Rs: "
                                   "Richardson of ns = 16, 32, 64 at nc = 24; U = U_c + U_s + |cross| (cross from "
                                   "f(48, 64) at t/c = 0.12)";

    const double thick[] = {0.12, 0.06, 0.03};
    nlohmann::json limit = nlohmann::json::array();
    double cross_T = 0.0, cross_p = 0.0;
    for (const double t : thick) {
        const std::string key = std::format("{:.2f}", t);
        Run c[3], s[3];
        for (int k = 0; k < 3; ++k) {
            c[k] = run(t, kNc[k], kNs[0]);
            print(t, c[k]);
            out["chordwise"][key].push_back(to_json(c[k]));
        }
        s[0] = c[0];
        for (int k = 1; k < 3; ++k) {
            s[k] = run(t, kNc[0], kNs[k]);
            print(t, s[k]);
            out["spanwise"][key].push_back(to_json(s[k]));
        }
        auto combine = [&](double Run::*f, double cross) {
            const Ext rc = richardson(c[0].*f, c[1].*f, c[2].*f), rs = richardson(s[0].*f, s[1].*f, s[2].*f);
            const double v = rc.value + rs.value - c[0].*f;
            return std::tuple{v, rc.U + rs.U + std::abs(cross), rc, rs};
        };
        if (t == 0.12) {  // cross-term check off both ladders: additive model predicts f(48, 64)
            nlohmann::json detail;
            const Run x = run(t, kNc[1], kNs[2], 0.0, &detail);
            print(t, x);
            for (const auto [f, cross] : {std::pair{&Run::CLa_T, &cross_T}, std::pair{&Run::CLa_p, &cross_p}}) {
                const auto [v, U, rc, rs] = combine(f, 0.0);
                const double predicted = v + (c[1].*f - rc.value) + (s[2].*f - rs.value);
                *cross = x.*f - predicted;
            }
            std::printf("cross term at (48, 64): CLa_T %+.5f  CLa_p %+.5f\n", cross_T, cross_p);
            out["cross_check"] = {{"mesh", to_json(x)}, {"cross_CLa_T", cross_T}, {"cross_CLa_p", cross_p}};
            out["detail_t012_48x64"] = detail;
        }
        nlohmann::json row = {{"t", t}};
        for (const auto [name, f, cross] : {std::tuple{"CLa_T", &Run::CLa_T, cross_T}, std::tuple{"CLa_p", &Run::CLa_p, cross_p},
                                            std::tuple{"e", &Run::e, 0.0}}) {
            const auto [v, U, rc, rs] = combine(f, cross);
            row[name] = v;
            row[std::string("U_") + name] = U;
            out["extrapolated"][key][name] = {{"value", v}, {"U", U}, {"chordwise", to_json(rc)}, {"spanwise", to_json(rs)}};
            std::printf("t/c %.2f  %-5s = %.5f +- %.5f   (chordwise p %.2f%s, spanwise p %.2f%s)\n", t, name, v, U, rc.order,
                        rc.monotone ? "" : " NON-MONOTONE", rs.order, rs.monotone ? "" : " NON-MONOTONE");
        }
        limit.push_back(row);
    }

    // Thin-wing limit: thickness raises the slope at O(t) (2D: about 2 pi (1 + 0.77 t/c)), so a quadratic in t through
    // the three thicknesses, evaluated at t = 0 (Lagrange weights 1/3, -2, 8/3), errors added with |weights|.
    const double w[3] = {1.0 / 3.0, -2.0, 8.0 / 3.0};
    auto at0 = [&](const char* name) {
        double v = 0.0, U = 0.0;
        for (int k = 0; k < 3; ++k) {
            v += w[k] * limit[static_cast<size_t>(k)][name].get<double>();
            U += std::abs(w[k]) * limit[static_cast<size_t>(k)][std::string("U_") + name].get<double>();
        }
        return std::pair{v, U};
    };
    double vl[3], ve[3];
    for (int lvl = 0; lvl < 3; ++lvl) {  // Gate 3 vortex lattice, same planform, ladders as in Gate 3
        const int nc = 8 << lvl, ns = 32 << lvl;
        const ae::VortexLattice v({tapered(kSpan, kChord, 0.0, 0.0, nc, ns)});
        const auto r = v.solve({.alpha_rad = kAlpha}, ae::Reference{kArea, kChord, kSpan, Vector3d(0.25, 0, 0)});
        vl[lvl] = r.CL / std::sin(kAlpha);
        ve[lvl] = r.CL_trefftz * r.CL_trefftz / (pi * kAR * r.CDi_trefftz);
        if (lvl == 2)  // span loading of the thin wing: trailing-edge ring circulation per strip (row-major i * ns + j)
            for (int j = 0; j < ns; ++j) {
                const double y0 = -0.5 * kSpan * std::cos(pi * j / ns), y1 = -0.5 * kSpan * std::cos(pi * (j + 1) / ns);
                out["vortex_lattice_span_loading"].push_back(
                    {{"y", 0.5 * (y0 + y1)}, {"cl_c_over_cref_per_rad", 2.0 * r.gamma((nc - 1) * ns + j) / kChord / std::sin(kAlpha)}});
            }
    }
    const Ext vlm = richardson(vl[0], vl[1], vl[2]), vlm_e = richardson(ve[0], ve[1], ve[2]);
    const auto [a0T, U0T] = at0("CLa_T");
    const auto [a0P, U0P] = at0("CLa_p");
    const auto [e0, Ue0] = at0("e");
    std::printf("thin limit: CLa_T %.5f +- %.5f  CLa_p %.5f +- %.5f  e %.4f +- %.4f\n", a0T, U0T, a0P, U0P, e0, Ue0);
    std::printf("vortex lattice: CLa %.5f +- %.5f  e %.4f +- %.4f\n", vlm.value, vlm.U, vlm_e.value, vlm_e.U);
    out["thin_limit"] = {{"CLa_T", {{"value", a0T}, {"U", U0T}}}, {"CLa_p", {{"value", a0P}, {"U", U0P}}},
                         {"e", {{"value", e0}, {"U", Ue0}}}, {"vortex_lattice_CLa", to_json(vlm)},
                         {"vortex_lattice_e", to_json(vlm_e)}, {"points", limit},
                         {"method", "quadratic in t/c through 0.12, 0.06, 0.03, at t = 0; U = sum |weight| U_k"}};

    // Wake length: 100, 1000 (default, bounding-box diagonal) and 10000 x the size, at 24 x 32
    for (const double f : {100.0, 1000.0, 10000.0}) {
        const Run r = run(0.12, 24, 32, f * std::hypot(kSpan, kChord));
        std::printf("wake length %6.0f x size: CLa_T %.8f  CLa_p %.8f\n", f, r.CLa_T, r.CLa_p);
        out["wake_length"].push_back({{"factor", f}, {"CLa_T", r.CLa_T}, {"CLa_p", r.CLa_p}});
    }

    const fs::path res = root / "validation/gate4_panel/results";
    fs::create_directories(res);
    std::ofstream(res / "lifting_wing.json") << out.dump(1) << '\n';
    std::printf("wrote %s\n", (res / "lifting_wing.json").string().c_str());
}
