#pragma once
// Gate 5 (part 2): linearised supersonic lifting surface for a flat planar wing (z = 0 of frame G, free stream along
// +x_G, Mach M > 1, B = sqrt(M^2 - 1)). Audited in scripts/audit/05b_supersonic_wing.py.
//  - Kernel (finite part over the forward Mach cone):
//      w(x, y)/V = (1/4 pi) FP-integral dCp(xi, eta) (x - xi) / ((y - eta)^2 sqrt((x - xi)^2 - B^2 (y - eta)^2)).
//  - The wing is covered by rectangular boxes of uniform lifting pressure dCp = Cp_lower - Cp_upper, aligned with x
//    and y; a box's influence is a sum of four closed-form "corner" functions. The boundary condition w = -V alpha is
//    applied at each box centre; boxes whose centre is off the planform carry no load (the wake and the region ahead
//    of a subsonic leading edge carry no pressure jump in linear theory), so no Kutta condition is needed.
//  - A point only feels its forward Mach cone, so rows are solved one after another from the front (marching).
//    With box length dx <= B dy / 2 a box centre does not see its neighbours in the same row and each row is explicit.
//    Mach boxes (dx = B dy) are unstable behind subsonic leading edges (errors grow exponentially downstream), so
//    the aspect is limited to dx / (B dy) <= 0.5, where every case tried is stable.
// Model limits (REGISTER R-031/R-032): linear theory (thin wing, small alpha, M not close to 1 and not hypersonic);
// the swept edges are resolved as staircases, so convergence is about first order; flat wing (no camber, twist).
#include <yf23_physics/aero/vlm.hpp>
#include <yf23_physics/geometry/planform.hpp>

#include <Eigen/Core>

#include <functional>

namespace yf23::aero {

// Upwash integral of a unit uniform load on the quarter plane xi >= 0, eta >= 0, seen from (X, Y) (audited):
//   0 if X <= 0 or Y <= -X/B;  -B pi if Y >= X/B;  -sqrt(X^2 - B^2 Y^2)/Y - B asin(B Y/X) - B pi/2 otherwise.
// Singular (a concentrated trailing vortex) on the line Y = 0 inside the cone.
double supersonic_corner(double X, double Y, double B);

struct SupersonicPlanform {
    std::function<double(double)> x_le, x_te;  // leading- and trailing-edge x (frame G) at span station y
    double half_span = 0.0;
};
SupersonicPlanform supersonic_planform(const geometry::TrapezoidalWing& w);

struct SupersonicGrid {
    int ny = 64;          // boxes across the whole span (even, so the root is a box edge)
    double aspect = 0.5;  // largest dx / (B dy), in (0, 0.5]; dx is then shortened to fit whole rows in the x extent
};

struct SupersonicLiftResult {
    double CL_alpha = 0, Cm_alpha = 0, x_np_m = 0;  // per radian; Cm about ref.moment_ref_G, nose up positive
    double max_abs_dcp = 0;                          // largest |dCp| per radian (a stability monitor)
    int nx = 0, ny = 0;
    double x0 = 0, dx = 0, dy = 0;  // box (i, j): x in [x0 + i dx, x0 + (i+1) dx], y in [-b/2 + j dy, -b/2 + (j+1) dy]
    Eigen::MatrixXd dcp;            // lifting pressure per radian of alpha, nx x ny, zero off the wing
};

SupersonicLiftResult supersonic_lift(const SupersonicPlanform& planform, double mach, const Reference& ref,
                                     SupersonicGrid grid = {});

}  // namespace yf23::aero
