#include <yf23_physics/geometry/planform.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace yf23::geometry {

TrapezoidalWing::TrapezoidalWing(const TrapezoidalWingInput& in)
    : b_(in.span_m), S_(in.area_m2), x_apex_(in.apex_x_m) {
    const double max_sweep = std::numbers::pi / 2.0;
    if (!std::isfinite(b_) || b_ <= 0.0) throw std::invalid_argument("TrapezoidalWing: span must be finite and > 0");
    if (!std::isfinite(S_) || S_ <= 0.0) throw std::invalid_argument("TrapezoidalWing: area must be finite and > 0");
    if (!std::isfinite(x_apex_)) throw std::invalid_argument("TrapezoidalWing: apex x must be finite");
    if (!(std::abs(in.le_sweep_rad) < max_sweep) || !(std::abs(in.te_sweep_rad) < max_sweep))
        throw std::invalid_argument("TrapezoidalWing: sweeps must lie strictly between -90 and 90 deg");

    tle_ = std::tan(in.le_sweep_rad);
    tte_ = std::tan(in.te_sweep_rad);
    const double d = tle_ - tte_;            // chord shrinks by d per metre of span
    cr_ = S_ / b_ + b_ * d / 4.0;            // from S = 2 * integral_0^{b/2} c(y) dy
    ct_ = cr_ - b_ * d / 2.0;

    // A tip chord within rounding of zero is a pointed tip, not an error.
    const double round_off = 64.0 * std::numeric_limits<double>::epsilon() * (std::abs(cr_) + std::abs(b_ * d / 2.0));
    if (ct_ < 0.0 && -ct_ <= round_off) ct_ = 0.0;
    if (!(cr_ > 0.0) || ct_ < 0.0)
        throw std::invalid_argument("TrapezoidalWing: area too small for these sweeps (tip chord would be negative)");

    const double lam = ct_ / cr_;
    mac_ = 2.0 / 3.0 * cr_ * (1.0 + lam + lam * lam) / (1.0 + lam);
    mac_y_ = b_ / 6.0 * (1.0 + 2.0 * lam) / (1.0 + lam);
}

double TrapezoidalWing::chord_at(double y) const {
    const double a = std::abs(y);
    if (a > b_ / 2.0) throw std::out_of_range("TrapezoidalWing::chord_at: |y| > b/2");
    return cr_ - a * (tle_ - tte_);
}

double TrapezoidalWing::le_x_at(double y) const {
    const double a = std::abs(y);
    if (a > b_ / 2.0) throw std::out_of_range("TrapezoidalWing::le_x_at: |y| > b/2");
    return x_apex_ + a * tle_;
}

}  // namespace yf23::geometry
