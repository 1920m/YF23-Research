#pragma once
// Trapezoidal wing planform (Gate 0 step 0.1).
// Geometry frame G: x aft from the nose tip, y right, z up, metres (docs/CONVENTIONS.md).
// The planform is the theoretical trapezoid extended through the fuselage to the centreline.
// Formulas derived and audited in scripts/audit/00_planform.py.

namespace yf23::geometry {

struct TrapezoidalWingInput {
    double span_m;          // b, tip to tip
    double area_m2;         // S, whole trapezoid (both halves, through the fuselage)
    double le_sweep_rad;    // leading-edge sweep, positive = swept back
    double te_sweep_rad;    // trailing-edge sweep, positive = swept back, negative = swept forward
    double apex_x_m = 0.0;  // x where the leading edges meet the centreline
};

class TrapezoidalWing {
public:
    // Throws std::invalid_argument for non-finite or non-positive span/area, sweeps
    // outside (-90, 90) deg, or an area too small for the sweeps (negative tip chord).
    explicit TrapezoidalWing(const TrapezoidalWingInput& in);

    double span() const { return b_; }
    double area() const { return S_; }
    double root_chord() const { return cr_; }      // c_r = S/b + b (tan L_LE - tan L_TE)/4
    double tip_chord() const { return ct_; }       // c_t = c_r - (b/2)(tan L_LE - tan L_TE)
    double taper_ratio() const { return ct_ / cr_; }
    double aspect_ratio() const { return b_ * b_ / S_; }
    double mac() const { return mac_; }            // (2/3) c_r (1 + l + l^2)/(1 + l)
    double mac_y() const { return mac_y_; }        // (b/6)(1 + 2l)/(1 + l)
    double mac_le_x() const { return le_x_at(mac_y_); }

    // Chord and leading-edge x at spanwise station y (either side). Throws std::out_of_range if |y| > b/2.
    double chord_at(double y) const;
    double le_x_at(double y) const;

    // tan of the sweep of the line at chord fraction n (0 = LE, 1 = TE): tan L_LE - n (tan L_LE - tan L_TE).
    double tan_sweep_at_fraction(double n) const { return tle_ - n * (tle_ - tte_); }

private:
    double b_, S_, tle_, tte_, x_apex_;
    double cr_, ct_, mac_, mac_y_;
};

}  // namespace yf23::geometry
