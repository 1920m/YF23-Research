#pragma once
// Jacobi elliptic functions and the complete elliptic integral K, for real argument and parameter m = k^2 in [0, 1].
// Used for the exact torque-free rigid-body solution (Landau & Lifshitz, Mechanics, sec. 37) in the Gate 2 tests.
// Method: arithmetic-geometric mean / descending Landen transformation, Abramowitz & Stegun 16.4 and 17.6.

namespace yf23::special {

struct JacobiSnCnDn {
    double sn, cn, dn;
};

// sn(u|m), cn(u|m), dn(u|m). m = 0: sin, cos, 1. m = 1: tanh, sech, sech. Throws for m outside [0, 1] or non-finite u.
JacobiSnCnDn jacobi_sncndn(double u, double m);

// K(m) = pi / (2 AGM(1, sqrt(1 - m))), m in [0, 1). Quarter period of sn and cn.
double ellipk(double m);

}  // namespace yf23::special
