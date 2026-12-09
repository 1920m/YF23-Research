"""Gate 2 audit: rigid-body dynamics, checked with SymPy (symbolic) and mpmath (30 digits).

Euler's equations (body principal axes):  I1 w1' = (I2 - I3) w2 w3,  I2 w2' = (I3 - I1) w3 w1,  I3 w3' = (I1 - I2) w1 w2.
1. Torque-free asymmetric body, I1 < I2 < I3, M^2 > 2 E I2 (Landau & Lifshitz, Mechanics, sec. 37):
     w1 = A1 cn(tau, k), w2 = A2 sn(tau, k), w3 = A3 dn(tau, k),  tau = s t
     A1^2 = (2E I3 - M^2)/(I1 (I3 - I1)),  A2^2 = (2E I3 - M^2)/(I2 (I3 - I2)),  A3^2 = (M^2 - 2E I1)/(I3 (I3 - I1))
     s^2 = (I3 - I2)(M^2 - 2E I1)/(I1 I2 I3),  k^2 = (I2 - I1)(2E I3 - M^2)/((I3 - I2)(M^2 - 2E I1))
   Checked symbolically with sn' = cn dn, cn' = -sn dn, dn' = -k^2 sn cn, cn^2 = 1 - sn^2, dn^2 = 1 - k^2 sn^2.
2. Symmetric top I1 = I2: w1 + i w2 rotates at Omega = (I3 - I1)/I1 w3.
3. Intermediate axis: linearised growth rate lambda = w2 sqrt((I2 - I1)(I3 - I2)/(I1 I3)).
4. Quaternion kinematics q' = q (x) (0, w)/2 keeps |q| = 1 exactly (continuous time).
5. Circular orbit: v = sqrt(mu/r), period 2 pi sqrt(r^3/mu).
Prints 30-digit references for the C++ tests. Exit code 0 = all checks passed.
"""
import sys

import mpmath as mp
import sympy as sp

fails = []


def check(name, expr):
    ok = sp.simplify(expr) == 0
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


# ---- 1. Landau-Lifshitz solution -------------------------------------------------------------
# Positive parametrisation so SymPy knows every square-root argument is positive:
# I2 = I1 + p, I3 = I2 + r (p, r > 0);  u = 2E I3 - M^2 > 0,  v = M^2 - 2E I1 > 0.
I1, p_, r_, u, v_ = sp.symbols("I1 p r u v", positive=True)
I2, I3 = I1 + p_, I1 + p_ + r_
E = (u + v_) / (2 * (I3 - I1))
M2 = 2 * E * I3 - u
sn, cn, dn = sp.symbols("sn cn dn")
A1 = sp.sqrt((2 * E * I3 - M2) / (I1 * (I3 - I1)))
A2 = sp.sqrt((2 * E * I3 - M2) / (I2 * (I3 - I2)))
A3 = sp.sqrt((M2 - 2 * E * I1) / (I3 * (I3 - I1)))
s = sp.sqrt((I3 - I2) * (M2 - 2 * E * I1) / (I1 * I2 * I3))
k2 = (I2 - I1) * (2 * E * I3 - M2) / ((I3 - I2) * (M2 - 2 * E * I1))
w1, w2, w3 = A1 * cn, A2 * sn, A3 * dn
# time derivatives through the chain rule: d/dt = s d/dtau
dw1, dw2, dw3 = A1 * (-sn * dn) * s, A2 * (cn * dn) * s, A3 * (-k2 * sn * cn) * s
check("L&L: Euler eq. 1", I1 * dw1 - (I2 - I3) * w2 * w3)
check("L&L: Euler eq. 2", I2 * dw2 - (I3 - I1) * w3 * w1)
check("L&L: Euler eq. 3", I3 * dw3 - (I1 - I2) * w1 * w2)
sub = {cn: sp.sqrt(1 - sn**2), dn: sp.sqrt(1 - k2 * sn**2)}
check("L&L: energy 2E = sum I w^2", (I1 * w1**2 + I2 * w2**2 + I3 * w3**2).subs(sub) - 2 * E)
check("L&L: |L|^2 = M^2", (I1**2 * w1**2 + I2**2 * w2**2 + I3**2 * w3**2).subs(sub) - M2)

# ---- 2. symmetric top ---------------------------------------------------------------------------
t, W, I1s, I3s, w3c = sp.symbols("t W I1s I3s w3c", positive=True)
Om = (I3s - I1s) / I1s * w3c
x, y = W * sp.cos(Om * t), W * sp.sin(Om * t)
check("top: Euler eq. 1", I1s * sp.diff(x, t) - (I1s - I3s) * y * w3c)
check("top: Euler eq. 2", I1s * sp.diff(y, t) - (I3s - I1s) * w3c * x)

# ---- 3. intermediate-axis linearisation ------------------------------------------------------------
e1, e3, w2c = sp.symbols("e1 e3 w2c")
J = sp.Matrix([[0, (I2 - I3) / I1 * w2c], [(I1 - I2) / I3 * w2c, 0]])  # d(e1, e3)/dt about w = (0, w2c, 0)
lam_expected = w2c * sp.sqrt((I2 - I1) * (I3 - I2) / (I1 * I3))
check("intermediate axis: eigenvalue^2 = lambda^2", sp.prod(list(J.eigenvals().keys())) + lam_expected**2)

# ---- 4. quaternion norm ---------------------------------------------------------------------------
q0, q1, q2, q3, p, q_, r = sp.symbols("q0 q1 q2 q3 p q r", real=True)
qv = sp.Matrix([q0, q1, q2, q3])
Omega = sp.Matrix([[0, -p, -q_, -r], [p, 0, r, -q_], [q_, -r, 0, p], [r, q_, -p, 0]])  # q' = Omega q / 2
check("quaternion: d|q|^2/dt = 0", (qv.T * Omega * qv)[0])

# ---- 5. circular orbit -----------------------------------------------------------------------------
mu, R = sp.symbols("mu R", positive=True)
v = sp.sqrt(mu / R)
check("orbit: centripetal balance v^2/R = mu/R^2", v**2 / R - mu / R**2)
check("orbit: period = 2 pi R / v", 2 * sp.pi * R / v - 2 * sp.pi * sp.sqrt(R**3 / mu))

# ---- 30-digit references ----------------------------------------------------------------------------
mp.mp.dps = 30
print("\nJacobi elliptic functions (mpmath.ellipfun, parameter m = k^2):")
for u, m in [("0.3", "0.5"), ("1.7", "0.9"), ("-2.4", "0.25"), ("5.0", "0.99"), ("0.8", "0")]:
    vals = [mp.ellipfun(f, mp.mpf(u), m=mp.mpf(m)) for f in ("sn", "cn", "dn")]
    print(f"  u={u:>5} m={m:>4}: sn={vals[0]}  cn={vals[1]}  dn={vals[2]}")

print("\nTorque-free body I = (1, 2, 3), w(0) = (1, 0, 1): L&L solution at t = 0.7 and 10.0")
I = [mp.mpf(1), mp.mpf(2), mp.mpf(3)]
w0 = [mp.mpf(1), mp.mpf(0), mp.mpf(1)]
E_ = sum(I[i] * w0[i] ** 2 for i in range(3)) / 2
M2_ = sum(I[i] ** 2 * w0[i] ** 2 for i in range(3))
a1 = mp.sqrt((2 * E_ * I[2] - M2_) / (I[0] * (I[2] - I[0])))
a2 = mp.sqrt((2 * E_ * I[2] - M2_) / (I[1] * (I[2] - I[1])))
a3 = mp.sqrt((M2_ - 2 * E_ * I[0]) / (I[2] * (I[2] - I[0])))
s_ = mp.sqrt((I[2] - I[1]) * (M2_ - 2 * E_ * I[0]) / (I[0] * I[1] * I[2]))
m_ = (I[1] - I[0]) * (2 * E_ * I[2] - M2_) / ((I[2] - I[1]) * (M2_ - 2 * E_ * I[0]))
print(f"  k^2 = {m_}, s = {s_}, A = ({a1}, {a2}, {a3})")
for tt in ("0.7", "10.0"):
    tau = s_ * mp.mpf(tt)
    print(f"  t={tt}: w = ({a1 * mp.ellipfun('cn', tau, m=m_)}, {a2 * mp.ellipfun('sn', tau, m=m_)}, {a3 * mp.ellipfun('dn', tau, m=m_)})")
print(f"  period of w (4K/s) = {4 * mp.ellipk(m_) / s_}")

sys.exit(1 if fails else 0)
