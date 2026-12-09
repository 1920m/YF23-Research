"""Gate 1 audit: U.S. Standard Atmosphere 1976 (0-86 km), derived and checked with SymPy.

Model (USSA 1976, NOAA-S/T 76-1562):
  geopotential height   H = r0 Z / (r0 + Z)               (g0 dH = g dZ,  g = g0 (r0/(r0+Z))^2)
  hydrostatics          dP/dH = -rho g0
  ideal gas             rho = P M0 / (R* T_M)              (T_M = molecular-scale temperature)
  layers                T_M = T_Mb + L_b (H - H_b)
  gradient layer        P = P_b [T_Mb / T_M]^(g0 M0 / (R* L_b))
  isothermal layer      P = P_b exp(-g0 M0 (H - H_b) / (R* T_Mb))
  speed of sound        a = sqrt(gamma R* T_M / M0)
  Sutherland viscosity  mu = beta T^(3/2) / (T + S)
Checks: both layer solutions satisfy the ODE; the gradient form tends to the isothermal form as L -> 0;
H(Z) inverts and dH/dZ = g/g0; continuity of P at every base; 30-digit reference values for the tests.
Run: .venv\\Scripts\\python.exe scripts\\audit\\01_atmosphere.py   (exit code 0 = all checks passed)
"""
import sys

import sympy as sp

H, Hb, Z, L, Tb, Pb, r0, g0, M0, Rs = sp.symbols("H H_b Z L T_Mb P_b r_0 g_0 M_0 R_star", positive=True)
Lr = sp.Symbol("L", real=True, nonzero=True)
fails = []


def check(name, expr):
    ok = sp.simplify(expr) == 0
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)


TM = Tb + Lr * (H - Hb)
P_grad = Pb * (Tb / TM) ** (g0 * M0 / (Rs * Lr))
P_iso = Pb * sp.exp(-g0 * M0 * (H - Hb) / (Rs * Tb))
rho = lambda P, T: P * M0 / (Rs * T)

check("gradient layer satisfies dP/dH = -rho g0", sp.diff(P_grad, H) + rho(P_grad, TM) * g0)
check("isothermal layer satisfies dP/dH = -rho g0", sp.diff(P_iso, H) + rho(P_iso, Tb) * g0)
check("gradient layer gives P_b at its base", P_grad.subs(H, Hb) - Pb)
lim = sp.limit(g0 * M0 / (Rs * Lr) * sp.log(Tb / TM), Lr, 0)   # log(P/P_b) of the gradient form
check("gradient form -> isothermal form as L -> 0", lim + g0 * M0 * (H - Hb) / (Rs * Tb))

Hz = r0 * Z / (r0 + Z)
check("Z(H) = r0 H / (r0 - H) inverts H(Z)", (r0 * H / (r0 - H)).subs(H, Hz) - Z)
check("dH/dZ = g/g0 = (r0/(r0+Z))^2", sp.diff(Hz, Z) - (r0 / (r0 + Z)) ** 2)

# ---- 30-digit reference values with the adopted USSA 1976 constants ----
sp_mp = 30
C = dict(g0=sp.Rational("9.80665"), Rs=sp.Rational("8314.32"), M0=sp.Rational("28.9644"),
         r0=sp.Integer(6356766), gamma=sp.Rational("1.4"), beta=sp.Rational("1.458e-6"), S=sp.Rational("110.4"),
         P0=sp.Integer(101325), T0=sp.Rational("288.15"))
Hbs = [0, 11000, 20000, 32000, 47000, 51000, 71000, 84852]           # m'
Lbs = [sp.Rational("-0.0065"), 0, sp.Rational("0.001"), sp.Rational("0.0028"), 0, sp.Rational("-0.0028"), sp.Rational("-0.002")]
k = C["g0"] * C["M0"] / C["Rs"]

Tbs, Pbs = [C["T0"]], [C["P0"]]
for i in range(7):
    dH = Hbs[i + 1] - Hbs[i]
    T_top = Tbs[i] + Lbs[i] * dH
    P_top = Pbs[i] * sp.exp(-k * dH / Tbs[i]) if Lbs[i] == 0 else Pbs[i] * (Tbs[i] / T_top) ** (k / Lbs[i])
    Tbs.append(T_top)
    Pbs.append(P_top)


def state(Zm):
    """Exact model state at geometric altitude Zm (m), evaluated to 30 digits."""
    Zm = sp.Rational(Zm)
    Hm = C["r0"] * Zm / (C["r0"] + Zm)
    i = max(j for j in range(7) if Hbs[j] <= Hm) if Hm >= 0 else 0
    T = Tbs[i] + Lbs[i] * (Hm - Hbs[i])
    P = Pbs[i] * sp.exp(-k * (Hm - Hbs[i]) / Tbs[i]) if Lbs[i] == 0 else Pbs[i] * (Tbs[i] / T) ** (k / Lbs[i])
    rho_ = P * C["M0"] / (C["Rs"] * T)
    a = sp.sqrt(C["gamma"] * C["Rs"] * T / C["M0"])
    mu = C["beta"] * T ** sp.Rational(3, 2) / (T + C["S"])
    return {k_: sp.N(v, sp_mp) for k_, v in dict(H=Hm, T_M=T, P=P, rho=rho_, a=a, mu=mu).items()}


print("\nLayer bases (geopotential): T_Mb [K], P_b [Pa]")
for i in range(8):
    print(f"  H_b = {Hbs[i]:>6} m'  T_Mb = {sp.N(Tbs[i], 12)}  P_b = {sp.N(Pbs[i], 15)}")

print("\n30-digit model values at geometric altitudes (T = T_M below 80 km):")
for Zm in (-5000, 0, 5000, 11000, 11019.1, 20000, 32000, 47000, 51000, 71000, 80000, 86000):
    s = state(str(Zm))
    print(f"Z = {Zm} m")
    for k_, v in s.items():
        print(f"    {k_:<4} = {v}")

# Continuity of P across each base: evaluate both layer formulas at H_b (exact by construction; checked numerically).
for i in range(1, 7):
    below = Pbs[i - 1] * (sp.exp(-k * (Hbs[i] - Hbs[i - 1]) / Tbs[i - 1]) if Lbs[i - 1] == 0 else (Tbs[i - 1] / Tbs[i]) ** (k / Lbs[i - 1]))
    check(f"P continuous at H_b = {Hbs[i]} m'", sp.N(below - Pbs[i], 40))

sys.exit(1 if fails else 0)
