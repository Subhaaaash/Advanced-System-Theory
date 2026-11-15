"""Task 3 — spring-mass-damper  m p'' + d v + c p = K_F F,  y = p.

omega_n = sqrt(c/m), zeta = d/(2 sqrt(m c)), K = K_F/c, u = F.
Step responses for zeta < 1, zeta = 1, zeta > 1.

Run:  python task3_second_order.py      (writes figures/task3_step_cases.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from scipy.signal import step
from common import check, save

t = sp.symbols("t", positive=True); s = sp.symbols("s")
m, d, c, KF, K, wn = sp.symbols("m d c K_F K omega_n", positive=True)
z = sp.symbols("zeta", positive=True)

print("(a), (b)")
wn_ = sp.sqrt(c / m); z_ = d / (2 * sp.sqrt(m * c)); K_ = KF / c
check("2 zeta omega_n = d/m, omega_n^2 = c/m, K omega_n^2 = K_F/m",
      sp.simplify(2 * z_ * wn_ - d / m) == 0 and sp.simplify(wn_**2 - c / m) == 0 and sp.simplify(K_ * wn_**2 - KF / m) == 0)
G = K * wn**2 / (s**2 + 2 * z * wn * s + wn**2)
check("G(s) = K_F/(m s^2 + d s + c)", sp.simplify(G.subs({K: K_, wn: wn_, z: z_}) - KF / (m * s**2 + d * s + c)) == 0)

print("(c)")
wd = wn * sp.sqrt(1 - z**2)
y_under = K * (1 - sp.exp(-z * wn * t) * (sp.cos(wd * t) + z / sp.sqrt(1 - z**2) * sp.sin(wd * t)))
y_crit = K * (1 - (1 + wn * t) * sp.exp(-wn * t))
r = sp.sqrt(z**2 - 1); s1, s2 = -wn * (z - r), -wn * (z + r)
y_over = K * (1 + (s2 * sp.exp(s1 * t) - s1 * sp.exp(s2 * t)) / (s1 - s2))
for name, y, zz in (("underdamped", y_under, sp.Rational(1, 5)), ("critical", y_crit, 1), ("overdamped", y_over, 2)):
    ode = y.diff(t, 2) + 2 * z * wn * y.diff(t) + wn**2 * y - K * wn**2
    ok = all(abs(complex(sp.N(e.subs({z: zz, wn: 3, K: 2, t: tv})))) < 1e-9
             for e in (ode,) for tv in (0.1, 0.7, 2.3)) if name != "critical" else sp.simplify(ode.subs(z, 1)) == 0
    ic = sp.simplify(y.subs({z: zz}).subs(t, 0)) == 0 and sp.simplify(y.diff(t).subs({z: zz}).subs(t, 0)) == 0
    check(f"{name}: solves the ODE, y(0) = y'(0) = 0", ok and ic)
check("underdamped equals the lecture form K[1 - e^{-zeta wn t}/sqrt(1-zeta^2) sin(wd t + arccos zeta)]",
      all(abs(float(sp.N((y_under - K * (1 - sp.exp(-z * wn * t) / sp.sqrt(1 - z**2) * sp.sin(wd * t + sp.acos(z)))).subs({z: 0.3, wn: 2, K: 1, t: tv})))) < 1e-12 for tv in (0.2, 1.5, 4)))

tt = np.linspace(0, 12, 600)
fig, ax = plt.subplots(figsize=(6.6, 3.8))
for zz, lab in ((0.2, r"$\zeta = 0.2$ (underdamped)"), (1.0, r"$\zeta = 1$ (critically damped)"), (2.0, r"$\zeta = 2$ (overdamped)")):
    _, ys = step(([1.0], [1, 2 * zz, 1]), T=tt)
    ax.plot(tt, ys, lw=2, label=lab)
ax.axhline(1, color="grey", ls="--", lw=1)
ax.set_xlabel(r"$\omega_n t$"); ax.set_ylabel("$y/K$"); ax.grid(alpha=0.3); ax.legend()
ax.set_title("Task 3(c): normalized step responses", fontsize=10)
save(fig, "task3_step_cases.png")
