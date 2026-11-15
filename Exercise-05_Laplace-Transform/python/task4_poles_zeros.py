"""Task 4 — poles, zeros and step responses.

(a) G1 = (s+1)/(s+2)^2, G2 = (1-s)/(s+2)^2, G3 = G1 e^{-s}
(b) G = (s-1)/(s^2 - 3s + 4)

Run:  python task4_poles_zeros.py      (writes figures/task4a_step.png, figures/task4b_step.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from scipy.signal import step
from common import check, save

t = sp.symbols("t", positive=True); s = sp.symbols("s")
iL = lambda F: sp.inverse_laplace_transform(F, s, t)
e2 = sp.exp(-2 * t)

print("(a)")
G1 = (s + 1) / (s + 2)**2; G2 = (1 - s) / (s + 2)**2
check("G1: zero -1, double pole -2", sp.solve(sp.numer(G1), s) == [-1] and sp.roots(sp.denom(G1), s) == {-2: 2})
check("G2: zero +1 (right half plane), double pole -2", sp.solve(sp.numer(G2), s) == [1] and sp.roots(sp.denom(G2), s) == {-2: 2})
y1 = sp.Rational(1, 4) - e2 / 4 + t * e2 / 2
y2 = sp.Rational(1, 4) - e2 / 4 - sp.Rational(3, 2) * t * e2
check("G1/s = 1/4/s - 1/4/(s+2) + 1/2/(s+2)^2", sp.simplify(sp.apart(G1 / s, s) - (sp.Rational(1, 4) / s - sp.Rational(1, 4) / (s + 2) + sp.Rational(1, 2) / (s + 2)**2)) == 0)
check("G2/s = 1/4/s - 1/4/(s+2) - 3/2/(s+2)^2", sp.simplify(sp.apart(G2 / s, s) - (sp.Rational(1, 4) / s - sp.Rational(1, 4) / (s + 2) - sp.Rational(3, 2) / (s + 2)**2)) == 0)
check("y1, y2 = inverse Laplace", sp.simplify(iL(G1 / s) - y1) == 0 and sp.simplify(iL(G2 / s) - y2) == 0)
check("y1: overshoot, maximum at t = 1, y1(1) = 1/4 + e^-2/4", sp.solve(y1.diff(t), t) == [1] and sp.simplify(y1.subs(t, 1) - (sp.Rational(1, 4) + sp.exp(-2) / 4)) == 0)
check("y2: undershoot, minimum at t = 1/3, y2(1/3) = 1/4 - 3/4 e^{-2/3}", sp.solve(y2.diff(t), t) == [sp.Rational(1, 3)] and sp.simplify(y2.subs(t, sp.Rational(1, 3)) - (sp.Rational(1, 4) - sp.Rational(3, 4) * sp.exp(-sp.Rational(2, 3)))) == 0)
check("initial slopes y1'(0+) = 1, y2'(0+) = -1 (= lim s G(s))", y1.diff(t).subs(t, 0) == 1 and y2.diff(t).subs(t, 0) == -1)
tt = np.linspace(0, 6, 1200)
f1, f2 = sp.lambdify(t, y1, "numpy"), sp.lambdify(t, y2, "numpy")
for f, num in ((f1, [1, 1]), (f2, [-1, 1])):
    _, ys = step((num, [1, 4, 4]), T=tt)
    assert np.allclose(ys[1:], f(tt[1:]), atol=1e-6)
check("y1, y2 match scipy step()", True)
y3 = np.where(tt >= 1, f1(np.maximum(tt - 1, 0)), 0.0)
fig, ax = plt.subplots(figsize=(6.6, 3.8))
ax.plot(tt, f1(tt), lw=2, label=r"$G_1$: zero at $-1$ (overshoot)")
ax.plot(tt, f2(tt), lw=2, label=r"$G_2$: zero at $+1$ (undershoot)")
ax.plot(tt, y3, "--", lw=2, label=r"$G_3 = G_1e^{-s}$: delayed by 1 s")
ax.axhline(0.25, color="grey", ls=":", lw=1); ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel("t"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title("Task 4(a): step responses", fontsize=10)
save(fig, "task4a_step.png")

print("(b)")
G = (s - 1) / (s**2 - 3 * s + 4)
check("zero +1, poles 3/2 +- j sqrt7/2 (right half plane)",
      sp.solve(sp.numer(G), s) == [1] and set(sp.solve(sp.denom(G), s)) == {sp.Rational(3, 2) + sp.I * sp.sqrt(7) / 2, sp.Rational(3, 2) - sp.I * sp.sqrt(7) / 2})
w = sp.sqrt(7) / 2
yb = -sp.Rational(1, 4) + sp.exp(sp.Rational(3, 2) * t) / 4 * (sp.cos(w * t) + 5 / sp.sqrt(7) * sp.sin(w * t))
check("G/s = -1/(4s) + (s+1)/(4(s^2-3s+4))", sp.simplify(G / s - (-1 / (4 * s) + (s + 1) / (4 * (s**2 - 3 * s + 4)))) == 0)
check("y(t) = -1/4 + e^{3t/2}/4 (cos wt + 5/sqrt7 sin wt) solves y'' - 3y' + 4y = u' - u for u = 1, y(0)=0, y'(0)=1",
      sp.simplify(yb.diff(t, 2) - 3 * yb.diff(t) + 4 * yb + 1) == 0 and yb.subs(t, 0) == 0 and sp.simplify(yb.diff(t).subs(t, 0)) == 1)
check("FVT would wrongly give G(0) = -1/4 (poles in the right half plane)", G.subs(s, 0) == -sp.Rational(1, 4))
tt = np.linspace(0, 6, 1200); fb = sp.lambdify(t, yb, "numpy")
_, ys = step(([1, -1], [1, -3, 4]), T=tt)
check("matches scipy step()", np.allclose(ys, fb(tt), rtol=1e-6, atol=1e-6))
fig, ax = plt.subplots(figsize=(6.6, 3.8))
ax.plot(tt, fb(tt), lw=2, label="$y(t)$")
env = np.exp(1.5 * tt) / 4 * np.sqrt(1 + 25 / 7)
ax.plot(tt, -0.25 + env, "k--", lw=0.8, label="envelope $-\\frac{1}{4} \\pm \\sqrt{2/7}\\,e^{3t/2}$")
ax.plot(tt, -0.25 - env, "k--", lw=0.8)
ax.set_yscale("symlog", linthresh=1); ax.set_xlabel("t"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title("Task 4(b): unstable oscillation (poles $3/2 \\pm j\\sqrt{7}/2$)", fontsize=10)
save(fig, "task4b_step.png")
