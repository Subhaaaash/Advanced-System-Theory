"""Tasks 2 and 3 — PT1 element and PD element.

PT1: T dy/dt + y = K u         -> G(s) = K/(Ts + 1)
PD:  y = K (T du/dt + u)        -> G(s) = K(Ts + 1)

Run:  python task2_task3_pt1_pd.py
      (writes figures/task2_pt1_bode.png, figures/task3_pd_bode.png, figures/task3_pt1_vs_pd.png)
"""
import numpy as np
import sympy as sp
from common import check, save, db, W, bode_axes, pt1_amp_asym, pt1_phase_asym

t, w, K, T = sp.symbols("t omega K T", positive=True)
s, c = sp.symbols("s c")
u = sp.exp(sp.I * w * t)
y = c * sp.exp(sp.I * w * t)

print("Task 2 (a): PT1 transfer function")
sol = sp.solve(sp.simplify((T * sp.diff(y, t) + y - K * u) / u), c)[0]
G_pt1 = K / (T * s + 1)
check("A e^(j phi) = K/(jwT + 1)", sp.simplify(sol - G_pt1.subs(s, sp.I * w)) == 0)
Gjw = G_pt1.subs(s, sp.I * w)
check("A(w) = K/sqrt(1 + w^2 T^2)", sp.simplify(sp.Abs(Gjw) - K / sp.sqrt(1 + w**2 * T**2)) == 0)
grid = [(Kv, Tv, wv) for Kv in (0.5, 1, 7) for Tv in (0.1, 1, 10) for wv in (0.01, 0.3, 1, 5, 100)]
arg_ok = lambda expr, ref: all(abs(np.angle(complex(expr.subs({K: a, T: b, w: c_}))) - float(ref.subs({K: a, T: b, w: c_}))) < 1e-12
                               for a, b, c_ in grid)
check("phi(w) = -arctan(wT)  (checked on a grid of K, T, w)", arg_ok(Gjw, -sp.atan(w * T)))
check("real/imag parts: K/(1+w^2T^2) - j KwT/(1+w^2T^2)",
      sp.simplify(Gjw - (K / (1 + w**2 * T**2) - sp.I * K * w * T / (1 + w**2 * T**2))) == 0)
wc = sp.solve(sp.Eq(K / sp.sqrt(1 + w**2 * T**2), K / sp.sqrt(2)), w)
check(f"cutoff: A = G(0)/sqrt(2)  <=>  w = {wc}", wc == [1 / T])

print("Task 2 (b): K = T = 1")
G1 = lambda w: 1 / (1j * w + 1)  # noqa: E731
for wv in [1e-3, 0.1, 1, 10, 1e3]:
    print(f"    w = {wv:7}: A = {abs(G1(wv)):.4f}, A_dB = {db(G1(wv)):8.3f} dB, phi = {np.degrees(np.angle(G1(wv))):7.2f} deg")
check("w -> 0: A -> 1 (0 dB), phi -> 0", abs(db(G1(1e-6))) < 1e-9 and abs(np.angle(G1(1e-6))) < 1e-5)
check("w = 1/T = 1: A = 1/sqrt(2) = -3.01 dB, phi = -45 deg",
      abs(abs(G1(1)) - 1 / np.sqrt(2)) < 1e-12 and abs(np.degrees(np.angle(G1(1))) + 45) < 1e-12)
check("w -> inf: A ~ 1/w (-20 dB/dec), phi -> -90 deg",
      abs(db(G1(1e4)) - db(G1(1e3)) + 20) < 1e-4 and abs(np.degrees(np.angle(G1(1e6))) + 90) < 1e-3)
check("output power A^2 halves at the cutoff", abs(abs(G1(1))**2 - 0.5) < 1e-12)
err = np.max(np.abs(db(G1(W)) - pt1_amp_asym(W, 1, 1)))
check(f"largest error of the straight-line amplitude = {err:.3f} dB, at the corner", abs(err - 10 * np.log10(2)) < 1e-3)

fig, ax1, ax2 = bode_axes(r"Task 2: PT$_1$ element $G(s) = 1/(s + 1)$, $K = T = 1$")
ax1.plot(W, db(G1(W)), label="exact")
ax1.plot(W, pt1_amp_asym(W, 1, 1), "--", label="asymptotes")
ax1.plot([1], [-3.01], "o", color="C3")
ax1.annotate(r"$-3$ dB at $\omega = 1/T$", (1, -3.01), (0.08, -10), fontsize=9, arrowprops=dict(arrowstyle="->"))
ax2.plot(W, np.degrees(np.angle(G1(W))), label="exact")
ax2.plot(W, pt1_phase_asym(W, 1), "--", label="straight-line approximation")
ax2.plot([1], [-45], "o", color="C3")
ax1.legend(fontsize=8)
ax2.legend(fontsize=8)
ax2.set_ylim(-100, 10)
save(fig, "task2_pt1_bode.png")

print("Task 3 (a): PD transfer function")
sol = sp.solve(sp.simplify((y - K * (T * sp.diff(u, t) + u)) / u), c)[0]
G_pd = K * (T * s + 1)
check("A e^(j phi) = K(jwT + 1)", sp.simplify(sol - G_pd.subs(s, sp.I * w)) == 0)
Gjw = G_pd.subs(s, sp.I * w)
check("A(w) = K sqrt(1 + w^2 T^2), phi(w) = +arctan(wT)",
      sp.simplify(sp.Abs(Gjw) - K * sp.sqrt(1 + w**2 * T**2)) == 0 and arg_ok(Gjw, sp.atan(w * T)))
check("improper: numerator degree 1 > denominator degree 0", sp.degree(sp.numer(G_pd), s) > sp.degree(sp.denom(G_pd), s))

print("Task 3 (b): K = T = 1")
Gpd = lambda w: 1j * w + 1  # noqa: E731
check("w = 1: +3.01 dB, +45 deg", abs(db(Gpd(1)) - 10 * np.log10(2)) < 1e-12 and abs(np.degrees(np.angle(Gpd(1))) - 45) < 1e-12)
check("high frequency: +20 dB/dec, phi -> +90 deg",
      abs(db(Gpd(1e4)) - db(Gpd(1e3)) - 20) < 1e-4 and abs(np.degrees(np.angle(Gpd(1e6))) - 90) < 1e-3)

fig, ax1, ax2 = bode_axes(r"Task 3: PD element $G(s) = s + 1$ ($K = T = 1$)")
ax1.plot(W, db(Gpd(W)), label="exact")
ax1.plot(W, -pt1_amp_asym(W, 1, 1), "--", label="asymptotes")
ax2.plot(W, np.degrees(np.angle(Gpd(W))), label="exact")
ax2.plot(W, -pt1_phase_asym(W, 1), "--", label="straight-line approximation")
ax1.legend(fontsize=8)
ax2.legend(fontsize=8)
ax2.set_ylim(-10, 100)
save(fig, "task3_pd_bode.png")

print("Task 3 (c): PD = 1/PT1 for the same K = T = 1 -> mirror images")
check("A_dB,PD = -A_dB,PT1", np.allclose(db(Gpd(W)), -db(G1(W))))
check("phi_PD = -phi_PT1", np.allclose(np.angle(Gpd(W)), -np.angle(G1(W))))

fig, ax1, ax2 = bode_axes(r"Task 3(c): PT$_1$ $1/(s + 1)$ vs. PD $s + 1$")
ax1.plot(W, db(G1(W)), label=r"PT$_1$")
ax1.plot(W, db(Gpd(W)), label="PD")
ax2.plot(W, np.degrees(np.angle(G1(W))), label=r"PT$_1$")
ax2.plot(W, np.degrees(np.angle(Gpd(W))), label="PD")
for ax in (ax1, ax2):
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(1, color="k", lw=0.8, ls=":")
ax1.legend(fontsize=8)
ax2.set_ylim(-100, 100)
save(fig, "task3_pt1_vs_pd.png")
print("Tasks 2 and 3 OK")
