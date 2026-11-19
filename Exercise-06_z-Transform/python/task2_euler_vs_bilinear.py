"""Task 2 — forward Euler vs. bilinear transform vs. exact pole mapping z = e^{p Ts}.

H1 = 1/(s+1), H2 = 1/(s-1), H3 = 1/s, H4 = 1/(s^2+1); Ts = 0.5 and Ts = 3.

Run:  python task2_euler_vs_bilinear.py      (writes figures/task2_pole_map.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from common import check, save

s, z, T = sp.symbols("s z T_s")
H = {"H1": 1 / (s + 1), "H2": 1 / (s - 1), "H3": 1 / s, "H4": 1 / (s**2 + 1)}
poles_s = {"H1": [-1], "H2": [1], "H3": [0], "H4": [1j, -1j]}

print("(a)")
for name, Hs in H.items():
    key = lambda c: (c.real, c.imag)
    ps = sorted((complex(p) for p in sp.solve(sp.denom(Hs), s)), key=key)
    check(f"{name}: poles {ps}", np.allclose(ps, sorted((complex(p) for p in poles_s[name]), key=key)))

print("(b) discretized transfer functions")
euler = {"H1": T / (z - 1 + T), "H2": T / (z - 1 - T), "H3": T / (z - 1), "H4": T**2 / ((z - 1)**2 + T**2)}
bilin = {"H1": T * (z + 1) / ((2 + T) * z - (2 - T)), "H2": T * (z + 1) / ((2 - T) * z - (2 + T)),
         "H3": T * (z + 1) / (2 * (z - 1)), "H4": T**2 * (z + 1)**2 / (4 * (z - 1)**2 + T**2 * (z + 1)**2)}
for name, Hs in H.items():
    check(f"{name}: forward Euler s -> (z-1)/Ts", sp.simplify(Hs.subs(s, (z - 1) / T) - euler[name]) == 0)
    check(f"{name}: bilinear s -> 2/Ts (z-1)/(z+1)", sp.simplify(Hs.subs(s, 2 / T * (z - 1) / (z + 1)) - bilin[name]) == 0)
check("H4 bilinear denominator = (4+Ts^2) z^2 - 2(4-Ts^2) z + (4+Ts^2)",
      sp.expand(4 * (z - 1)**2 + T**2 * (z + 1)**2 - ((4 + T**2) * z**2 - 2 * (4 - T**2) * z + (4 + T**2))) == 0)

print("(c), (d) pole locations")
zE = lambda p, Ts: 1 + p * Ts
zB = lambda p, Ts: (2 + p * Ts) / (2 - p * Ts)
zX = lambda p, Ts: np.exp(p * Ts)
for Ts in (0.5, 3.0):
    print(f"  Ts = {Ts}")
    print(f"    {'sys':4} {'p':>6} | {'Euler':>18} {'|z|':>6} | {'bilinear':>18} {'|z|':>6} | {'exact':>18} {'|z|':>7}")
    for name, ps in poles_s.items():
        for p in ps:
            e, b, x = zE(p, Ts), zB(p, Ts), zX(p, Ts)
            fmt = lambda c: f"{c.real:8.3f}{c.imag:+8.3f}j"
            print(f"    {name:4} {str(p):>6} | {fmt(complex(e))} {abs(e):6.3f} | {fmt(complex(b))} {abs(b):6.3f} | {fmt(complex(x))} {abs(x):7.3f}")
        # the formula poles are the roots of the discretized denominators
        for label, formula, tf in (("Euler", zE, euler), ("bilinear", zB, bilin)):
            roots = [complex(r) for r in sp.Poly(sp.denom(sp.together(tf[name].subs(T, Ts))), z).nroots()]
            check(f"{name}, Ts={Ts}: {label} poles = roots of the discretized denominator",
                  np.allclose(sorted(roots, key=lambda c: (c.real, c.imag)),
                              sorted([complex(formula(p, Ts)) for p in ps], key=lambda c: (c.real, c.imag))))

check("Ts=0.5 values: Euler 0.5, 1.5, 1, 1+-0.5j", np.allclose([zE(-1, .5), zE(1, .5), zE(0, .5), zE(1j, .5)], [0.5, 1.5, 1, 1 + 0.5j]))
check("Ts=0.5 values: bilinear 0.6, 5/3, 1, 0.882+0.471j",
      np.allclose([zB(-1, .5), zB(1, .5), zB(0, .5), zB(1j, .5)], [0.6, 5 / 3, 1, (3.75 + 2j) / 4.25]))
check("Ts=3 values: Euler -2, 4, 1, 1+-3j", np.allclose([zE(-1, 3), zE(1, 3), zE(0, 3), zE(1j, 3)], [-2, 4, 1, 1 + 3j]))
check("Ts=3 values: bilinear -0.2, -5, 1, (-5+12j)/13", np.allclose([zB(-1, 3), zB(1, 3), zB(0, 3), zB(1j, 3)], [-0.2, -5, 1, (-5 + 12j) / 13]))
check("bilinear maps the imaginary axis onto the unit circle (|z| = 1 for p = j w)",
      all(abs(abs(zB(1j * wv, Ts)) - 1) < 1e-12 for wv in (0.3, 1, 7) for Ts in (0.5, 3)))
check("Euler moves p = +-j outside: |z| = sqrt(1+Ts^2)", all(abs(abs(zE(1j, Ts)) - np.sqrt(1 + Ts**2)) < 1e-12 for Ts in (0.5, 3)))
check("Euler keeps p = -1 inside only for Ts < 2", abs(zE(-1, 1.9)) < 1 and abs(zE(-1, 2.1)) > 1)
check("bilinear warping for H4: angle 2 arctan(Ts/2) vs. exact Ts",
      all(abs(np.angle(zB(1j, Ts)) - 2 * np.arctan(Ts / 2)) < 1e-12 for Ts in (0.5, 3)))

# figure: two z-planes
markers = {"H1": "o", "H2": "s", "H3": "D", "H4": "^"}
fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6))
th = np.linspace(0, 2 * np.pi, 400)
for ax, Ts in zip(axes, (0.5, 3.0)):
    ax.plot(np.cos(th), np.sin(th), color="grey", lw=1)
    for name, ps in poles_s.items():
        for i, p in enumerate(ps):
            lab = (lambda m: f"{name} {m}") if i == 0 else (lambda m: None)
            for f, c, m in ((zE, "C3", "Euler"), (zB, "C0", "bilinear"), (zX, "C2", "exact")):
                v = complex(f(p, Ts))
                ax.plot(v.real, v.imag, markers[name], color=c, ms=8, mfc="none" if m == "exact" else c, alpha=0.85,
                        label=f"{m}" if (name == "H1" and i == 0) else None)
                ax.annotate(name, (v.real, v.imag), textcoords="offset points", xytext=(5, 4), fontsize=7, color=c)
    lim = 2.6 if Ts == 0.5 else 5.6
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim * 0.75, lim * 0.75); ax.set_aspect("equal")
    ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5); ax.grid(alpha=0.3)
    ax.set_title(f"$T_s = {Ts}$" + ("  (H2 exact: $e^3 = 20.1$, off-plot)" if Ts == 3 else ""), fontsize=10)
    ax.set_xlabel("Re $z$"); ax.set_ylabel("Im $z$")
axes[0].legend(fontsize=8, loc="lower left")
fig.suptitle("Task 2: poles in the z-plane — red Euler, blue bilinear, green (hollow) exact; circle = |z| = 1", fontsize=10)
save(fig, "task2_pole_map.png")
