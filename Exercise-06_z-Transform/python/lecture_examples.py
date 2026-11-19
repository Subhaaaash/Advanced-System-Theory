"""Week 6 lecture examples — checks of every slide example.

z-transforms are checked by expanding X as a power series in w = z^{-1}: the coefficient of w^k
must equal the sample x[k] (Concepts §1.1).

Run:  python lecture_examples.py      (writes figures/lecture_ivp.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from common import check, save, series_coeffs, close

w = sp.symbols("w")  # w = z^{-1}
N = 12

print("Slide 7: ROC example x[k] = (1/2)^k")
check("1/(1 - 0.5 z^-1) has samples (1/2)^k",
      series_coeffs(1 / (1 - w / 2), w, N) == [sp.Rational(1, 2)**k for k in range(N)])

print("Slide 8: transform table (numerical values a = 0.7, eps0 = 0.9, alpha = -0.6)")
a, e0, al = 0.7, 0.9, -0.6
ks = np.arange(N)
table = [
    (1 / (1 - w), np.ones(N)),
    (1 / (1 - al * w), al**ks),
    ((1 - sp.cos(e0) * w) / (1 - 2 * sp.cos(e0) * w + w**2), np.cos(e0 * ks)),
    ((sp.sin(e0) * w) / (1 - 2 * sp.cos(e0) * w + w**2), np.sin(e0 * ks)),
    ((1 - a * sp.cos(e0) * w) / (1 - 2 * a * sp.cos(e0) * w + a**2 * w**2), a**ks * np.cos(e0 * ks)),
    ((a * sp.sin(e0) * w) / (1 - 2 * a * sp.cos(e0) * w + a**2 * w**2), a**ks * np.sin(e0 * ks)),
]
check("all seven table pairs (delta trivially)", all(close([float(c) for c in series_coeffs(X, w, N)], x) for X, x in table))

print("Slide 9: delay rule with initial conditions, x[k-2] -> z^-2 X + z^-1 x[-1] + x[-2]")
xm1, xm2 = 3, -2
x = lambda k: {-1: xm1, -2: xm2}.get(k, 0.5**k if k >= 0 else 0)
X = 1 / (1 - w / 2)
check("x[k-1] -> z^-1 X + x[-1]", close(series_coeffs(w * X + xm1, w, N), [x(k - 1) for k in range(N)]))
check("x[k-2] -> z^-2 X + z^-1 x[-1] + x[-2]", close(series_coeffs(w**2 * X + w * xm1 + xm2, w, N), [x(k - 2) for k in range(N)]))
check("(-1)^k x[k] -> X(-z), i.e. w -> -w", close(series_coeffs(X.subs(w, -w), w, N), [(-1)**k * 0.5**k for k in range(N)]))

print("Slides 11, 13, 14: transfer functions")
check("y = u[k-2]: H = z^-2, h = delta[k-2]", series_coeffs(w**2, w, 5) == [0, 0, 1, 0, 0])
check("y = u + 2u[k-1] + u[k-2]: h = 1, 2, 1, 0, ...", series_coeffs(1 + 2 * w + w**2, w, 5) == [1, 2, 1, 0, 0])
aa = sp.Rational(3, 5)
check("y - a y[k-1] = u: h = a^k", series_coeffs(1 / (1 - aa * w), w, N) == [aa**k for k in range(N)])

print("Slides 15-16: initial value problem y[k] = u[k] - gamma y[k-1], y[-1] = beta, u = alpha sigma")
alpha, beta, gamma = 8, 2, sp.Rational(10, 12)
Y = -gamma * beta / (1 + gamma * w) + alpha / ((1 + gamma * w) * (1 - w))
Ypf = gamma * (alpha / (1 + gamma) - beta) / (1 + gamma * w) + alpha / (1 + gamma) / (1 - w)
check("partial fractions of the slide", sp.simplify(Y - Ypf) == 0)
yk = lambda k: gamma * (alpha / (1 + gamma) - beta) * (-gamma)**k + alpha / (1 + gamma)
it = {-1: beta}
for k in range(30):
    it[k] = alpha - gamma * it[k - 1]
check("closed form = iteration for k = 0..29", all(sp.simplify(yk(k) - it[k]) == 0 for k in range(30)))
check("final value alpha/(1+gamma) = 48/11", alpha / (1 + gamma) == sp.Rational(48, 11))

kk = np.arange(31)
g = float(gamma)
nat = -g * beta * (-g)**kk
forced = np.array([float(alpha / (1 + gamma)) * (1 + g * (-g)**k) for k in kk])
fig, ax = plt.subplots(figsize=(6.6, 3.6))
ax.stem(kk, nat + forced, linefmt="C0-", markerfmt="C0o", basefmt=" ", label="total response")
ax.plot(kk, nat, "C1s--", ms=4, lw=1, label="only natural response")
ax.plot(kk, forced, "C2^--", ms=4, lw=1, label="only forced response")
ax.set_xlabel("$k$"); ax.set_ylabel("$y[k]$"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title(r"Slide 16: $\alpha = 8$, $\beta = 2$, $\gamma = 10/12$", fontsize=10)
save(fig, "lecture_ivp.png")

print("Slide 17: initial and final value theorems")
z = sp.symbols("z")
Xz = z / (z - sp.Rational(1, 2))
check("IVT: lim_{z->oo} z/(z-1/2) = 1 = x[0]", sp.limit(Xz, z, sp.oo) == 1)
Yz = Ypf.subs(w, 1 / z)
check("FVT on the IVP: lim_{z->1} (z-1) Y(z) = 48/11", sp.simplify(sp.limit((z - 1) * Yz, z, 1) - sp.Rational(48, 11)) == 0)

print("Slides 20-22: z = e^{sTs} and the bilinear transform")
Ts = 0.1
for p in (-1, -3 + 2j, 0.5j):
    zb = (1 + p * Ts / 2) / (1 - p * Ts / 2)
    check(f"bilinear pole of p = {p}: error vs e^(pTs) is third order, < |pTs|^3/10", abs(zb - np.exp(p * Ts)) < abs(p * Ts)**3 / 10)
R, Lc, C, T = sp.symbols("R L C T_s", positive=True)
s = 2 / T * (z - 1) / (z + 1)
H = (R / (Lc * C)) / (s**2 + (R / Lc) * s + 1 / (Lc * C))
Hslide = (R / (Lc * C)) * (z**2 + 2 * z + 1) / (z**2 * (4 / T**2 + 2 * R / (Lc * T) + 1 / (Lc * C))
                                                + 2 * z * (1 / (Lc * C) - 4 / T**2) + 4 / T**2 - 2 * R / (Lc * T) + 1 / (Lc * C))
check("slide 22: bilinear RLC transfer function", sp.simplify(H - Hslide) == 0)
