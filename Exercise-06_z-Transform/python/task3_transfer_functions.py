"""Task 3 — transfer functions, poles, zeros and impulse responses from difference equations (and back).

(a) y[n] - 0.4 y[n-1] - 0.45 y[n-2] = x[n] + 2 x[n-1]
(b) y[n] - 0.8 y[n-1] = x[n] + 2 x[n-1]
(c) G = 1/((1 - 0.4 z^-1)(1 - 0.9 z^-1))

Run:  python task3_transfer_functions.py      (writes figures/task3_impulse_responses.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from common import check, save, series_coeffs

w, z = sp.symbols("w z")  # w = z^{-1}
R = sp.Rational
N = 25


def iterate(a, b, n):
    """Impulse response of sum_i a_i y[n-i] = sum_i b_i x[n-i] (a_0 = 1) by direct iteration."""
    y = []
    for k in range(n):
        acc = sum(b[i] * (1 if k - i == 0 else 0) for i in range(len(b)))
        acc -= sum(a[i] * y[k - i] for i in range(1, len(a)) if k - i >= 0)
        y.append(acc)
    return y


def poles_zeros(G):
    num, den = sp.fraction(sp.factor(sp.together(G.subs(w, 1 / z))))
    return sorted(sp.roots(sp.Poly(den, z)).items(), key=str), sorted(sp.roots(sp.Poly(num, z)).items(), key=str)


print("(a)")
a, b = [1, R(-2, 5), R(-9, 20)], [1, 2]
G = (1 + 2 * w) / (1 - R(2, 5) * w - R(9, 20) * w**2)
check("G(z) = z(z+2)/((z-0.9)(z+0.5))", sp.simplify(G.subs(w, 1 / z) - z * (z + 2) / ((z - R(9, 10)) * (z + R(1, 2)))) == 0)
p, zz = poles_zeros(G)
check(f"poles {p}", dict(p) == {R(9, 10): 1, R(-1, 2): 1})
check(f"zeros {zz}", dict(zz) == {0: 1, -2: 1})
check("partial fractions 29/14 /(1-0.9z^-1) - 15/14 /(1+0.5z^-1)",
      sp.simplify(G - R(29, 14) / (1 - R(9, 10) * w) + R(15, 14) / (1 + R(1, 2) * w)) == 0)
h_a = [R(29, 14) * R(9, 10)**n - R(15, 14) * R(-1, 2)**n for n in range(N)]
check("h[n] = series coefficients = iteration", h_a == series_coeffs(G, w, N) == iterate(a, b, N))
check("h[0..2] = 1, 2.4, 1.41", h_a[:3] == [1, R(12, 5), R(141, 100)])

print("(b)")
a, b = [1, R(-4, 5)], [1, 2]
H = (1 + 2 * w) / (1 - R(4, 5) * w)
check("H(z) = (z+2)/(z-0.8)", sp.simplify(H.subs(w, 1 / z) - (z + 2) / (z - R(4, 5))) == 0)
p, zz = poles_zeros(H)
check(f"pole {p}, zero {zz}", dict(p) == {R(4, 5): 1} and dict(zz) == {-2: 1})
check("H = -2.5 + 3.5/(1 - 0.8 z^-1)", sp.simplify(H - (R(-5, 2) + R(7, 2) / (1 - R(4, 5) * w))) == 0)
h_b = [R(7, 2) * R(4, 5)**n - (R(5, 2) if n == 0 else 0) for n in range(N)]
h_b2 = [R(4, 5)**n + (2 * R(4, 5)**(n - 1) if n >= 1 else 0) for n in range(N)]
check("both forms of h[n] agree with the series and the iteration", h_b == h_b2 == series_coeffs(H, w, N) == iterate(a, b, N))

print("(c)")
Gc = 1 / ((1 - R(2, 5) * w) * (1 - R(9, 10) * w))
check("denominator = 1 - 1.3 z^-1 + 0.36 z^-2", sp.expand(sp.denom(Gc)) == sp.expand(1 - R(13, 10) * w + R(9, 25) * w**2))
check("difference equation y - 1.3 y[n-1] + 0.36 y[n-2] = x reproduces G",
      series_coeffs(Gc, w, N) == iterate([1, R(-13, 10), R(9, 25)], [1], N))
p, zz = poles_zeros(Gc)
check(f"poles {p}, double zero at 0 {zz}", dict(p) == {R(2, 5): 1, R(9, 10): 1} and dict(zz) == {0: 2})
h_c = [R(9, 5) * R(9, 10)**n - R(4, 5) * R(2, 5)**n for n in range(N)]
check("bonus: h[n] = 1.8*0.9^n - 0.8*0.4^n", h_c == series_coeffs(Gc, w, N))

n = np.arange(N)
fig, axes = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
for ax, h, t in zip(axes, (h_a, h_b, h_c), (r"(a) $\frac{29}{14}0.9^n - \frac{15}{14}(-0.5)^n$",
                                            r"(b) $3.5\cdot0.8^n - 2.5\,\delta[n]$",
                                            r"(c) $1.8\cdot0.9^n - 0.8\cdot0.4^n$")):
    ax.stem(n, [float(v) for v in h], basefmt=" ")
    ax.set_title(t, fontsize=9); ax.set_xlabel("$n$"); ax.grid(alpha=0.3)
axes[0].set_ylabel("$h[n]$")
fig.suptitle("Task 3: impulse responses", fontsize=10)
save(fig, "task3_impulse_responses.png")
