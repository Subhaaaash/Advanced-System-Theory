"""Task 1 — block diagrams in the z-domain.

(a) modulator (-1)^k + h2 in parallel with h1: convolution formula and time variance
(b) G(z) = H2 (1 + H1) with h1 = beta delta[k-1], h2 = alpha^k sigma[k]
(c) two delay chains: difference equation, Y(z) with initial conditions, step response

Run:  python task1_block_diagrams.py      (writes figures/task1c_step_response.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from common import check, save, series_coeffs, close

w = sp.symbols("w")  # w = z^{-1}
z = sp.symbols("z")
N = 15

print("(a)")
rng = np.random.default_rng(0)
h1, h2, u = rng.normal(size=8), rng.normal(size=8), rng.normal(size=8)
k = np.arange(8)


def diagram(u):
    """Simulate the block diagram literally: modulate, filter, filter, add."""
    v = (-1.0)**np.arange(len(u)) * u
    return np.convolve(v, h2)[:len(u)] + np.convolve(u, h1)[:len(u)]


y = diagram(u)
y_formula = np.convolve((-1.0)**k * u, h2)[:8] + np.convolve(u, h1)[:8]
check("diagram output = [(-1)^k u] * h2 + u * h1", np.allclose(y, y_formula))
check("[(-1)^k u] * h2 differs from (-1)^k (u * h2) in general",
      not np.allclose(np.convolve((-1.0)**k * u, h2)[:8], (-1.0)**k * np.convolve(u, h2)[:8]))
d0 = np.eye(8)[0]; d1 = np.eye(8)[1]
check("time-varying: response to delta[k-1] is not the shifted response to delta[k]",
      not np.allclose(diagram(d1)[1:], diagram(d0)[:-1]))
# z-domain: Y = H2(z) U(-z) + H1(z) U(z), polynomial check with finite sequences
P = lambda c: sum(sp.Float(ci) * w**i for i, ci in enumerate(c))
Yz = sp.expand(P(h2) * P(u).subs(w, -w) + P(h1) * P(u))
check("Y(z) = H2(z) U(-z) + H1(z) U(z)", close([float(Yz.coeff(w, i)) for i in range(8)], y))

print("(b)")
al, be = sp.symbols("alpha beta")
H1 = be * w; H2 = 1 / (1 - al * w)
G = sp.simplify(H2 * (1 + H1))
check("G = (1 + beta z^-1)/(1 - alpha z^-1) = (z + beta)/(z - alpha)",
      sp.simplify(G - (1 + be * w) / (1 - al * w)) == 0 and sp.simplify(G.subs(w, 1 / z) - (z + be) / (z - al)) == 0)
vals = {al: sp.Rational(1, 2), be: 3}
g = series_coeffs(G.subs(vals), w, N)
it = {-1: 0}
for kk in range(N):
    it[kk] = vals[al] * it[kk - 1] + (1 if kk == 0 else 0) + vals[be] * (1 if kk == 1 else 0)
check("impulse response = alpha^k + beta alpha^(k-1) sigma[k-1] = iteration",
      g == [it[kk] for kk in range(N)] == [vals[al]**kk + (vals[be] * vals[al]**(kk - 1) if kk >= 1 else 0) for kk in range(N)])
# literal diagram simulation with arrays
a_, b_ = 0.5, 3.0
uu = rng.normal(size=N)
h1a = np.zeros(N); h1a[1] = b_
h2a = a_**np.arange(N)
yd = np.convolve(uu + np.convolve(uu, h1a)[:N], h2a)[:N]
ytf = [0.0] * N
for kk in range(N):
    ytf[kk] = a_ * (ytf[kk - 1] if kk else 0) + uu[kk] + b_ * (uu[kk - 1] if kk else 0)
check("block diagram simulation = difference equation y = a y[k-1] + u + b u[k-1]", np.allclose(yd, ytf))

print("(c)")
ym1, ym2 = 1, -1


def simulate(n, ym1, ym2, u):
    """Literal block diagram: v = u/4, q = v + v[k-1] - v[k-2], y = q - 1/4 y[k-2] - 1/2 y[k-1]."""
    y = {-1: sp.Integer(ym1), -2: sp.Integer(ym2)}
    v = lambda k: sp.Rational(1, 4) * u(k)
    for k in range(n):
        q = v(k) + v(k - 1) - v(k - 2)
        y[k] = q - sp.Rational(1, 4) * y[k - 2] - sp.Rational(1, 2) * y[k - 1]
    return [y[k] for k in range(n)]


step = lambda k: 1 if k >= 0 else 0
D = 1 + w / 2 + w**2 / 4
G = sp.Rational(1, 4) * (1 + w - w**2) / D
y1, y2 = sp.symbols("y_m1 y_m2")
Ygen = G / (1 - w) - (y1 / 2 + y2 / 4 + y1 * w / 4) / D
Y = Ygen.subs({y1: ym1, y2: ym2})
check("Y(z) = G U - (1/2 y[-1] + 1/4 y[-2] + 1/4 y[-1] z^-1)/D reproduces the diagram (step, y[-1]=1, y[-2]=-1)",
      series_coeffs(Y, w, N) == simulate(N, ym1, ym2, step))
check("general initial conditions (y[-1]=2, y[-2]=5)",
      series_coeffs(Ygen.subs({y1: 2, y2: 5}), w, N) == simulate(N, 2, 5, step))
check("natural part = -(1 + z^-1)/(4D) for the given data", sp.simplify((Y - G / (1 - w)) + (1 + w) / (4 * D)) == 0)
A, B, C = sp.Rational(1, 7), sp.Rational(3, 28), sp.Rational(2, 7)
check("forced part = (1/7)/(1-z^-1) + (3/28 + 2/7 z^-1)/D", sp.simplify(G / (1 - w) - A / (1 - w) - (B + C * w) / D) == 0)
check("poles of D: 1/2 e^{+-j 2pi/3}", all(abs(abs(complex(r)) - 0.5) < 1e-12 and abs(abs(np.angle(complex(r))) - 2 * np.pi / 3) < 1e-12
                                           for r in sp.solve(z**2 + z / 2 + sp.Rational(1, 4), z)))
kk = sp.symbols("k", integer=True, nonnegative=True)
yk = sp.Rational(1, 7) - sp.Rational(1, 7) * sp.Rational(1, 2)**kk * sp.cos(2 * sp.pi * kk / 3) \
    + 2 / (7 * sp.sqrt(3)) * sp.Rational(1, 2)**kk * sp.sin(2 * sp.pi * kk / 3)
sim = simulate(40, ym1, ym2, step)
check("closed-form y[k] = iteration for k = 0..39", all(sp.simplify(yk.subs(kk, i) - sim[i]) == 0 for i in range(40)))
check("y[0], y[1], y[2] = 0, 1/4, 1/8", sim[:3] == [0, sp.Rational(1, 4), sp.Rational(1, 8)])
check("final value G(1) = 1/7", G.subs(w, 1) == sp.Rational(1, 7))
yf = lambda i: sp.Rational(1, 7) + sp.Rational(1, 2)**i * (sp.Rational(3, 28) * sp.cos(2 * sp.pi * i / 3) + 29 / (28 * sp.sqrt(3)) * sp.sin(2 * sp.pi * i / 3))
yn = lambda i: -sp.Rational(1, 2)**i * (sp.Rational(1, 4) * sp.cos(2 * sp.pi * i / 3) + sp.sqrt(3) / 4 * sp.sin(2 * sp.pi * i / 3))
check("forced part = iteration with y[-1]=y[-2]=0", all(sp.simplify(yf(i) - v) == 0 for i, v in enumerate(simulate(20, 0, 0, step))))
check("natural part = iteration with u = 0", all(sp.simplify(yn(i) - v) == 0 for i, v in enumerate(simulate(20, ym1, ym2, lambda k: 0))))

ks = np.arange(16)
tot = np.array([float(v) for v in sim[:16]])
fo = np.array([float(yf(i)) for i in ks]); na = np.array([float(yn(i)) for i in ks])
fig, ax = plt.subplots(figsize=(6.6, 3.6))
ax.stem(np.r_[-2, -1, ks], np.r_[ym2, ym1, tot], linefmt="C0-", markerfmt="C0o", basefmt=" ", label="total $y[k]$ (incl. $y[-2]$, $y[-1]$)")
ax.plot(ks, fo, "C2^--", ms=4, lw=1, label="forced (zero-state)")
ax.plot(ks, na, "C1s--", ms=4, lw=1, label="natural (zero-input)")
ax.axhline(1 / 7, color="grey", ls=":", lw=1, label="final value $1/7$")
ax.set_xlabel("$k$"); ax.set_ylabel("$y[k]$"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title(r"Task 1(c): step response, $y[-1] = 1$, $y[-2] = -1$", fontsize=10)
save(fig, "task1c_step_response.png")
