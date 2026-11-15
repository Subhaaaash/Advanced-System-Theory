"""Week 5 lecture examples — symbolic checks of every slide example.

Run:  python lecture_examples.py      (writes figures/lecture_ivp.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from common import check, save

t = sp.symbols("t", positive=True)
s = sp.symbols("s")
L = lambda f: sp.laplace_transform(f, t, s, noconds=True)
iL = lambda F: sp.inverse_laplace_transform(F, s, t)

print("Slide 7 / 8: transform pairs")
a, w = sp.symbols("alpha omega_0", positive=True)
pairs = [(sp.Integer(1), 1 / s), (sp.exp(-a * t), 1 / (s + a)), (sp.cos(w * t), s / (s**2 + w**2)),
         (sp.sin(w * t), w / (s**2 + w**2)), (sp.exp(-a * t) * sp.cos(w * t), (s + a) / ((s + a)**2 + w**2)),
         (sp.exp(-a * t) * sp.sin(w * t), w / ((s + a)**2 + w**2))]
check("all six table pairs", all(sp.simplify(L(f) - F) == 0 for f, F in pairs))

print("Slides 10-12: initial value problem y'' + 3y' + 2y = alpha*sigma, y(0)=beta, y'(0)=theta")
al, be, th = 2, 3, -5
Y = sp.Rational(1) * (be * (s + 3) + th) / ((s + 1) * (s + 2)) + al / (s * (s + 1) * (s + 2))
check("Y(s) = 1/s - 1/(s+1) + 3/(s+2)", sp.simplify(sp.apart(Y, s) - (1 / s - 1 / (s + 1) + 3 / (s + 2))) == 0)
y = 1 - sp.exp(-t) + 3 * sp.exp(-2 * t)
check("y(t) = 1 - e^-t + 3 e^-2t solves the ODE with y(0)=3, y'(0)=-5",
      sp.simplify(y.diff(t, 2) + 3 * y.diff(t) + 2 * y - 2) == 0 and y.subs(t, 0) == 3 and y.diff(t).subs(t, 0) == -5)
yn = iL((be * (s + 3) + th) / ((s + 1) * (s + 2))); yf = iL(al / (s * (s + 1) * (s + 2)))

print("Slides 27-29: RLC circuit")
R, Lc, Cc = sp.symbols("R L C", positive=True)
A = sp.Matrix([[0, -1 / Cc], [1 / Lc, -R / Lc]]); B = sp.Matrix([1 / Cc, 0]); C = sp.Matrix([[0, 1]])
H = sp.simplify((C * (s * sp.eye(2) - A).inv() * B)[0])
check("H(s) = 1/(LC s^2 + RC s + 1)", sp.simplify(H - 1 / (Lc * Cc * s**2 + R * Cc * s + 1)) == 0)
D0 = R / 2 * sp.sqrt(Cc / Lc); w0 = 1 / sp.sqrt(Lc * Cc)
check("omega_0 = 1/sqrt(LC), D = R/2 sqrt(C/L)", sp.simplify(H - 1 / (s**2 / w0**2 + 2 * D0 * s / w0 + 1)) == 0)
Dn = 0.4; tt = np.linspace(0, 20, 400)
ys = 1 - np.exp(-Dn * tt) / np.sqrt(1 - Dn**2) * np.sin(np.sqrt(1 - Dn**2) * tt + np.arccos(Dn))
from scipy.signal import step
_, ysim = step(([1], [1, 2 * Dn, 1]), T=tt)
check("slide 29 step-response formula matches simulation (L=C=1, D=0.4)", np.allclose(ys, ysim, atol=1e-6))

print("Slides 31-33: exp(At) = L^-1{(sI-A)^-1}")
A = sp.Matrix([[2, 1], [1, 2]])
R_ = sp.simplify((s * sp.eye(2) - A).inv())
check("(sI-A)^-1 = 1/((s-1)(s-3)) [[s-2,1],[1,s-2]]", sp.simplify(R_ - sp.Matrix([[s - 2, 1], [1, s - 2]]) / ((s - 1) * (s - 3))) == sp.zeros(2))
Phi = R_.applyfunc(lambda F: iL(sp.apart(F, s)))
check("exp(At) = 1/2 [[e^t+e^3t, -e^t+e^3t], ...]",
      sp.simplify(Phi - sp.Matrix([[sp.exp(t) + sp.exp(3 * t), -sp.exp(t) + sp.exp(3 * t)], [-sp.exp(t) + sp.exp(3 * t), sp.exp(t) + sp.exp(3 * t)]]) / 2) == sp.zeros(2))

tt = np.linspace(0, 5, 300)
fig, ax = plt.subplots(figsize=(6.4, 3.6))
for f, lab, st in ((y, "total response", "-"), (yn, "only natural response", "--"), (yf, "only forced response", ":")):
    ax.plot(tt, sp.lambdify(t, f, "numpy")(tt) * np.ones_like(tt), st, lw=2, label=lab)
ax.set_xlabel("t"); ax.grid(alpha=0.3); ax.legend()
ax.set_title("Slide 12: $\\ddot y + 3\\dot y + 2y = 2\\sigma(t)$, $y(0)=3$, $\\dot y(0)=-5$", fontsize=10)
save(fig, "lecture_ivp.png")
