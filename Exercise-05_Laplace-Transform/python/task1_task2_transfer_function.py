"""Tasks 1 and 2 — transfer function from state space, step response, initial/final value theorems.

Task 1: A = [[0,1],[-5,-6]], B = [0,1], C = [-18,-24], D = 4.
Task 2a: y'' + 3y' + 2y = u.  Task 2b: G from Task 1.  (Unit-step input for the IVT/FVT.)

Run:  python task1_task2_transfer_function.py      (writes figures/task1_step.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from scipy.signal import StateSpace, step
from common import check, save

t = sp.symbols("t", positive=True); s = sp.symbols("s")
iL = lambda F: sp.inverse_laplace_transform(F, s, t)

print("Task 1(a)")
A = sp.Matrix([[0, 1], [-5, -6]]); B = sp.Matrix([0, 1]); C = sp.Matrix([[-18, -24]]); D = 4
R = (s * sp.eye(2) - A).inv()
check("(sI-A)^-1 B = [1, s]/(s^2+6s+5)", sp.simplify(R * B - sp.Matrix([1, s]) / (s**2 + 6 * s + 5)) == sp.zeros(2, 1))
G = sp.simplify((C * R * B)[0] + D)
check("G(s) = (4s^2 + 2)/((s+1)(s+5))", sp.simplify(G - (4 * s**2 + 2) / ((s + 1) * (s + 5))) == 0)

print("Task 1(b)")
Y = G / s
check("partial fractions: 2/5/s - 3/2/(s+1) + 51/10/(s+5)",
      sp.simplify(sp.apart(Y, s) - (sp.Rational(2, 5) / s - sp.Rational(3, 2) / (s + 1) + sp.Rational(51, 10) / (s + 5))) == 0)
y = sp.Rational(2, 5) - sp.Rational(3, 2) * sp.exp(-t) + sp.Rational(51, 10) * sp.exp(-5 * t)
check("inverse Laplace gives y(t)", sp.simplify(iL(Y) - y) == 0)
tt = np.linspace(0, 6, 600)
_, ysim = step(StateSpace(np.array(A, float), np.array(B, float), np.array(C, float), [[D]]), T=tt)
yf = sp.lambdify(t, y, "numpy")(tt)
check("matches scipy step() of the state-space model", np.allclose(ysim[1:], yf[1:], atol=1e-6))
check("y(0+) = 4 = D (jump because of the feedthrough)", y.subs(t, 0) == 4)

print("Task 2")
G2 = 1 / (s**2 + 3 * s + 2)
check("2a: y(0+) = lim_{s->oo} s G(s)/s = 0", sp.limit(G2, s, sp.oo) == 0)
check("2a: y(oo)  = lim_{s->0} s G(s)/s = 1/2", sp.limit(G2, s, 0) == sp.Rational(1, 2))
y2 = iL(G2 / s)
check("2a: true step response 1/2 - e^-t + 1/2 e^-2t confirms both", sp.simplify(y2 - (sp.Rational(1, 2) - sp.exp(-t) + sp.exp(-2 * t) / 2)) == 0)
check("2b: y(0+) = lim G(s) = 4, y(oo) = G(0) = 2/5", sp.limit(G, s, sp.oo) == 4 and G.subs(s, 0) == sp.Rational(2, 5))

fig, ax = plt.subplots(figsize=(6.4, 3.6))
ax.plot(tt, yf, lw=2, label=r"$y(t)=\frac{2}{5}-\frac{3}{2}e^{-t}+\frac{51}{10}e^{-5t}$")
ax.axhline(0.4, color="grey", ls="--", lw=1, label=r"$y(\infty)=G(0)=2/5$")
ax.plot(0, 4, "ro", label=r"$y(0^+)=D=4$")
ax.set_xlabel("t"); ax.grid(alpha=0.3); ax.legend()
ax.set_title("Task 1(b) / 2(b): step response", fontsize=10)
save(fig, "task1_step.png")
