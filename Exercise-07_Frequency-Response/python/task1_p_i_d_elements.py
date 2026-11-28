"""Task 1 — proportional, integral and derivative element.

P: y = K u        -> G(s) = K
I: dy/dt = u      -> G(s) = 1/s
D: y = du/dt      -> G(s) = s

Run:  python task1_p_i_d_elements.py   (writes figures/task1_p_i_d_bode.png)
"""
import numpy as np
import sympy as sp
from common import check, save, db, W, bode_axes

t, w, K = sp.symbols("t omega K", positive=True)
s, c = sp.symbols("s c")  # c stands for A e^{j phi}

print("(a) transfer functions from the ODEs (insert u = e^{jwt}, y = c e^{jwt})")
u = sp.exp(sp.I * w * t)
y = c * sp.exp(sp.I * w * t)
cases = {
    "P": (y - K * u, K),
    "I": (sp.diff(y, t) - u, 1 / s),
    "D": (y - sp.diff(u, t), s),
}
for name, (ode, G) in cases.items():
    sol = sp.solve(sp.simplify(ode / sp.exp(sp.I * w * t)), c)[0]
    check(f"{name}: A e^(j phi) = G(jw) with G(s) = {G}", sp.simplify(sol - G.subs(s, sp.I * w)) == 0)

print("    amplitudes and phases")
GI = 1 / (sp.I * w)
GD = sp.I * w
check("I: A = 1/w, phi = -pi/2", sp.simplify(sp.Abs(GI) - 1 / w) == 0 and sp.simplify(sp.arg(GI) + sp.pi / 2) == 0)
check("D: A = w,   phi = +pi/2", sp.simplify(sp.Abs(GD) - w) == 0 and sp.simplify(sp.arg(GD) - sp.pi / 2) == 0)
for wv, aI, aD in [(0.01, 40, -40), (0.1, 20, -20), (1, 0, 0), (10, -20, 20), (100, -40, 40)]:
    check(f"w = {wv:6}: A_dB,I = {db(1/(1j*wv)):6.1f} dB, A_dB,D = {db(1j*wv):6.1f} dB",
          abs(db(1 / (1j * wv)) - aI) < 1e-9 and abs(db(1j * wv) - aD) < 1e-9)
check("P with K = 10: 20 dB, 0 deg", abs(db(10) - 20) < 1e-12)

print("(b) comparison: G_D = 1/G_I, so A_dB,D = -A_dB,I and phi_D = -phi_I")
check("mirror image in the 0 dB / 0 deg line", np.allclose(db(1j * W), -db(1 / (1j * W)))
      and np.allclose(np.angle(1j * W), -np.angle(1 / (1j * W))))

Kp = 10.0
fig, ax1, ax2 = bode_axes(r"Task 1: P ($K = 10$), I ($1/s$) and D ($s$) element")
ax1.plot(W, db(Kp * np.ones_like(W)), label=r"P: $K = 10$")
ax1.plot(W, db(1 / (1j * W)), label=r"I: $1/s$  ($-20$ dB/dec)")
ax1.plot(W, db(1j * W), label=r"D: $s$  ($+20$ dB/dec)")
ax2.plot(W, np.zeros_like(W), label="P")
ax2.plot(W, -90 * np.ones_like(W), label="I")
ax2.plot(W, 90 * np.ones_like(W), label="D")
ax1.legend(fontsize=8)
ax2.set_ylim(-120, 120)
save(fig, "task1_p_i_d_bode.png")
print("Task 1 OK")
