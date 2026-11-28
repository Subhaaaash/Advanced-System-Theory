"""Week 7 lecture examples, checked numerically.

1. RLC circuit (R = 2.5, L = 1, C = 1) driven by sin(wt): the simulated steady state is
   A(w) sin(wt + phi(w)) with A = |H(jw)| and phi = angle H(jw)   (slides 6-9, 11-13)
2. Even/odd symmetry of |H(jw)| and angle H(jw)                     (slide 18)
3. First-order system 1/(s tau + 1): -3 dB and -45 deg at w = 1/tau, -20 dB/decade,
   straight-line phase approximation                               (slides 24-26)
4. Series connection: amplitudes in dB and phases add              (slide 27)
5. Worked example of concepts §9 and the scipy snippet of §10

Run:  python lecture_examples.py   (writes figures/lecture_rlc_sine.png, figures/lecture_rlc_bode.png)
"""
import numpy as np
import sympy as sp
from scipy import signal
import matplotlib.pyplot as plt
from common import check, save, db, phase_deg, pt1_phase_asym, W, bode_axes

R, L, C = 2.5, 1.0, 1.0
num, den = [1.0], [L * C, R * C, 1.0]


def H(w):
    s = 1j * w
    return 1.0 / (s**2 * L * C + s * R * C + 1.0)


print("1. Sine in -> sine out (RLC circuit)")
fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
for ax, w in zip(axes, [0.1, 1.0, 10.0]):
    t = np.linspace(0, 40 * 2 * np.pi / w, 40001)
    u = np.sin(w * t)
    _, y, _ = signal.lsim((num, den), u, t)
    # fit y = a sin(wt) + b cos(wt) on the last 10 periods (transient has died out)
    m = t > 30 * 2 * np.pi / w
    M = np.column_stack([np.sin(w * t[m]), np.cos(w * t[m])])
    a, b = np.linalg.lstsq(M, y[m], rcond=None)[0]
    A_sim, phi_sim = np.hypot(a, b), np.arctan2(b, a)
    A, phi = abs(H(w)), np.angle(H(w))
    check(f"w = {w:5}: simulated A = {A_sim:.4f}, |H(jw)| = {A:.4f}; "
          f"simulated phi = {np.degrees(phi_sim):7.2f} deg, angle H = {np.degrees(phi):7.2f} deg",
          abs(A_sim - A) < 1e-3 and abs(phi_sim - phi) < 1e-3)
    show = t < 6 * 2 * np.pi / w
    ax.plot(t[show], u[show], label="input $u$")
    ax.plot(t[show], y[show], label="output $y$")
    ax.set_title(rf"$\omega = {w:g}$ rad/s: $A = {A:.3f}$, $\varphi = {np.degrees(phi):.0f}^\circ$")
    ax.set_xlabel("$t$ in s")
    ax.grid(alpha=0.3)
axes[0].legend(loc="lower left", fontsize=8)
save(fig, "lecture_rlc_sine.png")

print("   symbolic: inserting y = A e^{j(wt+phi)} gives A e^{j phi} = H(jw)")
t_, w_ = sp.symbols("t omega", positive=True)
Aphi = sp.symbols("Aphi")  # stands for A e^{j phi}
y = Aphi * sp.exp(sp.I * w_ * t_)
ode = L * C * sp.diff(y, t_, 2) + R * C * sp.diff(y, t_) + y - sp.exp(sp.I * w_ * t_)
sol = sp.solve(sp.simplify(ode / sp.exp(sp.I * w_ * t_)), Aphi)[0]
s_ = sp.symbols("s")
check("A e^{j phi} = 1/(LC (jw)^2 + RC jw + 1)",
      sp.simplify(sol - (1 / (L * C * s_**2 + R * C * s_ + 1)).subs(s_, sp.I * w_)) == 0)

fig, ax1, ax2 = bode_axes(r"RLC circuit, $R = 2.5\,\Omega$, $L = 1$ H, $C = 1$ F")
ax1.plot(W, db(H(W)))
ax2.plot(W, phase_deg(H(W)))
save(fig, "lecture_rlc_bode.png")

print("2. Symmetry for real h(t)")
w = np.logspace(-2, 2, 50)
check("|H(-jw)| = |H(jw)|  (even)", np.allclose(abs(H(-w)), abs(H(w))))
check("angle H(-jw) = -angle H(jw)  (odd)", np.allclose(np.angle(H(-w)), -np.angle(H(w))))

print("3. First-order system 1/(s tau + 1)")
for tau in [0.1, 1.0, 10.0]:
    G = lambda w: 1 / (1j * w * tau + 1)  # noqa: E731
    wc = 1 / tau
    check(f"tau = {tau:4}: |G| at 1/tau = {db(G(wc)):.3f} dB (= -3.01), phase = {np.degrees(np.angle(G(wc))):.1f} deg",
          abs(db(G(wc)) + 10 * np.log10(2)) < 1e-12 and abs(np.degrees(np.angle(G(wc))) + 45) < 1e-12)
    slope = db(G(1000 * wc)) - db(G(100 * wc))
    check(f"           slope between 100/tau and 1000/tau = {slope:.3f} dB/decade", abs(slope + 20) < 1e-3)
    ph = np.degrees(np.angle(G(W)))
    err = np.max(np.abs(ph - pt1_phase_asym(W, tau)))
    check(f"           max error of straight-line phase = {err:.2f} deg (about 5.7 deg)", 5.5 < err < 6.0)

print("4. Series connection: dB and phases add")
H2 = lambda w: (1j * w) / (1j * w + 1)  # noqa: E731  a first-order high-pass, as on slide 28
w = np.logspace(-2, 2, 200)
check("A_dB(H1 H2) = A_dB(H1) + A_dB(H2)", np.allclose(db(H(w) * H2(w)), db(H(w)) + db(H2(w))))
check("phi(H1 H2) = phi(H1) + phi(H2)", np.allclose(phase_deg(H(w) * H2(w)), phase_deg(H(w)) + phase_deg(H2(w))))

print("5. Concepts §9 worked example H(s) = 10(s+1)/(s+10)")
Hx = lambda w: 10 * (1j * w + 1) / (1j * w + 10)  # noqa: E731
exp_db = {0.1: 0.04, 1: 2.97, 10: 17.03, 100: 19.96}
exp_ph = {0.1: 5.1, 1: 39.3, 10: 39.3, 100: 5.1}
for wv in exp_db:
    check(f"w = {wv:5}: {db(Hx(wv)):6.2f} dB, {np.degrees(np.angle(Hx(wv))):5.1f} deg",
          abs(db(Hx(wv)) - exp_db[wv]) < 0.006 and abs(np.degrees(np.angle(Hx(wv))) - exp_ph[wv]) < 0.06)
wm = np.sqrt(10)
check(f"largest phase {np.degrees(np.angle(Hx(wm))):.1f} deg at w = sqrt(10)",
      abs(np.degrees(np.angle(Hx(wm))) - 54.9) < 0.01 and np.all(np.angle(Hx(W)) <= np.angle(Hx(wm)) + 1e-12))
wv, mag, ph = signal.bode(([10, 10], [1, 10.1, 1, 0]), [0.1, 1, 10])
check("scipy.signal.bode returns dB and degrees (snippet in concepts §10)",
      np.allclose(mag, db((10j * wv + 10) / ((1j * wv)**3 + 10.1 * (1j * wv)**2 + 1j * wv))))
print("all lecture examples OK")
