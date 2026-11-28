"""Task 4 — series connection 10 * 1/s * (s+1) * 1/(s+10) * 1/(s+0.1).

(a) G(s) = (10s + 10)/(s^3 + 101/10 s^2 + s)
(b) A(w) = prod A_i(w), phi(w) = sum phi_i(w), A_dB = sum A_dB,i
(c) table of A_dB,i and phi_i at w = 10^-2 ... 10^2 (straight-line and exact), Bode plot

Run:  python task4_series_connection.py   (writes figures/task4_elements.png, figures/task4_bode.png)
"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt
from common import check, save, db, phase_deg, W, bode_axes, pt1_amp_asym, pt1_phase_asym

s = sp.symbols("s")
t, w = sp.symbols("t omega", positive=True)
c = sp.symbols("c")
R = sp.Rational

print("(a) series connection = product")
blocks = [10, 1 / s, s + 1, 1 / (s + 10), 1 / (s + R(1, 10))]
G = sp.cancel(sp.Mul(*blocks))
G_sheet = (10 * s + 10) / (s**3 + R(101, 10) * s**2 + s)
check(f"product = {G}", sp.simplify(G - G_sheet) == 0)
check("(s+10)(s+0.1) = s^2 + 10.1 s + 1", sp.expand((s + 10) * (s + R(1, 10))) == s**2 + R(101, 10) * s + 1)
num, den = sp.fraction(sp.together(G_sheet))
check(f"poles {sp.roots(sp.Poly(den, s))}, zero {sp.roots(sp.Poly(num, s))}",
      sp.roots(sp.Poly(den, s)) == {0: 1, -10: 1, R(-1, 10): 1} and sp.roots(sp.Poly(num, s)) == {-1: 1})

print("(b) insert u = e^{jwt}, y = c e^{jwt} into y''' + 10.1 y'' + y' = 10 u' + 10 u")
u = sp.exp(sp.I * w * t)
y = c * sp.exp(sp.I * w * t)
ode = sp.diff(y, t, 3) + R(101, 10) * sp.diff(y, t, 2) + sp.diff(y, t) - 10 * sp.diff(u, t) - 10 * u
sol = sp.solve(sp.simplify(ode / u), c)[0]
check("c = A e^{j phi} = G(jw)", sp.simplify(sol - G_sheet.subs(s, sp.I * w)) == 0)

f = [lambda w: 10 + 0 * w,
     lambda w: 1 / (1j * w),
     lambda w: 1j * w + 1,
     lambda w: 1 / (1j * w + 10),
     lambda w: 1 / (1j * w + 0.1)]
Gw = lambda w: (10j * w + 10) / ((1j * w)**3 + 10.1 * (1j * w)**2 + 1j * w)  # noqa: E731
prod = np.prod([fi(W) for fi in f], axis=0)
check("G(jw) = product of the element responses", np.allclose(Gw(W), prod))
check("A_dB = sum of A_dB,i", np.allclose(db(Gw(W)), sum(db(fi(W)) for fi in f)))
check("phi = sum of phi_i (unwrapped)", np.allclose(phase_deg(Gw(W)), sum(phase_deg(fi(W)) for fi in f)))

print("(c) table")
names = ["P   10", "I   1/s", "PD  s+1", "PT1 1/(s+10)", "PT1 1/(s+0.1)"]
# straight-line (asymptotic) values, written in time-constant form
amp_asym = [lambda w: 20 + 0 * w,
            lambda w: -20 * np.log10(w),
            lambda w: -pt1_amp_asym(w, 1, 1),
            lambda w: pt1_amp_asym(w, 0.1, 0.1),
            lambda w: pt1_amp_asym(w, 10, 10)]
ph_asym = [lambda w: 0 * w,
           lambda w: -90 + 0 * w,
           lambda w: -pt1_phase_asym(w, 1),
           lambda w: pt1_phase_asym(w, 0.1),
           lambda w: pt1_phase_asym(w, 10)]
wt = np.array([1e-2, 1e-1, 1, 1e1, 1e2])
expected_amp = [[20] * 5, [40, 20, 0, -20, -40], [0, 0, 0, 20, 40], [-20, -20, -20, -20, -40], [20, 20, 0, -20, -40]]
expected_ph = [[0] * 5, [-90] * 5, [0, 0, 45, 90, 90], [0, 0, 0, -45, -90], [0, -45, -90, -90, -90]]
hdr = "".join(f"{x:>10g}" for x in wt)
print(f"    {'A_dB straight-line':24}{hdr}")
for n, a, e in zip(names, amp_asym, expected_amp):
    vals = a(wt)
    print(f"    {n:24}" + "".join(f"{v:10.1f}" for v in vals))
    assert np.allclose(vals, e), n
tot_a = sum(a(wt) for a in amp_asym)
print(f"    {'sum':24}" + "".join(f"{v:10.1f}" for v in tot_a))
print(f"    {'exact A_dB of G':24}" + "".join(f"{v:10.2f}" for v in db(Gw(wt))))
check("straight-line sum = 60, 40, 0, -20, -60 dB", np.allclose(tot_a, [60, 40, 0, -20, -60]))
print(f"    {'phi straight-line':24}{hdr}")
for n, p, e in zip(names, ph_asym, expected_ph):
    vals = p(wt)
    print(f"    {n:24}" + "".join(f"{v:10.1f}" for v in vals))
    assert np.allclose(vals, e), n
tot_p = sum(p(wt) for p in ph_asym)
print(f"    {'sum':24}" + "".join(f"{v:10.1f}" for v in tot_p))
check("straight-line phase sum = -90, -135, -135, -135, -180 deg", np.allclose(tot_p, [-90, -135, -135, -135, -180]))
print("    exact element values:")
for n, fi in zip(names, f):
    print(f"    {n:24}" + "".join(f"{v:10.2f}" for v in db(fi(wt))) + "   dB")
    print(f"    {'':24}" + "".join(f"{v:10.2f}" for v in np.degrees(np.angle(fi(wt)))) + "   deg")
ex_ph = sum(np.degrees(np.angle(fi(wt))) for fi in f)
print(f"    {'exact phi of G':24}" + "".join(f"{v:10.2f}" for v in ex_ph))
check("exact phase of G equals the sum of exact element phases",
      np.allclose(ex_ph, phase_deg(Gw(np.logspace(-2, 2, 801)))[::200]))

wm = np.logspace(-1, 1, 20001)
pm = phase_deg(Gw(wm))
check(f"exact phase between 0.1 and 10 rad/s stays in [{pm.min():.1f}, {pm.max():.1f}] deg (about -147 ... -123)",
      abs(pm.min() + 146.78) < 0.01 and abs(pm.max() + 123.22) < 0.01)

# figures
fig, ax1, ax2 = bode_axes("Task 4: the five elements (exact, thin) and their straight-line approximations (dashed)")
for i, (n, fi, a, p) in enumerate(zip(names, f, amp_asym, ph_asym)):
    col = f"C{i}"
    ax1.plot(W, db(fi(W)), color=col, lw=1, label=n)
    ax1.plot(W, a(W), "--", color=col, lw=1)
    ax2.plot(W, np.degrees(np.angle(fi(W))), color=col, lw=1)
    ax2.plot(W, p(W), "--", color=col, lw=1)
ax1.legend(fontsize=7, ncol=2)
ax2.set_ylim(-100, 100)
save(fig, "task4_elements.png")

fig, ax1, ax2 = bode_axes(r"Task 4: $G(s) = \frac{10s + 10}{s^3 + 10.1 s^2 + s}$")
ax1.plot(W, db(Gw(W)), lw=2, label="exact")
ax1.plot(W, sum(a(W) for a in amp_asym), "--", label="sum of straight lines")
ax1.plot(wt, tot_a, "o", color="C1")
ax2.plot(W, phase_deg(Gw(W)), lw=2, label="exact")
ax2.plot(W, sum(p(W) for p in ph_asym), "--", label="sum of straight lines")
ax2.plot(wt, tot_p, "o", color="C1")
for wc in (0.1, 1, 10):
    for ax in (ax1, ax2):
        ax.axvline(wc, color="k", lw=0.6, ls=":")
ax1.legend(fontsize=8)
ax2.set_ylim(-200, -60)
ax2.set_yticks(np.arange(-180, -59, 30))
save(fig, "task4_bode.png")
plt.close("all")
print("Task 4 OK")
