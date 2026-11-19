# Exercise 6 — z-Transform

Lecture: Week 06 — z-transform (complex frequency domain). Problem sheet: Exercise 6 (keep a local copy in [`../course-material/`](../course-material/); it is not published here).

## Files

| File | What it contains |
|---|---|
| [`concepts.md`](concepts.md) · [PDF](pdf/concepts.pdf) | Intuitive overview (Laplace ↔ z dictionary, $z^{-1}$ = one step ago), definition and ROC, geometric series, transform pairs with derivations, properties (delay rule with initial conditions, $(-1)^k$ scaling), inverse transform by partial fractions (real, complex, improper, repeated), transfer functions from difference equations and back, block diagrams (delay chains, modulators), initial value problems, IVT/FVT, poles and the unit circle, $z = e^{sT_s}$ vs. forward Euler vs. bilinear transform, cheat sheet |
| [`solutions.md`](solutions.md) · [PDF](pdf/solutions.pdf) | Tasks 1–3, fully worked |
| [`python/lecture_examples.py`](python/lecture_examples.py) | All slide examples checked (ROC, table pairs, delay rule, transfer functions, initial value problem, IVT/FVT, bilinear RLC) |
| [`python/task1_block_diagrams.py`](python/task1_block_diagrams.py) | Task 1: modulator formula and time variance, $G(z)$ of (b), literal simulation of the (c) diagram vs. $Y(z)$ and the closed-form step response |
| [`python/task2_euler_vs_bilinear.py`](python/task2_euler_vs_bilinear.py) | Task 2: substitutions, pole tables for $T_s = 0.5$ and $3$, unit-circle checks, z-plane plot |
| [`python/task3_transfer_functions.py`](python/task3_transfer_functions.py) | Task 3: $G(z)$, poles, zeros, partial fractions, impulse responses vs. iteration |

Run any script with `python python/<name>.py` (needs `numpy scipy matplotlib sympy`).

## Progress

- [x] Week 6 concepts
- [x] Task 1 — Block diagram representation of systems
- [x] Task 2 — Bilinear transform vs. forward Euler
- [x] Task 3 — Discrete transfer function

## Key results

- **Task 1:** (a) $y = [(-1)^ku] * h_2 + u * h_1$ (time-varying, no single $G$); (b) $G(z) = \frac{z + \beta}{z - \alpha}$; (c) $y[k] + \frac12y[k-1] + \frac14y[k-2] = \frac14(u[k] + u[k-1] - u[k-2])$, step response $y[k] = \frac17 - \frac17(\frac12)^k\cos\frac{2\pi k}{3} + \frac{2}{7\sqrt3}(\frac12)^k\sin\frac{2\pi k}{3}$.
- **Task 2:** Euler $z = 1 + pT_s$, bilinear $z = \frac{2 + pT_s}{2 - pT_s}$, exact $e^{pT_s}$. Bilinear keeps stable/marginal/unstable for every $T_s$; Euler makes $H_1$ unstable at $T_s = 3$ and $H_4$ unstable for every $T_s$.
- **Task 3:** (a) poles $0.9, -0.5$, zeros $0, -2$, $h = \frac{29}{14}0.9^n - \frac{15}{14}(-0.5)^n$; (b) pole $0.8$, zero $-2$, $h = 3.5\cdot0.8^n - 2.5\delta[n]$; (c) $y[n] - 1.3y[n-1] + 0.36y[n-2] = x[n]$, poles $0.4, 0.9$.

![Task 2: poles in the z-plane](python/figures/task2_pole_map.png)
