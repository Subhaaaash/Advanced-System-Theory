# Exercise 5 — Laplace Transform

Lecture: Week 05 — Laplace transform (complex frequency domain). Problem sheet: Exercise 5 (keep a local copy in [`../course-material/`](../course-material/); it is not published here).

## Files

| File | What it contains |
|---|---|
| [`concepts.md`](concepts.md) · [PDF](pdf/concepts.pdf) | Intuitive overview (calculus → algebra, the transfer function as fingerprint, topic-by-topic intuition), definition and ROC, transform pairs (incl. $te^{-\alpha t}$ and time delay), properties, partial fractions (distinct, repeated, complex poles), initial value problems, initial/final value theorems and when they fail, transfer functions from ODEs and state space, interconnections, poles and zeros (non-minimum phase), standard second-order system, $e^{\boldsymbol{A}t}$ via Laplace, cheat sheet |
| [`solutions.md`](solutions.md) · [PDF](pdf/solutions.pdf) | Tasks 1–4, fully worked |
| [`python/lecture_examples.py`](python/lecture_examples.py) | All slide examples checked (table pairs, IVP, RLC circuit, $e^{\boldsymbol{A}t}$) |
| [`python/task1_task2_transfer_function.py`](python/task1_task2_transfer_function.py) | Tasks 1–2: $\boldsymbol{C}(s\boldsymbol{I}-\boldsymbol{A})^{-1}\boldsymbol{B}+\boldsymbol{D}$, step response, IVT/FVT |
| [`python/task3_second_order.py`](python/task3_second_order.py) | Task 3: $\omega_n$, $\zeta$, $K$, the three damping cases, plot |
| [`python/task4_poles_zeros.py`](python/task4_poles_zeros.py) | Task 4: poles/zeros, overshoot vs. undershoot, delay, unstable response, plots |

Run any script with `python python/<name>.py` (needs `numpy scipy matplotlib sympy`).

## Progress

- [x] Week 5 concepts
- [x] Task 1 — Transfer function of LTI systems
- [x] Task 2 — Initial and final value theorem
- [x] Task 3 — Spring–mass–damper system
- [x] Task 4 — Poles and zeros

## Key results

- **Task 1:** $G(s) = \frac{4s^2+2}{(s+1)(s+5)}$, $y(t) = \frac25 - \frac32e^{-t} + \frac{51}{10}e^{-5t}$.
- **Task 2:** (a) $y(0^+) = 0$, $y(\infty) = \frac12$; (b) $y(0^+) = 4$, $y(\infty) = \frac25$.
- **Task 3:** $\omega_n = \sqrt{c/m}$, $\zeta = \frac{d}{2\sqrt{mc}}$, $K = K_F/c$, $G = \frac{K_F}{ms^2+ds+c}$.
- **Task 4:** RHP zero ⇒ undershoot, $e^{-s}$ ⇒ 1 s delay; 4(b) has RHP poles ⇒ growing oscillation, FVT not applicable.

![Task 4(a): overshoot vs. undershoot vs. delay](python/figures/task4a_step.png)
