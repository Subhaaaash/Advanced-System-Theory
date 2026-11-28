# Exercise 7 — Frequency Response

Lecture: Week 07 — Frequency response 1/2. Problem sheet: Exercise 7 (keep a local copy in [`../course-material/`](../course-material/); it is not published here).

## Files

| File | What it contains |
|---|---|
| [`concepts.md`](concepts.md) · [PDF](pdf/concepts.pdf) | Intuition (sine in → sine out, only amplitude and phase change), complex-number toolkit, derivation of $H(j\omega) = A(\omega)e^{j\varphi(\omega)}$, gain and phase shift, decibels and log axes, P/I/D elements, PT$_1$ (asymptotes, $-3$ dB cutoff, straight-line phase), PD element, series connections (Bode plots add), hand-sketching recipe with a worked example, software commands, cheat sheet |
| [`solutions.md`](solutions.md) · [PDF](pdf/solutions.pdf) | Tasks 1–4, fully worked, including the filled-in tables of Task 4(c) |
| [`python/lecture_examples.py`](python/lecture_examples.py) | Slide examples checked: RLC circuit simulated with sine inputs vs. $\lvert H(j\omega)\rvert$, $\angle H(j\omega)$; even/odd symmetry; first-order $-3$ dB / $-45^\circ$ / $-20$ dB/dec; series addition; concepts worked example |
| [`python/task1_p_i_d_elements.py`](python/task1_p_i_d_elements.py) | Task 1: $G(s)$ of P, I, D from the ODEs, amplitudes and phases, mirror property, Bode plot |
| [`python/task2_task3_pt1_pd.py`](python/task2_task3_pt1_pd.py) | Tasks 2 and 3: PT$_1$ and PD transfer functions, cutoff frequency, limits, asymptote errors, Bode plots and comparison |
| [`python/task4_series_connection.py`](python/task4_series_connection.py) | Task 4: product of the blocks, ODE substitution, dB/phase addition, the complete table (straight-line and exact), Bode plots |

Run any script with `python python/<name>.py` (needs `numpy scipy matplotlib sympy`).

## Progress

- [x] Week 7 concepts
- [x] Task 1 — Proportional/Integral/Differential element
- [x] Task 2 — PT$_1$ element
- [x] Task 3 — PD element
- [x] Task 4 — Compounded element (higher-order system)

## Key results

- **Task 1:** P: $K$, flat, $0^\circ$. I: $\frac1s$, $-20$ dB/dec through 0 dB at $\omega = 1$, $-90^\circ$. D: $s$, $+20$ dB/dec, $+90^\circ$ — the mirror image of I.
- **Task 2:** $G(s) = \frac{K}{Ts + 1}$; for $K = T = 1$: $0$ dB / $0^\circ$ at low frequency, $-3$ dB / $-45^\circ$ at the cutoff $\omega_c = \frac1T = 1$, $-20$ dB/dec / $-90^\circ$ at high frequency.
- **Task 3:** $G(s) = K(Ts + 1)$ (improper); the mirror image of the PT$_1$ element: $+3$ dB / $+45^\circ$ at $\omega = 1$, $+20$ dB/dec / $+90^\circ$.
- **Task 4:** $G(s) = \frac{10s + 10}{s^3 + \frac{101}{10}s^2 + s}$; $A_\mathrm{dB} = \sum A_{\mathrm{dB},i}$, $\varphi = \sum\varphi_i$; straight-line totals at $\omega = 10^{-2},\dots,10^2$: $60, 40, 0, -20, -60$ dB and $-90^\circ, -135^\circ, -135^\circ, -135^\circ, -180^\circ$.

![Task 4: Bode diagram of the series connection](python/figures/task4_bode.png)
