---
title: "Exercise 7 — Step-by-Step Solutions"
subtitle: "Advanced System Theory · Frequency Response"
---

# Exercise 7 — Step-by-Step Solutions

**Course:** Advanced System Theory (Paderborn University, Automatic Control Group RAT, Prof. Dr. Erdal Kayacan)
**Covers:** Task 1 (a–b), Task 2 (a–b), Task 3 (a–c), Task 4 (a–c)
**Checking:** no official solution was available when this was written. Every result is verified by the scripts in [`python/`](python/) — symbolic substitution of $e^{j\omega t}$ into each ODE (SymPy), and numerical evaluation of every amplitude and phase in the tables.

Every step is written out. References like "Concepts §6.3" point to [`concepts.md`](concepts.md). Notation as on the sheet: $u(t) = e^{j\omega t}$, $y(t) = A(\omega)e^{j(\omega t + \varphi(\omega))} = G(j\omega)e^{j\omega t}$, $G(j\omega) = A(\omega)e^{j\varphi(\omega)}$, $A_\mathrm{dB}(\omega) = 20\log_{10}A(\omega)$ (the lecture writes $H$ instead of $G$). Transfer functions assume zero initial conditions. Angles are given in degrees ($90^\circ = \frac\pi2$).

---

## Contents

- [Task 1 — Proportional, integral and derivative element](#task-1--proportional-integral-and-derivative-element)
- [Task 2 — PT$_1$ element](#task-2--pt1-element)
- [Task 3 — PD element](#task-3--pd-element)
- [Task 4 — Compounded element: higher-order system](#task-4--compounded-element-higher-order-system)
- [Summary of results](#summary-of-results)

---

## Task 1 — Proportional, integral and derivative element

### 1(a) — Transfer functions, $G(j\omega)$ and Bode diagrams

**Method for all three** (Concepts §2.3): Laplace-transform the ODE with zero initial conditions ($\frac{\mathrm{d}}{\mathrm{d}t}\to s$), form $G(s) = \frac{Y(s)}{U(s)}$, put $s = j\omega$, then read off the magnitude $A(\omega) = \lvert G(j\omega)\rvert$ and the angle $\varphi(\omega) = \angle G(j\omega)$.

#### Proportional element: $y(t) = Ku(t)$

**Step 1 — Transfer function.** $Y(s) = KU(s)$, so

$$
G(s) = K .
$$

**Step 2 — Frequency response.** There is no $s$ to replace:

$$
G(j\omega) = K .
$$

**Step 3 — Amplitude and phase.** $K$ is a positive real number, i.e. it lies on the positive real axis (Concepts §1.2):

$$
A(\omega) = K,\qquad A_\mathrm{dB}(\omega) = 20\log_{10}K,\qquad \varphi(\omega) = 0^\circ .
$$

Both curves are **horizontal lines**: every frequency is amplified by the same factor and nothing is delayed. (For $K < 0$ the phase would be $\pm180^\circ$.) Example: $K = 10$ gives $20$ dB.

#### Integral element: $\dot y(t) = u(t)$

**Step 1 — Transfer function.** $sY(s) = U(s)$, so

$$
G(s) = \frac1s .
$$

**Step 2 — Frequency response.** With $\frac1j = -j$ (Concepts §1.3):

$$
G(j\omega) = \frac{1}{j\omega} = -\frac{j}{\omega} .
$$

**Step 3 — Amplitude and phase.** $-\frac{j}{\omega}$ lies on the **negative imaginary axis** at distance $\frac1\omega$:

$$
A(\omega) = \frac1\omega,\qquad A_\mathrm{dB}(\omega) = 20\log_{10}\frac1\omega = -20\log_{10}\omega,\qquad \varphi(\omega) = -90^\circ .
$$

**Step 4 — Shape.** $-20\log_{10}\omega$ is a straight line in $\log_{10}\omega$ with slope $-20$ dB per decade (Concepts §4.3). It crosses $0$ dB where $\log_{10}\omega = 0$, i.e. at $\omega = 1$:

| $\omega$ | $10^{-2}$ | $10^{-1}$ | $10^0$ | $10^1$ | $10^2$ |
|---|---|---|---|---|---|
| $A_\mathrm{dB}$ | $40$ | $20$ | $0$ | $-20$ | $-40$ |
| $\varphi$ | $-90^\circ$ | $-90^\circ$ | $-90^\circ$ | $-90^\circ$ | $-90^\circ$ |

#### Derivative element: $y(t) = \dot u(t)$

**Step 1 — Transfer function.** $Y(s) = sU(s)$, so

$$
G(s) = s .
$$

**Step 2 — Frequency response.**

$$
G(j\omega) = j\omega .
$$

**Step 3 — Amplitude and phase.** $j\omega$ lies on the **positive imaginary axis** at distance $\omega$:

$$
A(\omega) = \omega,\qquad A_\mathrm{dB}(\omega) = 20\log_{10}\omega,\qquad \varphi(\omega) = +90^\circ .
$$

**Step 4 — Shape.** A straight line with slope $+20$ dB/decade through $0$ dB at $\omega = 1$:

| $\omega$ | $10^{-2}$ | $10^{-1}$ | $10^0$ | $10^1$ | $10^2$ |
|---|---|---|---|---|---|
| $A_\mathrm{dB}$ | $-40$ | $-20$ | $0$ | $20$ | $40$ |
| $\varphi$ | $+90^\circ$ | $+90^\circ$ | $+90^\circ$ | $+90^\circ$ | $+90^\circ$ |

**Check with the sheet's ansatz (I element).** Insert $u = e^{j\omega t}$ and $y = A e^{j\varphi}e^{j\omega t}$ into $\dot y = u$: $j\omega\,Ae^{j\varphi}e^{j\omega t} = e^{j\omega t}$, so $Ae^{j\varphi} = \frac{1}{j\omega}$ ✓ — the same as $G(j\omega)$.

![Task 1: Bode diagrams of the P, I and D element](python/figures/task1_p_i_d_bode.png)

### 1(b) — Comparing the I and the D element

**Step 1 — They are reciprocals.**

$$
G_D(s) = s = \frac{1}{1/s} = \frac{1}{G_I(s)} .
$$

**Step 2 — Consequence for the Bode plot** (Concepts §5.4, mirror rule). Since $\log\frac1A = -\log A$ and $\angle\frac1z = -\angle z$:

$$
A_{\mathrm{dB},D}(\omega) = -A_{\mathrm{dB},I}(\omega),\qquad \varphi_D(\omega) = -\varphi_I(\omega) .
$$

The D plot is the I plot **mirrored at the 0 dB line and at the $0^\circ$ line**.

**Step 3 — Comparison.**

| | I element $\frac1s$ | D element $s$ |
|---|---|---|
| amplitude | $\frac1\omega$, falls at $-20$ dB/dec | $\omega$, rises at $+20$ dB/dec |
| 0 dB crossing | $\omega = 1$ | $\omega = 1$ |
| phase | $-90^\circ$ (output **lags** a quarter period) | $+90^\circ$ (output **leads** a quarter period) |
| passes mainly | low frequencies (infinite gain at $\omega\to0$) | high frequencies (infinite gain at $\omega\to\infty$, amplifies noise) |
| time domain | $\int\sin(\omega t) = \frac1\omega\sin(\omega t - 90^\circ)$ | $\frac{\mathrm{d}}{\mathrm{d}t}\sin(\omega t) = \omega\sin(\omega t + 90^\circ)$ |

---

## Task 2 — PT$_1$ element

### 2(a) — Transfer function

**Step 1 — Laplace transform** of $T\dot y(t) + y(t) = Ku(t)$ with zero initial conditions:

$$
TsY(s) + Y(s) = KU(s) .
$$

**Step 2 — Factor out $Y$ and divide:**

$$
(Ts + 1)Y(s) = KU(s)\quad\Rightarrow\quad \boxed{G(s) = \frac{Y(s)}{U(s)} = \frac{K}{Ts + 1}} .
$$

One pole at $s = -\frac1T$, no zeros, DC gain $G(0) = K$.

**Step 3 — Frequency response** (needed for (b)). Put $s = j\omega$:

$$
G(j\omega) = \frac{K}{1 + j\omega T} .
$$

Magnitude and angle with Concepts §1.4 (top: $K$, angle $0^\circ$; bottom: magnitude $\sqrt{1 + \omega^2T^2}$, angle $\arctan(\omega T)$):

$$
A(\omega) = \frac{K}{\sqrt{1 + \omega^2T^2}},\qquad
A_\mathrm{dB}(\omega) = 20\log_{10}K - 10\log_{10}\big(1 + \omega^2T^2\big),\qquad
\varphi(\omega) = -\arctan(\omega T) .
$$

(Equivalently, in Cartesian form: $G(j\omega) = \frac{K}{1 + \omega^2T^2} - j\frac{K\omega T}{1 + \omega^2T^2}$ — positive real part, negative imaginary part, so the angle lies between $0^\circ$ and $-90^\circ$.)

**Why "coupling of the P and I element":** for slow inputs ($\omega T\ll1$) $G\approx K$ (P behaviour); for fast inputs ($\omega T\gg1$) $G\approx\frac{K}{Ts}$ (I behaviour).

### 2(b) — Approximate Bode diagram for $K = T = 1$

With $K = T = 1$:

$$
G(j\omega) = \frac{1}{1 + j\omega},\qquad A(\omega) = \frac{1}{\sqrt{1 + \omega^2}},\qquad A_\mathrm{dB}(\omega) = -10\log_{10}(1 + \omega^2),\qquad \varphi(\omega) = -\arctan\omega .
$$

**Low frequency, $\omega\to0$.** $\omega^2\ll1$, so $1 + \omega^2\approx1$:

$$
A\to1,\qquad A_\mathrm{dB}\to0\ \mathrm{dB},\qquad \varphi\to-\arctan0 = 0^\circ .
$$

Slow inputs pass unchanged — a horizontal line at 0 dB.

**High frequency, $\omega\to\infty$.** $\omega^2\gg1$, so $1 + \omega^2\approx\omega^2$:

$$
A\approx\frac{1}{\omega},\qquad A_\mathrm{dB}\approx-20\log_{10}\omega\ (\text{slope } -20\ \mathrm{dB/decade}),\qquad \varphi\to-90^\circ .
$$

Fast inputs are attenuated like an integrator. This line also passes through $0$ dB at $\omega = 1$, so **the two asymptotes meet at $\omega = \frac1T = 1$**.

**Intermediate frequency, $\omega = \frac1T = 1$.**

$$
A(1) = \frac{1}{\sqrt{1 + 1}} = \frac{1}{\sqrt2}\approx0.707,\qquad
A_\mathrm{dB}(1) = -10\log_{10}2\approx-3.01\ \mathrm{dB},\qquad
\varphi(1) = -\arctan1 = -45^\circ .
$$

**This is the cutoff frequency.** The sheet defines $\omega_c$ by $A(\omega_c) = \frac{G(0)}{\sqrt2} = \frac{A_\mathrm{max}}{\sqrt2}$. Here $G(0) = 1$ is the maximum of $A(\omega)$ (the denominator $\sqrt{1 + \omega^2}$ is smallest at $\omega = 0$), and in general

$$
\frac{K}{\sqrt{1 + \omega_c^2T^2}} = \frac{K}{\sqrt2}\ \Longleftrightarrow\ 1 + \omega_c^2T^2 = 2\ \Longleftrightarrow\ \omega_c = \frac1T .
$$

At $\omega_c$ the output power $A^2 = \frac12$ is half its maximum, i.e. $-3$ dB ✓.

**Summary of the approximation:**

| | $\omega\to0$ | $\omega = \frac1T = 1$ | $\omega\to\infty$ |
|---|---|---|---|
| $A(\omega)$ | $1$ | $\frac{1}{\sqrt2}$ | $\frac1\omega\to0$ |
| $A_\mathrm{dB}(\omega)$ | $0$ dB | $-3$ dB | $-20$ dB/decade |
| $\varphi(\omega)$ | $0^\circ$ | $-45^\circ$ | $-90^\circ$ |

**How to draw it** (Concepts §6.3, §6.5):

- Amplitude: horizontal line at 0 dB up to $\omega = 1$, then a line falling 20 dB per decade ($-20$ dB at $\omega = 10$, $-40$ dB at $\omega = 100$). The true curve is rounded and passes 3 dB below the corner.
- Phase: $0^\circ$ up to $\omega = 0.1$, a straight ramp through $-45^\circ$ at $\omega = 1$ down to $-90^\circ$ at $\omega = 10$, then $-90^\circ$. (Exact: $-5.7^\circ$ at $0.1$ and $-84.3^\circ$ at $10$.)

| $\omega$ | $0.1$ | $1$ | $10$ |
|---|---|---|---|
| exact $A_\mathrm{dB}$ | $-0.04$ dB | $-3.01$ dB | $-20.04$ dB |
| exact $\varphi$ | $-5.71^\circ$ | $-45^\circ$ | $-84.29^\circ$ |

![Task 2: Bode diagram of the PT1 element with asymptotes](python/figures/task2_pt1_bode.png)

---

## Task 3 — PD element

### 3(a) — Transfer function

**Step 1 — Laplace transform** of $y(t) = K\big(T\dot u(t) + u(t)\big)$ with zero initial conditions:

$$
Y(s) = K\big(TsU(s) + U(s)\big) = K(Ts + 1)U(s) .
$$

**Step 2 — Divide by $U(s)$:**

$$
\boxed{G(s) = K(Ts + 1)} .
$$

One zero at $s = -\frac1T$, no poles. The numerator has higher degree than the denominator, so $G$ is **improper**: the gain grows without bound at high frequency, and the output needs the derivative of the input at the present instant. That is why the sheet calls the element non-causal — it cannot be built exactly (Concepts §7.3).

### 3(b) — Frequency response and Bode diagram for $K = 1$, $T = 1$ s

**Step 1 — Frequency response.**

$$
G(j\omega) = K(1 + j\omega T),\qquad A(\omega) = K\sqrt{1 + \omega^2T^2},\qquad \varphi(\omega) = +\arctan(\omega T) .
$$

The number $1 + j\omega T$ has positive real and positive imaginary part, so the angle lies between $0^\circ$ and $+90^\circ$.

**Step 2 — With $K = T = 1$:**

$$
G(j\omega) = 1 + j\omega,\qquad A_\mathrm{dB}(\omega) = 10\log_{10}(1 + \omega^2),\qquad \varphi(\omega) = \arctan\omega .
$$

**Step 3 — The three regions.**

| | $\omega\to0$ | $\omega = \frac1T = 1$ | $\omega\to\infty$ |
|---|---|---|---|
| $A(\omega)$ | $1$ | $\sqrt2$ | $\approx\omega$ |
| $A_\mathrm{dB}(\omega)$ | $0$ dB | $+3.01$ dB | rises at $+20$ dB/decade |
| $\varphi(\omega)$ | $0^\circ$ | $+45^\circ$ | $+90^\circ$ |

**Step 4 — Draw it.** Amplitude: 0 dB up to the corner $\omega = 1$, then rising 20 dB per decade ($+20$ dB at $\omega = 10$, $+40$ dB at $\omega = 100$); true curve 3 dB above the corner. Phase: $0^\circ$ up to $\omega = 0.1$, ramp through $+45^\circ$ at $\omega = 1$ to $+90^\circ$ at $\omega = 10$.

![Task 3: Bode diagram of the PD element](python/figures/task3_pd_bode.png)

### 3(c) — PT$_1$ vs. PD

**Step 1 — They are reciprocals** (both with $K = T = 1$):

$$
G_\mathrm{PD}(s) = s + 1 = \frac{1}{\frac{1}{s + 1}} = \frac{1}{G_\mathrm{PT_1}(s)} .
$$

**Step 2 — Mirror rule** (as in Task 1(b)):

$$
A_{\mathrm{dB},\mathrm{PD}}(\omega) = -A_{\mathrm{dB},\mathrm{PT_1}}(\omega),\qquad \varphi_\mathrm{PD}(\omega) = -\varphi_\mathrm{PT_1}(\omega) .
$$

**Step 3 — Comparison.**

| | PT$_1$ $\frac{1}{s + 1}$ | PD $s + 1$ |
|---|---|---|
| corner / cutoff | $\omega = 1$ | $\omega = 1$ (same) |
| low frequency | $0$ dB, $0^\circ$ | $0$ dB, $0^\circ$ (same) |
| at the corner | $-3$ dB, $-45^\circ$ | $+3$ dB, $+45^\circ$ |
| high frequency | $-20$ dB/dec, $\to-90^\circ$ | $+20$ dB/dec, $\to+90^\circ$ |
| behaviour | low-pass, phase **lag** | boosts high frequencies, phase **lead** |
| realisable? | yes (proper) | no, improper (non-causal) |

In the plot the two curves are mirror images about the 0 dB and the $0^\circ$ line.

![Task 3(c): PT1 and PD element in one diagram](python/figures/task3_pt1_vs_pd.png)

---

## Task 4 — Compounded element: higher-order system

The series connection is $U(s)\to\boxed{10}\to\boxed{\frac1s}\to\boxed{s + 1}\to\boxed{\frac{1}{s + 10}}\to\boxed{\frac{1}{s + 0.1}}\to Y(s)$.

### 4(a) — Transfer function

**Step 1 — Series means multiply** (Week 5, slide 18):

$$
G(s) = 10\cdot\frac1s\cdot(s + 1)\cdot\frac{1}{s + 10}\cdot\frac{1}{s + 0.1} = \frac{10(s + 1)}{s\,(s + 10)(s + 0.1)} .
$$

**Step 2 — Expand the numerator:** $10(s + 1) = 10s + 10$.

**Step 3 — Expand the denominator.** First the two linear factors:

$$
(s + 10)(s + 0.1) = s^2 + 0.1s + 10s + 1 = s^2 + 10.1s + 1 = s^2 + \tfrac{101}{10}s + 1 ,
$$

then multiply by $s$:

$$
s\big(s^2 + \tfrac{101}{10}s + 1\big) = s^3 + \tfrac{101}{10}s^2 + s .
$$

**Result:**

$$
\boxed{G(s) = \frac{10s + 10}{s^3 + \frac{101}{10}s^2 + s}}\quad\checkmark
$$

Poles $0$, $-10$, $-0.1$; zero $-1$.

### 4(b) — $G(j\omega) = A(\omega)e^{j\varphi(\omega)}$, and why dB and phases add

**Part 1 — $G(j\omega) = A(\omega)e^{j\varphi(\omega)}$ (following the hint).**

**Step 1 — The ODE of the system.** Cross-multiply $G(s) = \frac{Y}{U}$ and turn each power of $s$ back into a derivative (Week 5):

$$
\big(s^3 + \tfrac{101}{10}s^2 + s\big)Y(s) = (10s + 10)U(s)
\quad\Longleftrightarrow\quad
\dddot y(t) + \tfrac{101}{10}\ddot y(t) + \dot y(t) = 10\dot u(t) + 10u(t) .
$$

**Step 2 — Insert** $u(t) = e^{j\omega t}$ and $y(t) = A(\omega)e^{j(\omega t + \varphi(\omega))} = A e^{j\varphi}e^{j\omega t}$. Each derivative multiplies by $j\omega$ (Concepts §2.1, Step 3):

$$
Ae^{j\varphi}\Big[(j\omega)^3 + \tfrac{101}{10}(j\omega)^2 + (j\omega)\Big]e^{j\omega t} = \Big[10(j\omega) + 10\Big]e^{j\omega t} .
$$

**Step 3 — Divide by $e^{j\omega t}\neq0$ and solve:**

$$
A(\omega)e^{j\varphi(\omega)} = \frac{10(j\omega) + 10}{(j\omega)^3 + \frac{101}{10}(j\omega)^2 + (j\omega)} = G(j\omega)\quad\checkmark
$$

The same steps work for any ODE of the general form on the sheet (they are slides 11–13), so for **every** LTI system $G(j\omega) = A(\omega)e^{j\varphi(\omega)}$ with $A = \lvert G(j\omega)\rvert$ and $\varphi = \angle G(j\omega)$. In particular, applied to each block $i$ on its own:

$$
G_i(j\omega) = A_i(\omega)\,e^{j\varphi_i(\omega)},\qquad i = 1,\dots,5 .
$$

**Part 2 — Amplitudes multiply, phases add.**

**Step 4 — Series connection** (part (a)): $G(s) = G_1(s)G_2(s)\cdots G_5(s)$, hence also at $s = j\omega$. Insert the polar forms and use $e^{ja}e^{jb} = e^{j(a + b)}$:

$$
A(\omega)e^{j\varphi(\omega)} = G(j\omega) = \prod_iA_i(\omega)e^{j\varphi_i(\omega)} = \Big(\prod_iA_i(\omega)\Big)\,e^{j\sum_i\varphi_i(\omega)} .
$$

**Step 5 — Compare both sides.** Both are in polar form, magnitude $\ge0$ times $e^{j(\text{angle})}$, and $\lvert e^{j\theta}\rvert = 1$. Taking the magnitude of both sides gives the amplitudes; the angles then agree (up to whole turns of $360^\circ$, which do not change the complex number):

$$
A(\omega) = \prod_iA_i(\omega),\qquad \varphi(\omega) = \sum_i\varphi_i(\omega) .
$$

**Step 6 — Decibels.** The logarithm of a product is the sum of the logarithms:

$$
A_\mathrm{dB}(\omega) = 20\log_{10}\prod_iA_i(\omega) = \sum_i20\log_{10}A_i(\omega) = \sum_iA_{\mathrm{dB},i}(\omega)\quad\checkmark
$$

So the Bode diagram of the series connection is obtained by **adding** the amplitude curves (in dB) and **adding** the phase curves of the five elements.

### 4(c) — Table and approximate Bode diagram

**Step 1 — Each element in standard form** (Concepts §6.6: $\frac{1}{s + a} = \frac1a\cdot\frac{1}{\frac1as + 1}$, corner at $\omega = a$):

| Element | block | standard form | gain | corner $\frac1T$ |
|---|---|---|---|---|
| P | $10$ | $10$ | $20$ dB | – |
| I | $\frac1s$ | $\frac1s$ | 0 dB at $\omega = 1$ | – |
| PD | $s + 1$ | $1\cdot(1\cdot s + 1)$ | $K = 1$: $0$ dB | $10^0$ |
| PT$_1$ | $\frac{1}{s + 10}$ | $\frac{0.1}{0.1s + 1}$ | $K = 0.1$: $-20$ dB | $10^1$ |
| PT$_1$ | $\frac{1}{s + 0.1}$ | $\frac{10}{10s + 1}$ | $K = 10$: $+20$ dB | $10^{-1}$ |

The constants multiply to $10\cdot1\cdot0.1\cdot10 = 10$, i.e. the factors are only regrouped — the product is still $G(s)$.

**Step 2 — Straight-line value of each element at each decade.**

- P: always $20$ dB, $0^\circ$.
- I: $-20\log_{10}\omega$ → $40, 20, 0, -20, -40$ dB; always $-90^\circ$.
- PD (corner 1): $0$ dB up to $\omega = 1$, then $+20$ dB/dec → $0, 0, 0, 20, 40$ dB. Phase ramp from $0^\circ$ at $0.1$ via $45^\circ$ at $1$ to $90^\circ$ at $10$.
- PT$_1$ (corner 10, level $-20$ dB): $-20$ dB up to $\omega = 10$, then $-20$ dB/dec → $-20, -20, -20, -20, -40$ dB. Phase ramp from $0^\circ$ at $1$ via $-45^\circ$ at $10$ to $-90^\circ$ at $100$.
- PT$_1$ (corner 0.1, level $+20$ dB): $+20$ dB up to $\omega = 0.1$, then $-20$ dB/dec → $20, 20, 0, -20, -40$ dB. Phase ramp from $0^\circ$ at $0.01$ via $-45^\circ$ at $0.1$ to $-90^\circ$ at $1$.

**Step 3 — Fill in the tables and add each column** (straight-line values; exact values in brackets).

**Amplitude $A_\mathrm{dB}(\omega)$ in dB:**

| Type | Cutoff freq. $\frac1T$ | $\omega = 10^{-2}$ | $10^{-1}$ | $10^0$ | $10^1$ | $10^2$ |
|---|---|---|---|---|---|---|
| P | – | $20$ | $20$ | $20$ | $20$ | $20$ |
| I | – | $40$ | $20$ | $0$ | $-20$ | $-40$ |
| PD | $10^0$ | $0$ | $0$ ($0.04$) | $0$ ($3.01$) | $20$ ($20.04$) | $40$ |
| PT$_1$ | $10^1$ | $-20$ | $-20$ | $-20$ ($-20.04$) | $-20$ ($-23.01$) | $-40$ ($-40.04$) |
| PT$_1$ | $10^{-1}$ | $20$ ($19.96$) | $20$ ($16.99$) | $0$ ($-0.04$) | $-20$ | $-40$ |
| $A_\mathrm{dB}(\omega)$ | | $\mathbf{60}$ ($59.96$) | $\mathbf{40}$ ($37.03$) | $\mathbf{0}$ ($2.92$) | $\mathbf{-20}$ ($-22.97$) | $\mathbf{-60}$ ($-60.04$) |

**Phase $\varphi(\omega)$ in degrees:**

| Type | Cutoff freq. $\frac1T$ | $\omega = 10^{-2}$ | $10^{-1}$ | $10^0$ | $10^1$ | $10^2$ |
|---|---|---|---|---|---|---|
| P | – | $0$ | $0$ | $0$ | $0$ | $0$ |
| I | – | $-90$ | $-90$ | $-90$ | $-90$ | $-90$ |
| PD | $10^0$ | $0$ ($0.57$) | $0$ ($5.71$) | $45$ | $90$ ($84.29$) | $90$ ($89.43$) |
| PT$_1$ | $10^1$ | $0$ ($-0.06$) | $0$ ($-0.57$) | $0$ ($-5.71$) | $-45$ | $-90$ ($-84.29$) |
| PT$_1$ | $10^{-1}$ | $0$ ($-5.71$) | $-45$ | $-90$ ($-84.29$) | $-90$ ($-89.43$) | $-90$ ($-89.94$) |
| $\varphi(\omega)$ | | $\mathbf{-90}$ ($-95.19$) | $\mathbf{-135}$ ($-129.86$) | $\mathbf{-135}$ ($-135.00$) | $\mathbf{-135}$ ($-140.14$) | $\mathbf{-180}$ ($-174.81$) |

**Step 4 — Read the sketch from the table.**

Amplitude — join the points $60, 40, 0, -20, -60$ dB with straight lines. The slope changes exactly at the corners:

| range | elements with a slope | total slope |
|---|---|---|
| $\omega < 0.1$ | I | $-20$ dB/dec ($60\to40$) |
| $0.1 < \omega < 1$ | I, PT$_1$(0.1) | $-40$ dB/dec ($40\to0$) |
| $1 < \omega < 10$ | I, PT$_1$(0.1), PD | $-20$ dB/dec ($0\to-20$) |
| $\omega > 10$ | I, PT$_1$(0.1), PD, PT$_1$(10) | $-40$ dB/dec ($-20\to-60$) |

Consistency check at the ends: for $\omega\to0$ only the integrator matters, $G\approx\frac{10}{s}$ ($G(s)\approx\frac{10}{s\cdot10\cdot0.1}$), giving $20\log_{10}\frac{10}{0.01} = 60$ dB at $\omega = 0.01$ ✓. For $\omega\to\infty$, $G\approx\frac{10s}{s^3} = \frac{10}{s^2}$, giving $20\log_{10}\frac{10}{10^4} = -60$ dB at $\omega = 100$ ✓ (and the phase of $\frac{1}{s^2}$ is $-180^\circ$ ✓).

Phase — starts at $-90^\circ$ (integrator), drops to about $-135^\circ$ around $\omega = 0.1\dots10$ where the PD lead ($+$) and the two PT$_1$ lags ($-$) partly cancel, and tends to $-180^\circ$ at high frequency (three poles, one zero: $-3\cdot90^\circ + 90^\circ$). The exact phase wiggles around the flat straight-line part (between $-147^\circ$ and $-123^\circ$), because the straight lines are only approximations ($\le5.7^\circ$ error per element).

![Task 4: the five elements and their straight-line approximations](python/figures/task4_elements.png)

![Task 4: Bode diagram of the series connection, exact and approximated](python/figures/task4_bode.png)

---

## Summary of results

- **Task 1(a):** P: $G = K$, $A_\mathrm{dB} = 20\log_{10}K$, $\varphi = 0^\circ$. I: $G = \frac1s$, $G(j\omega) = -\frac{j}{\omega}$, $A_\mathrm{dB} = -20\log_{10}\omega$ ($-20$ dB/dec, 0 dB at $\omega = 1$), $\varphi = -90^\circ$. D: $G = s$, $G(j\omega) = j\omega$, $A_\mathrm{dB} = +20\log_{10}\omega$, $\varphi = +90^\circ$.
- **Task 1(b):** $G_D = \frac{1}{G_I}$: the Bode plots are mirror images at 0 dB / $0^\circ$; I passes low frequencies with a lag, D high frequencies with a lead.
- **Task 2(a):** $G(s) = \frac{K}{Ts + 1}$, $A = \frac{K}{\sqrt{1 + \omega^2T^2}}$, $\varphi = -\arctan(\omega T)$.
- **Task 2(b):** $K = T = 1$: $\omega\to0$: $0$ dB, $0^\circ$; $\omega = 1$: $-3$ dB ($A = \frac{1}{\sqrt2}$), $-45^\circ$; $\omega\to\infty$: $-20$ dB/dec, $-90^\circ$. Cutoff $\omega_c = \frac1T$.
- **Task 3(a):** $G(s) = K(Ts + 1)$ (improper, not realisable).
- **Task 3(b):** $A = K\sqrt{1 + \omega^2T^2}$, $\varphi = \arctan(\omega T)$; $K = T = 1$: $0$ dB / $0^\circ$, $+3$ dB / $+45^\circ$ at $\omega = 1$, $+20$ dB/dec / $+90^\circ$.
- **Task 3(c):** PD $= \frac{1}{\mathrm{PT_1}}$: same corner, mirrored curves.
- **Task 4(a):** $G(s) = \frac{10(s + 1)}{s(s + 10)(s + 0.1)} = \frac{10s + 10}{s^3 + \frac{101}{10}s^2 + s}$.
- **Task 4(b):** $G(j\omega) = A e^{j\varphi}$ from the ODE; product of polar forms gives $A = \prod A_i$, $\varphi = \sum\varphi_i$, $A_\mathrm{dB} = \sum A_{\mathrm{dB},i}$.
- **Task 4(c):** straight-line sums at $\omega = 10^{-2},\dots,10^2$: $A_\mathrm{dB} = 60, 40, 0, -20, -60$ dB; $\varphi = -90^\circ, -135^\circ, -135^\circ, -135^\circ, -180^\circ$.
