---
title: "Exercise 7 — Concepts"
subtitle: "Advanced System Theory · Week 07: Frequency Response 1/2"
---

# Exercise 7 — Concepts

**Course:** Advanced System Theory (Paderborn University, Automatic Control Group RAT, Prof. Dr. Erdal Kayacan), winter semester 2026/27
**Lecture:** Week 07 — Frequency response 1/2
**Covers:** everything needed for Exercise 7 — Task 1 (P, I and D element), Task 2 (PT$_1$ element, cutoff frequency), Task 3 (PD element), Task 4 (series connection, adding Bode plots, filling in the table)

This sheet starts with the **intuition** — what happens when a sine wave goes through a system — then builds every tool from the ground up, each as a recipe with a worked example. Complex numbers are revised first, because everything in this lecture is a complex number evaluated at $s = j\omega$. The full solutions are in [`solutions.md`](solutions.md); the scripts in [`python/`](python/) check every number.

**Notation (as in the lecture slides).** Input $u(t)$, output $y(t)$, transfer function $H(s) = Y(s)/U(s)$; the exercise sheet calls the same object $G(s)$. $j$ is the imaginary unit ($j^2 = -1$). $\omega > 0$ is the angular frequency in rad/s. $A(\omega)$ is the **amplitude response**, $\varphi(\omega)$ the **phase response**, $H(j\omega) = A(\omega)e^{j\varphi(\omega)}$ the **frequency response**, and $A_\mathrm{dB}(\omega) = 20\,\mathrm{dB}\cdot\log_{10}A(\omega)$ the amplitude in decibels. $\angle z$ denotes the angle (argument) of a complex number $z$. In the PT$_1$/PD elements $K$ is the gain and $T$ the time constant; the lecture writes the time constant of a first-order system as $\tau$.

---

## Contents

0. [The big picture: what this lecture is about](#0-the-big-picture-what-this-lecture-is-about)
1. [Complex numbers — the toolkit](#1-complex-numbers--the-toolkit)
2. [The frequency response $H(j\omega)$](#2-the-frequency-response-hjomega)
3. [Gain and phase shift](#3-gain-and-phase-shift)
4. [Decibels and logarithmic axes](#4-decibels-and-logarithmic-axes)
5. [The basic elements: P, I and D](#5-the-basic-elements-p-i-and-d)
6. [The first-order element PT$_1$](#6-the-first-order-element-pt1)
7. [The PD element](#7-the-pd-element)
8. [Series connections: Bode plots add](#8-series-connections-bode-plots-add)
9. [Recipe: sketching a Bode plot by hand](#9-recipe-sketching-a-bode-plot-by-hand)
10. [Software commands](#10-software-commands)
11. [Cheat sheet](#11-cheat-sheet)

---

## 0. The big picture: what this lecture is about

### 0.1 The question (slide 5)

Feed a sine wave into an LTI system. What comes out?

- Does the **amplitude** change? — yes, it is scaled.
- Does the **phase** change? — yes, the output is shifted in time.
- Does the **frequency** change? — **no.** A linear system cannot create new frequencies.

So a stable LTI system turns $\sin(\omega t)$ into $A\sin(\omega t + \varphi)$ (once the transient has died out). Only two numbers change, $A$ and $\varphi$, and both depend on how fast the input oscillates, i.e. on $\omega$.

![RLC circuit driven by sine waves of three frequencies](python/figures/lecture_rlc_sine.png)

*The RLC circuit of slides 6–8 ($R = 2.5\,\Omega$, $L = 1$ H, $C = 1$ F). Slow input: the output follows almost perfectly. Medium: smaller and lagging by a quarter period. Fast: almost nothing gets through, and it is nearly in anti-phase. Same frequency every time.*

### 0.2 The answer in one line (slide 13)

$$
\boxed{H(j\omega) = A(\omega)\,e^{j\varphi(\omega)}}
$$

Take the transfer function from Week 5 and **put $s = j\omega$**. The result is a complex number for each $\omega$:

- its **magnitude** $A(\omega) = \lvert H(j\omega)\rvert$ is the amplitude scaling,
- its **angle** $\varphi(\omega) = \angle H(j\omega)$ is the phase shift.

No differential equation has to be solved.

### 0.3 The picture: the Bode plot (slides 16–21)

Plot $A(\omega)$ and $\varphi(\omega)$ against $\omega$ — that is the **Bode plot**. Two tricks make it powerful:

1. **Logarithmic frequency axis** ($10^{-2}, 10^{-1}, 1, 10, 10^2$, …) shows many decades at once.
2. **Amplitude in decibels**, $A_\mathrm{dB} = 20\log_{10}A$. Logarithms turn products into sums, so for systems in series the **Bode plots simply add**. And the simple building blocks (P, I, D, PT$_1$, PD) become **straight lines** — so a Bode plot can be sketched with a ruler.

### 0.4 The lecture topic by topic, in one line each

| Topic | Intuition | Section |
|---|---|---|
| Complex numbers | magnitude and angle; multiplying multiplies magnitudes and adds angles | 1 |
| Frequency response $H(j\omega)$ | insert $e^{j\omega t}$ into the ODE: the transfer function at $s = j\omega$ | 2 |
| Gain, phase shift | $\lvert Y\rvert = \lvert H\rvert\lvert U\rvert$, $\angle Y = \angle H + \angle U$ | 3 |
| Decibels, log axes | multiplication becomes addition; slopes in dB/decade | 4 |
| P, I, D elements | flat line, $-20$ dB/dec line, $+20$ dB/dec line | 5 |
| First-order (PT$_1$) | flat, then $-20$ dB/dec after the corner $1/T$; $-3$ dB and $-45^\circ$ at the corner | 6 |
| PD element | PT$_1$ upside down | 7 |
| Series connection | add the dB curves, add the phases | 8 |

### 0.5 Which section is needed for which task?

| Exercise task | Needs |
|---|---|
| Sheet introduction ($y = H(j\omega)e^{j\omega t}$) | §2 |
| Task 1 P, I, D element | §1, §2, §4, §5 |
| Task 2 PT$_1$ element, cutoff frequency | §1, §4, §6 |
| Task 3 PD element, comparison with PT$_1$ | §6, §7 |
| Task 4(a) series transfer function | §8 (Week 5: series = product) |
| Task 4(b) proof that dB and phases add | §1.4, §2, §8 |
| Task 4(c) table and Bode sketch | §5–§9 |

---

## 1. Complex numbers — the toolkit

Everything in this lecture is a complex number, so here is everything you need about them.

### 1.1 Two ways to write a complex number

A complex number $z$ is a point in the plane.

- **Cartesian form:** $z = a + jb$, with real part $a$ and imaginary part $b$.
- **Polar form:** $z = r\,e^{j\theta}$, with **magnitude** $r = \lvert z\rvert$ (distance from the origin) and **angle** $\theta = \angle z$ (measured from the positive real axis, counter-clockwise positive).

**Euler's formula** (slide 11) links them:

$$
e^{j\theta} = \cos\theta + j\sin\theta .
$$

So $re^{j\theta} = r\cos\theta + j\,r\sin\theta$. The number $e^{j\omega t}$ is a point on the unit circle that turns with angular speed $\omega$; its real part is $\cos(\omega t)$ and its imaginary part $\sin(\omega t)$.

### 1.2 From Cartesian to polar

$$
\lvert a + jb\rvert = \sqrt{a^2 + b^2},\qquad
\angle(a + jb) = \arctan\frac{b}{a}\quad(\text{if } a > 0).
$$

**Careful with the quadrant.** $\arctan$ only returns angles between $-90^\circ$ and $+90^\circ$. If $a < 0$, add or subtract $180^\circ$. On the axes:

| Number | Where | Magnitude | Angle |
|---|---|---|---|
| $5$ | positive real axis | $5$ | $0^\circ$ |
| $-5$ | negative real axis | $5$ | $\pm180^\circ$ |
| $j\omega$ ($\omega > 0$) | positive imaginary axis | $\omega$ | $+90^\circ = +\frac{\pi}{2}$ |
| $-j\omega$ | negative imaginary axis | $\omega$ | $-90^\circ = -\frac{\pi}{2}$ |

### 1.3 Useful facts

$$
j^2 = -1,\qquad \frac{1}{j} = -j\quad(\text{multiply top and bottom by } j:\ \tfrac{1}{j}\cdot\tfrac{j}{j} = \tfrac{j}{-1}),
$$

$$
\frac{1}{a + jb} = \frac{a - jb}{(a + jb)(a - jb)} = \frac{a - jb}{a^2 + b^2}\qquad(\text{multiply by the conjugate}).
$$

### 1.4 The rule that makes Bode plots work: multiply magnitudes, add angles

$$
r_1e^{j\theta_1}\cdot r_2e^{j\theta_2} = (r_1r_2)\,e^{j(\theta_1 + \theta_2)},\qquad
\frac{r_1e^{j\theta_1}}{r_2e^{j\theta_2}} = \frac{r_1}{r_2}\,e^{j(\theta_1 - \theta_2)} .
$$

So for a fraction: **magnitude = magnitude of top ÷ magnitude of bottom**, **angle = angle of top − angle of bottom**. You never need to multiply out a fraction to find its magnitude or angle.

**Worked example:** $z = \dfrac{1}{1 + j}$.

- Top: $\lvert1\rvert = 1$, $\angle1 = 0^\circ$. Bottom: $\lvert1 + j\rvert = \sqrt2$, $\angle(1 + j) = \arctan1 = 45^\circ$.
- So $\lvert z\rvert = \frac{1}{\sqrt2} \approx 0.707$ and $\angle z = 0^\circ - 45^\circ = -45^\circ$.
- Check with the conjugate: $z = \frac{1 - j}{2} = 0.5 - 0.5j$, magnitude $\sqrt{0.25 + 0.25} = 0.707$ ✓, angle $\arctan(-1) = -45^\circ$ ✓.

---

## 2. The frequency response $H(j\omega)$

### 2.1 Derivation (slides 11–13)

Start from the input–output ODE of Week 5,

$$
a_ny^{(n)}(t) + \dots + a_1\dot y(t) + a_0y(t) = b_qu^{(q)}(t) + \dots + b_1\dot u(t) + b_0u(t) .
$$

**Step 1 — Complex input.** Instead of $\cos(\omega t)$ or $\sin(\omega t)$ use both at once:

$$
u(t) = e^{j\omega t} = \cos(\omega t) + j\sin(\omega t) .
$$

Because the ODE is linear with real coefficients, the real part of the input produces the real part of the output and the imaginary part the imaginary part. Working with $e^{j\omega t}$ handles both in one calculation.

**Step 2 — Guess the output (ansatz).** Same frequency, scaled by $A(\omega)$, shifted by $\varphi(\omega)$:

$$
y(t) = A(\omega)\,e^{j(\omega t + \varphi(\omega))} = A(\omega)e^{j\varphi(\omega)}\,e^{j\omega t} .
$$

**Step 3 — Differentiate.** $\omega$ is a constant, so each time derivative just pulls down a factor $j\omega$:

$$
\frac{\mathrm{d}^i}{\mathrm{d}t^i}e^{j\omega t} = (j\omega)^ie^{j\omega t}
\quad\Rightarrow\quad
y^{(i)}(t) = A(\omega)(j\omega)^ie^{j\varphi(\omega)}e^{j\omega t},\qquad u^{(i)}(t) = (j\omega)^ie^{j\omega t} .
$$

**Step 4 — Insert into the ODE** and divide by $e^{j\omega t}$ (never zero):

$$
A(\omega)e^{j\varphi(\omega)}\big(a_n(j\omega)^n + \dots + a_1(j\omega) + a_0\big) = b_q(j\omega)^q + \dots + b_1(j\omega) + b_0 .
$$

**Step 5 — Solve:**

$$
A(\omega)e^{j\varphi(\omega)} = \frac{b_q(j\omega)^q + \dots + b_1(j\omega) + b_0}{a_n(j\omega)^n + \dots + a_1(j\omega) + a_0} = H(j\omega) .
$$

The right-hand side is exactly the transfer function $H(s) = \frac{b_qs^q + \dots + b_0}{a_ns^n + \dots + a_0}$ with $s$ replaced by $j\omega$. That is the main result:

$$
\boxed{A(\omega) = \lvert H(j\omega)\rvert,\qquad \varphi(\omega) = \angle H(j\omega),\qquad y(t) = H(j\omega)\,e^{j\omega t}}
$$

This is precisely the formula in the introduction of the exercise sheet.

### 2.2 What it means for a real sine input

Taking imaginary parts of $u = e^{j\omega t}$ and $y = A e^{j(\omega t + \varphi)}$:

$$
u(t) = \sin(\omega t)\quad\longrightarrow\quad y(t) = A(\omega)\sin\big(\omega t + \varphi(\omega)\big) .
$$

(The same holds for $\cos$.) For a **stable** system this is the **steady state** — the natural response from the initial conditions dies out, which is what you see at the start of each plot in §0.1. For an unstable system the transient grows and the frequency response cannot be observed (it can still be computed and plotted, as for the I element in §5).

### 2.3 Recipe

1. Get $H(s)$ (Week 5: from the ODE with zero initial conditions, $\frac{\mathrm{d}}{\mathrm{d}t}\to s$).
2. Substitute $s = j\omega$.
3. Compute magnitude and angle with §1.4: magnitude of top ÷ magnitude of bottom, angle of top − angle of bottom.

### 2.4 Worked example: the RLC circuit (slides 6, 13)

$H(s) = \frac{1}{s^2LC + sRC + 1}$. With $s = j\omega$ and $(j\omega)^2 = -\omega^2$:

$$
H(j\omega) = \frac{1}{(1 - \omega^2LC) + j\,\omega RC},
$$

$$
A(\omega) = \frac{1}{\sqrt{(1 - \omega^2LC)^2 + (\omega RC)^2}},\qquad
\varphi(\omega) = -\angle\big((1 - \omega^2LC) + j\omega RC\big) .
$$

For $R = 2.5\,\Omega$, $L = C = 1$:

| $\omega$ | denominator | $A(\omega)$ | $\varphi(\omega)$ |
|---|---|---|---|
| $0.1$ | $0.99 + 0.25j$ | $0.979$ | $-\arctan\frac{0.25}{0.99} = -14.2^\circ$ |
| $1$ | $0 + 2.5j$ | $0.4$ | $-90^\circ$ |
| $10$ | $-99 + 25j$ (2nd quadrant!) | $0.0098$ | $-(180^\circ - 14.2^\circ) = -165.8^\circ$ |

These are the numbers in the three plots of §0.1, confirmed by simulation in [`python/lecture_examples.py`](python/lecture_examples.py). Note the quadrant correction at $\omega = 10$ (§1.2).

---

## 3. Gain and phase shift

For a general input with spectrum $U(j\omega)$ the output spectrum is $Y(j\omega) = H(j\omega)U(j\omega)$. By §1.4 (slide 14):

$$
\lvert Y(j\omega)\rvert = \lvert H(j\omega)\rvert\cdot\lvert U(j\omega)\rvert,\qquad
\angle Y(j\omega) = \angle H(j\omega) + \angle U(j\omega) .
$$

- $\lvert H(j\omega)\rvert$ is the **gain** of the system at frequency $\omega$: it multiplies the input amplitude.
- $\angle H(j\omega)$ is the **phase shift**: it is added to the input phase. Negative phase = the output **lags** behind the input.

---

## 4. Decibels and logarithmic axes

### 4.1 Why logarithms (slide 17)

Magnitudes **multiply** in series ($\lvert H_1H_2\rvert = \lvert H_1\rvert\lvert H_2\rvert$), phases **add**. Taking the logarithm turns the multiplication into an addition too:

$$
\log\lvert Y\rvert = \log\lvert H\rvert + \log\lvert U\rvert .
$$

Then both curves of a Bode plot can be built by **adding** simple curves.

### 4.2 Decibels (slides 18, 22)

$$
\boxed{A_\mathrm{dB}(\omega) = 20\,\mathrm{dB}\cdot\log_{10}A(\omega)}
$$

| $A$ | $A_\mathrm{dB}$ | how to remember |
|---|---|---|
| $100$ | $+40$ dB | each factor 10 is $+20$ dB |
| $10$ | $+20$ dB | |
| $2$ | $\approx+6$ dB | |
| $\sqrt2\approx1.414$ | $\approx+3$ dB | |
| $1$ | $0$ dB | no change |
| $1/\sqrt2\approx0.707$ | $\approx-3$ dB | half the power ($A^2 = \frac12$) |
| $0.1$ | $-20$ dB | |
| $0.01$ | $-40$ dB | |

**Inverse:** $A = 10^{A_\mathrm{dB}/20}$. **Reciprocal flips the sign:** $20\log_{10}\frac{1}{A} = -20\log_{10}A$.

**Units (slides 22–23).** The logarithm needs a pure number. If $H$ has units (e.g. V/A), first normalise, e.g. $\tilde A = A\,\frac{u_N}{y_N}$ with nominal values; software simply drops the units. All transfer functions in Exercise 7 are unit-less.

### 4.3 The logarithmic frequency axis

On a log axis, equal distances mean equal **factors**. One **decade** is a factor 10 in frequency ($0.1\to1\to10\to100$).

A straight line on the Bode amplitude plot has a slope in **dB per decade**. Why are $\omega^{\pm1}$ straight lines? Because

$$
20\log_{10}\omega^{\,k} = k\cdot20\log_{10}\omega ,
$$

which is a straight line in $\log_{10}\omega$ with slope $20k$ dB/decade. So $\omega$ gives $+20$ dB/dec, $\frac1\omega$ gives $-20$ dB/dec, $\frac{1}{\omega^2}$ gives $-40$ dB/dec.

### 4.4 Only positive frequencies (slide 18)

For a real impulse response $h(t)$, $\lvert H(-j\omega)\rvert = \lvert H(j\omega)\rvert$ (even) and $\angle H(-j\omega) = -\angle H(j\omega)$ (odd). Negative frequencies add nothing new, so Bode plots show $\omega > 0$ only.

![Bode plot of the RLC circuit](python/figures/lecture_rlc_bode.png)

*Bode plot of the RLC circuit (slide 21): flat at 0 dB for slow inputs, falling at $-40$ dB/dec for fast inputs; phase from $0^\circ$ to $-180^\circ$. The three points of §2.4 sit on these curves.*

---

## 5. The basic elements: P, I and D

These are the simplest systems, and every rational transfer function is built from them and the first-order elements of §6–§7.

### 5.1 Proportional element (P): $y = Ku$

$$
H(s) = K,\qquad H(j\omega) = K,\qquad A_\mathrm{dB} = 20\log_{10}K\ (\text{horizontal line}),\qquad \varphi = 0^\circ\ (K > 0).
$$

(For $K < 0$ the phase is $\pm180^\circ$.) Every frequency is scaled by the same factor and nothing is delayed.

### 5.2 Integral element (I): $\dot y = u$

Laplace with zero initial conditions: $sY = U$, so

$$
H(s) = \frac1s,\qquad H(j\omega) = \frac{1}{j\omega} = -\frac{j}{\omega},\qquad
A(\omega) = \frac1\omega,\qquad A_\mathrm{dB} = -20\log_{10}\omega,\qquad \varphi = -90^\circ .
$$

**Shape:** a straight line with slope **$-20$ dB/decade**, crossing **0 dB at $\omega = 1$**; phase constant at $-90^\circ$.

**Intuition:** integrating $\sin(\omega t)$ gives $-\frac{1}{\omega}\cos(\omega t) = \frac1\omega\sin(\omega t - 90^\circ)$. Slow oscillations accumulate a lot (large gain), fast ones cancel out before they add up (small gain), and the output always lags a quarter period.

### 5.3 Derivative element (D): $y = \dot u$

$$
H(s) = s,\qquad H(j\omega) = j\omega,\qquad A(\omega) = \omega,\qquad A_\mathrm{dB} = +20\log_{10}\omega,\qquad \varphi = +90^\circ .
$$

**Shape:** slope **$+20$ dB/decade**, through **0 dB at $\omega = 1$**; phase $+90^\circ$.

**Intuition:** $\frac{\mathrm{d}}{\mathrm{d}t}\sin(\omega t) = \omega\cos(\omega t) = \omega\sin(\omega t + 90^\circ)$. Fast changes give big derivatives (large gain, so noise is amplified), and the output leads a quarter period.

### 5.4 Summary and the mirror rule

| Element | $H(s)$ | $A_\mathrm{dB}(\omega)$ | slope | $\varphi$ |
|---|---|---|---|---|
| P | $K$ | $20\log_{10}K$ | $0$ | $0^\circ$ |
| I | $\frac1s$ | $-20\log_{10}\omega$ | $-20$ dB/dec | $-90^\circ$ |
| D | $s$ | $+20\log_{10}\omega$ | $+20$ dB/dec | $+90^\circ$ |

**Mirror rule.** If $H_2 = \frac{1}{H_1}$, then $A_{\mathrm{dB},2} = -A_{\mathrm{dB},1}$ and $\varphi_2 = -\varphi_1$: the Bode plot of the reciprocal is the original **mirrored at the 0 dB and the $0^\circ$ line**. D and I are such a pair; so are PD and PT$_1$ (§7).

---

## 6. The first-order element PT$_1$

### 6.1 Transfer function (slide 24)

The ODE $T\dot y + y = Ku$ (the lecture: $\tau\dot y + y = u$, i.e. $K = 1$, $T = \tau$) gives $TsY + Y = KU$, so

$$
\boxed{H(s) = \frac{K}{Ts + 1}},\qquad H(j\omega) = \frac{K}{1 + j\omega T} .
$$

"PT$_1$" = **P**roportional behaviour with a first-order lag ("**T**", one time constant). It couples a P and an I element: for slow inputs it behaves like the gain $K$, for fast inputs like the integrator $\frac{K}{Ts}$.

### 6.2 Amplitude and phase

By §1.4 (top: $K$, angle $0$; bottom: $1 + j\omega T$, magnitude $\sqrt{1 + \omega^2T^2}$, angle $\arctan\omega T$):

$$
A(\omega) = \frac{K}{\sqrt{1 + \omega^2T^2}},\qquad
A_\mathrm{dB}(\omega) = 20\log_{10}K - 10\log_{10}\big(1 + (\omega T)^2\big),\qquad
\varphi(\omega) = -\arctan(\omega T) .
$$

### 6.3 Three regions (slides 25–26)

| Region | approximation | $A_\mathrm{dB}$ | $\varphi$ |
|---|---|---|---|
| Low, $\omega\ll\frac1T$ | $1 + j\omega T\approx1$ | $20\log_{10}K$ (flat) | $\approx0^\circ$ |
| Corner, $\omega = \frac1T$ | $1 + j\omega T = 1 + j$ | $20\log_{10}K - 3.01$ dB | $-45^\circ$ |
| High, $\omega\gg\frac1T$ | $1 + j\omega T\approx j\omega T$ | $20\log_{10}K - 20\log_{10}(\omega T)$: $-20$ dB/dec | $\approx-90^\circ$ |

The two straight lines (asymptotes) meet exactly at $\omega = \frac1T$, the **corner** (break) frequency. The exact curve lies **3 dB below** the corner of the asymptotes — that is the largest error of the straight-line approximation.

### 6.4 Cutoff frequency (exercise Task 2)

The cutoff (−3 dB) frequency $\omega_c$ is where the output **power** $\sim A^2$ drops to half its maximum, i.e. $A(\omega_c) = \frac{A_\mathrm{max}}{\sqrt2} = \frac{H(0)}{\sqrt2}$. For the PT$_1$ element $A_\mathrm{max} = H(0) = K$:

$$
\frac{K}{\sqrt{1 + \omega_c^2T^2}} = \frac{K}{\sqrt2}
\ \Longleftrightarrow\ 1 + \omega_c^2T^2 = 2
\ \Longleftrightarrow\ \boxed{\omega_c = \frac1T} .
$$

So for the PT$_1$ element **cutoff frequency = corner frequency = $\frac1T$**.

### 6.5 Straight-line phase approximation (slide 26)

$$
\varphi(\omega)\approx\begin{cases}
0 & \omega\le\frac{0.1}{T}\\[2pt]
-45^\circ\big(\log_{10}(\omega T) + 1\big) & \frac{0.1}{T}\le\omega\le\frac{10}{T}\\[2pt]
-90^\circ & \omega\ge\frac{10}{T}
\end{cases}
$$

(slide 26 writes $-\frac{\pi}{4}$ and $-\frac{\pi}{2}$; $\frac\pi4\,\text{rad} = 45^\circ$). In words: the phase falls linearly in $\log\omega$ from $0^\circ$ one decade **below** the corner to $-90^\circ$ one decade **above**, passing $-45^\circ$ exactly at the corner. The largest error is about $5.7^\circ$, at $\frac{0.1}{T}$ and $\frac{10}{T}$ ($\arctan0.1 = 5.71^\circ$).

### 6.6 Reading $K$ and $T$ off any $\frac{1}{s + a}$

Exercise Task 4 writes PT$_1$ elements as $\frac{1}{s + a}$. Bring them into **time-constant form** by factoring out $a$:

$$
\frac{1}{s + a} = \frac{1}{a}\cdot\frac{1}{\frac1as + 1}\quad\Rightarrow\quad K = \frac1a,\quad T = \frac1a,\quad \text{corner at }\omega = a .
$$

**Rule of thumb:** the corner frequency is the number in $(s + a)$, and the low-frequency level is $20\log_{10}\frac1a$ dB. Example: $\frac{1}{s + 10}$ has its corner at $10$ rad/s and sits at $20\log_{10}0.1 = -20$ dB below it.

---

## 7. The PD element

### 7.1 Transfer function

$y = K\big(T\dot u + u\big)$ gives $Y = K(Ts + 1)U$:

$$
\boxed{H(s) = K(Ts + 1)},\qquad H(j\omega) = K(1 + j\omega T),\qquad
A(\omega) = K\sqrt{1 + \omega^2T^2},\qquad \varphi(\omega) = +\arctan(\omega T) .
$$

It couples a P element ($Ku$) and a D element ($KT\dot u$) in parallel.

### 7.2 Shape

For $K = 1$ it is exactly the PT$_1$ element **upside down** (mirror rule of §5.4, since $(Ts + 1) = \frac{1}{1/(Ts + 1)}$):

| Region | $A_\mathrm{dB}$ | $\varphi$ |
|---|---|---|
| $\omega\ll\frac1T$ | $20\log_{10}K$ | $0^\circ$ |
| $\omega = \frac1T$ | $20\log_{10}K + 3.01$ dB | $+45^\circ$ |
| $\omega\gg\frac1T$ | rises at $+20$ dB/dec | $+90^\circ$ |

### 7.3 Why the sheet calls it non-causal

$H(s) = K(Ts + 1)$ has a numerator of higher degree than the denominator (it is **improper**). Its output contains the derivative of the input, and its gain grows without limit at high frequency. Such a system cannot be built exactly: a pure differentiator would need the slope of the input at the present instant, and every real device needs a (tiny) look-ahead or a delay to estimate it. In practice a PD controller is always built as $K\frac{Ts + 1}{T_fs + 1}$ with a small extra time constant $T_f$.

---

## 8. Series connections: Bode plots add

### 8.1 The rule (slide 27)

Series connection = product of transfer functions (Week 5). Writing each factor in polar form (§1.4):

$$
H(j\omega) = H_1(j\omega)H_2(j\omega) = A_1e^{j\varphi_1}\cdot A_2e^{j\varphi_2} = \underbrace{A_1A_2}_{A(\omega)}\,e^{j(\overbrace{\varphi_1 + \varphi_2}^{\varphi(\omega)})} .
$$

Taking $20\log_{10}$ of the amplitude:

$$
\boxed{A_\mathrm{dB}(\omega) = A_{\mathrm{dB},1}(\omega) + A_{\mathrm{dB},2}(\omega),\qquad \varphi(\omega) = \varphi_1(\omega) + \varphi_2(\omega)}
$$

and the same for any number of factors. **Both Bode curves of a series connection are the sums of the individual curves** — graphically, add them point by point.

### 8.2 Why this is so useful

Any rational $H(s)$ can be factored into the basic elements:

$$
H(s) = \underbrace{K}_{\text{P}}\cdot\underbrace{\frac{1}{s}}_{\text{I}}\cdot\underbrace{(T_1s + 1)}_{\text{PD}}\cdot\underbrace{\frac{1}{T_2s + 1}}_{\text{PT}_1}\cdots
$$

(complex pole pairs need a second-order element — that is Week 8). Each factor is a set of straight lines, so the whole Bode plot is a sum of straight lines.

---

## 9. Recipe: sketching a Bode plot by hand

1. **Factor** numerator and denominator: find the zeros and poles.
2. **Time-constant form:** write every factor $(s + a)$ as $a\big(\frac1as + 1\big)$ and collect all constants into one gain $K$.
3. **List the elements** with their corner frequencies (= $a$ for each $(s + a)$, §6.6).
4. **Amplitude:** start at low frequency. P gives a flat level $20\log_{10}K$; each I gives $-20$ dB/dec (D: $+20$ dB/dec) everywhere. At each corner the slope changes by $-20$ dB/dec (PT$_1$) or $+20$ dB/dec (PD).
5. **Phase:** P gives $0^\circ$, I $-90^\circ$, D $+90^\circ$. Each PT$_1$ adds a ramp $0\to-90^\circ$ from a decade below to a decade above its corner; each PD a ramp $0\to+90^\circ$.
6. **Add** the curves (a table at $\omega = 10^{-2}, 10^{-1}, \dots$ helps — exactly what Task 4(c) asks for).
7. **Correct** at corners if needed: $\mp3$ dB at a PT$_1$/PD corner.

### Worked example: $H(s) = \dfrac{10(s + 1)}{s + 10}$

**Steps 1–3.** Zero at $-1$, pole at $-10$. Time-constant form:

$$
H(s) = \frac{10(s + 1)}{10\,(0.1s + 1)} = \underbrace{1}_{K}\cdot\underbrace{(s + 1)}_{\text{PD, corner }1}\cdot\underbrace{\frac{1}{0.1s + 1}}_{\text{PT}_1,\text{ corner }10} .
$$

**Step 4 — amplitude.** $K = 1$: start at $0$ dB. At $\omega = 1$ the PD starts rising at $+20$ dB/dec; at $\omega = 10$ the PT$_1$ adds $-20$ dB/dec, so the total becomes flat again at $+20$ dB.

**Step 5 — phase.** PD: $0^\circ$ at $0.1$, $+45^\circ$ at $1$, $+90^\circ$ at $10$. PT$_1$: $0^\circ$ at $1$, $-45^\circ$ at $10$, $-90^\circ$ at $100$.

**Step 6 — table.**

| $\omega$ | $0.1$ | $1$ | $10$ | $100$ |
|---|---|---|---|---|
| $A_\mathrm{dB}$ PD | $0$ | $0$ | $20$ | $40$ |
| $A_\mathrm{dB}$ PT$_1$ | $0$ | $0$ | $0$ | $-20$ |
| **sum** (exact) | **0** ($0.04$) | **0** ($2.97$) | **20** ($17.03$) | **20** ($19.96$) |
| $\varphi$ PD | $0^\circ$ | $45^\circ$ | $90^\circ$ | $90^\circ$ |
| $\varphi$ PT$_1$ | $0^\circ$ | $0^\circ$ | $-45^\circ$ | $-90^\circ$ |
| **sum** (exact) | **0°** ($5.1^\circ$) | **45°** ($39.3^\circ$) | **45°** ($39.3^\circ$) | **0°** ($5.1^\circ$) |

The system lifts high frequencies by 20 dB and adds positive phase in between (largest: $54.9^\circ$ at $\omega = \sqrt{10}$). Values checked in [`python/lecture_examples.py`](python/lecture_examples.py).

---

## 10. Software commands

Slide 29 lists the MATLAB commands (`bode(sys)`, `bode(sys, w)`, `[mag, phase, wout] = bode(sys)`, `logspace(a, b, n)`, `semilogx`, `loglog`). The Python equivalent used in [`python/`](python/):

```python
import numpy as np
from scipy import signal

num, den = [10, 10], [1, 10.1, 1, 0]          # coefficients of G(s), Task 4
w = np.logspace(-2, 2, 500)                   # 10^-2 ... 10^2 rad/s
w, mag_db, phase_deg = signal.bode((num, den), w)

# or directly from the definition:
H = np.polyval(num, 1j * w) / np.polyval(den, 1j * w)
mag_db, phase_deg = 20 * np.log10(abs(H)), np.angle(H, deg=True)
```

Note that `bode` returns the magnitude in **absolute units** in MATLAB but **already in dB** in SciPy.

---

## 11. Cheat sheet

**Frequency response:** $H(j\omega) = H(s)\big\rvert_{s = j\omega} = A(\omega)e^{j\varphi(\omega)}$; $\sin(\omega t)\to A\sin(\omega t + \varphi)$ in steady state (stable system); the frequency never changes.

**Complex numbers:** $\lvert a + jb\rvert = \sqrt{a^2 + b^2}$, $\angle(a + jb) = \arctan\frac ba$ (check the quadrant). Fraction: magnitude top ÷ bottom, angle top − bottom. $\frac1j = -j$.

**Decibels:** $A_\mathrm{dB} = 20\log_{10}A$; ×10 = +20 dB, ×$\sqrt2$ = +3 dB, ×1 = 0 dB; reciprocal = minus sign.

**Elements** ($K > 0$):

| | $H(s)$ | $A_\mathrm{dB}$ | $\varphi$ |
|---|---|---|---|
| P | $K$ | $20\log_{10}K$ | $0^\circ$ |
| I | $\frac1s$ | $-20$ dB/dec, 0 dB at $\omega = 1$ | $-90^\circ$ |
| D | $s$ | $+20$ dB/dec, 0 dB at $\omega = 1$ | $+90^\circ$ |
| PT$_1$ | $\frac{K}{Ts + 1}$ | flat, then $-20$ dB/dec from $\frac1T$; $-3$ dB at $\frac1T$ | $0\to-90^\circ$, $-45^\circ$ at $\frac1T$ |
| PD | $K(Ts + 1)$ | flat, then $+20$ dB/dec from $\frac1T$; $+3$ dB at $\frac1T$ | $0\to+90^\circ$, $+45^\circ$ at $\frac1T$ |

**Cutoff frequency:** $A(\omega_c) = \frac{A_\mathrm{max}}{\sqrt2}$ ($-3$ dB, half power); PT$_1$: $\omega_c = \frac1T$.

**Time-constant form:** $\frac{1}{s + a} = \frac1a\cdot\frac{1}{\frac1as + 1}$: corner at $\omega = a$, level $20\log_{10}\frac1a$ dB.

**Series:** $A_\mathrm{dB} = \sum_iA_{\mathrm{dB},i}$, $\varphi = \sum_i\varphi_i$. **Reciprocal:** mirror at 0 dB / $0^\circ$.
