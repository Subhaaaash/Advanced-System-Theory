---
title: "Exercise 6 — Concepts"
subtitle: "Advanced System Theory · Week 06: z-Transform"
---

# Exercise 6 — Concepts

**Course:** Advanced System Theory (Paderborn University, Automatic Control Group RAT, Prof. Dr. Erdal Kayacan), winter semester 2026/27
**Lecture:** Week 06 — z-transform (complex frequency domain)
**Covers:** everything needed for Exercise 6 — Task 1 (block diagrams, transfer functions, initial value problem with a step input), Task 2 (forward Euler vs. bilinear transform vs. exact pole mapping), Task 3 (transfer function, poles, zeros and impulse response from difference equations, and back)

This sheet starts with the **intuition** — what the z-transform is for and how it mirrors the Laplace transform of Week 5 — then builds every tool from the ground up, each as a recipe with a worked example. The full solutions are in [`solutions.md`](solutions.md); the scripts in [`python/`](python/) check every number.

**Notation (as in the lecture slides).** Discrete time $k\in\mathbb{Z}$ with square brackets, $x[k]$, $u[k]$, $y[k]$; their z-transforms in upper case, $X(z)$, $U(z)$, $Y(z)$, with $X(z) = \mathcal{Z}\{x[k]\}$ and $x[k] = \mathcal{Z}^{-1}\{X(z)\}$. $\delta[k]$ is the unit impulse, $\sigma[k]$ the unit step, $T_s$ the sampling interval. The lecture calls the transfer function $H(z)$; the exercise sheet uses $G(z)$ and $H(z)$ — same object. Exercise Task 3 writes the time index as $n$ and the **input** as $x[n]$; in that task $x$ is the input signal, not a state.

---

## Contents

0. [The big picture: what this lecture is about](#0-the-big-picture-what-this-lecture-is-about)
1. [The z-transform](#1-the-z-transform)
2. [Transform pairs](#2-transform-pairs)
3. [Properties — the rules that make it useful](#3-properties--the-rules-that-make-it-useful)
4. [Inverse z-transform by partial fractions](#4-inverse-z-transform-by-partial-fractions)
5. [Transfer function from a difference equation](#5-transfer-function-from-a-difference-equation)
6. [Block diagrams in discrete time](#6-block-diagrams-in-discrete-time)
7. [Solving initial value problems](#7-solving-initial-value-problems)
8. [Initial and final value theorems](#8-initial-and-final-value-theorems)
9. [Poles in the z-plane: modes and stability](#9-poles-in-the-z-plane-modes-and-stability)
10. [From the s-plane to the z-plane: exact mapping, forward Euler, bilinear transform](#10-from-the-s-plane-to-the-z-plane-exact-mapping-forward-euler-bilinear-transform)
11. [Cheat sheet](#11-cheat-sheet)

---

## 0. The big picture: what this lecture is about

### 0.1 The problem

Week 4 gave us discrete-time systems — difference equations and $\boldsymbol{x}[k+1] = \boldsymbol{A}\boldsymbol{x}[k] + \boldsymbol{B}\boldsymbol{u}[k]$ — and we computed their responses by iterating or with sums like $\sum_j\boldsymbol{C}\boldsymbol{A}^{(k-1)-j}\boldsymbol{B}u[j]$. That works, but it is laborious, and connecting several systems (series, parallel, feedback) means merging difference equations by hand (slide 5).

### 0.2 The idea: Week 5 again, with $z$ instead of $s$

The Laplace transform turned **derivatives into multiplication by $s$**. The z-transform does the same for the discrete-time operation, the **one-step delay**:

$$
x[k - 1]\ \longleftrightarrow\ z^{-1}X(z)\ \ (\text{zero initial conditions}),\qquad
\text{convolution } *\ \longleftrightarrow\ \text{ordinary product}.
$$

So a **difference equation becomes an algebraic equation**:

$$
\underbrace{\text{difference equation in } k}_{\text{hard}}\ \xrightarrow{\ \mathcal{Z}\ }\ \underbrace{\text{algebraic equation in } z}_{\text{easy}}\ \xrightarrow{\ \text{solve for } Y(z)\ }\ \underbrace{Y(z)}_{\text{partial fractions}}\ \xrightarrow{\ \mathcal{Z}^{-1}\ \text{(table)}\ }\ y[k]
$$

**The one sentence to remember: $z^{-1}$ means "one step ago".** A block labelled $z^{-1}$ in a diagram is a memory cell that outputs what went in during the previous step.

### 0.3 The transfer function — again the system's fingerprint

With zero initial conditions every discrete-time LTI system satisfies (slide 10)

$$
\boxed{Y(z) = H(z)\,U(z)}
$$

$H(z)$ is the z-transform of the impulse response $h[k]$ from Week 4: the convolution $y = h * u$ has become a product.

### 0.4 Laplace vs. z — the dictionary

| | Continuous time (Week 5) | Discrete time (Week 6) |
|---|---|---|
| Signal | $x(t)$, $t\ge0$ | $x[k]$, $k\ge0$ |
| Transform | $\int_0^\infty x(t)e^{-st}\,\mathrm{d}t$ | $\sum_{k=0}^\infty x[k]z^{-k}$ |
| Basic operation | $\dot x\to sX - x(0)$ | $x[k - 1]\to z^{-1}X + x[-1]$ |
| Building block | integrator $\frac1s$ | delay $z^{-1}$ |
| Exponential signal | $e^{-\alpha t}\to\frac{1}{s + \alpha}$ | $\alpha^k\to\frac{1}{1 - \alpha z^{-1}} = \frac{z}{z - \alpha}$ |
| Step | $\frac1s$ | $\frac{1}{1 - z^{-1}} = \frac{z}{z - 1}$ |
| Stability region for poles | open left half-plane | inside the unit circle $\lvert z\rvert < 1$ |
| Final value theorem | $\lim_{s\to0}sX(s)$ | $\lim_{z\to1}(z - 1)X(z)$ |
| Link | | $z = e^{sT_s}$ (§10) |

### 0.5 The lecture topic by topic, in one line each

| Topic | Intuition | Section |
|---|---|---|
| z-transform $X(z)$ | a power series in $z^{-1}$ whose coefficients are the samples | 1 |
| Region of convergence | the series only converges outside a circle | 1.3 |
| Transform pairs | the dictionary between $k$ and $z$; almost everything is a geometric series | 2 |
| Delay rule | $x[k-1]\to z^{-1}X + x[-1]$: delays become multiplication, initial conditions appear automatically | 3 |
| Partial fractions | split $Y(z)$ into simple pieces that are each in the table | 4 |
| Transfer function, poles, zeros | from a difference equation by "replace each delay by $z^{-1}$" | 5 |
| Block diagrams | series ⇒ multiply, parallel ⇒ add, feedback ⇒ $\frac{F}{1 - FG}$, delay ⇒ $z^{-1}$ | 6 |
| Initial value problems | natural + forced response in one calculation | 7 |
| IVT / FVT | read $x[0]$ and $x[\infty]$ without transforming back | 8 |
| $z = e^{sT_s}$, bilinear transform | how continuous poles move into the z-plane, exactly or approximately | 10 |

### 0.6 Which section is needed for which task?

| Exercise task | Needs |
|---|---|
| Task 1(a) modulator + two systems in parallel | §3 (scaling rule), §6.1–6.3 (parallel connection, time-varying blocks) |
| Task 1(b) transfer function of a block diagram | §2 (pairs), §6.1 (series, parallel) |
| Task 1(c) block diagram with initial conditions | §3.3 (delay with initial conditions), §4.2 (complex poles), §6.4 (reading delay chains), §7 |
| Task 2 forward Euler vs. bilinear vs. exact | §9 (unit circle), §10 |
| Task 3(a), (b) $G(z)$, poles, zeros, impulse response | §4, §5 |
| Task 3(c) back from $G(z)$ to the difference equation | §5.4 |

---

## 1. The z-transform

### 1.1 Definition 1.1 (slide 6)

The unilateral (one-sided) z-transform of a discrete-time signal $x[k]$ is

$$
X(z) = \mathcal{Z}\{x[k]\} = \sum_{k=0}^{\infty}x[k]\,z^{-k} = x[0] + x[1]z^{-1} + x[2]z^{-2} + \cdots,\qquad z = re^{j\varphi}\in\mathbb{C}.
$$

The inverse transform is a contour integral, $x[k] = \frac{1}{2\pi j}\oint_cX(z)z^{k-1}\,\mathrm{d}z$ — **you will never evaluate it**; tables and partial fractions do the job (§4).

- "Unilateral" = only $k\ge0$ counts. Values before $0$ (like $y[-1]$) are ignored by the sum, which is exactly why they reappear in the delay rule (§3.3).
- Read the definition as a **bookkeeping device**: the coefficient of $z^{-k}$ *is* the sample $x[k]$. Example: $X(z) = 3 + 5z^{-1} - z^{-3}$ means $x[0] = 3$, $x[1] = 5$, $x[2] = 0$, $x[3] = -1$.

### 1.2 The one formula you need: the geometric series

$$
\sum_{k=0}^{\infty}q^k = 1 + q + q^2 + \cdots = \frac{1}{1 - q}\qquad\text{if } \lvert q\rvert < 1 .
$$

*Why:* call the sum $S$. Then $qS = q + q^2 + \cdots = S - 1$, so $S(1 - q) = 1$. Almost every entry of the transform table is this formula with a suitable $q$.

### 1.3 Region of convergence (slide 7)

For $x[k] = \big(\tfrac12\big)^k$, $k\ge0$:

$$
X(z) = \sum_{k=0}^\infty\Big(\frac12\Big)^kz^{-k} = \sum_{k=0}^\infty\Big(\frac{0.5}{z}\Big)^k = \frac{1}{1 - 0.5z^{-1}}\qquad\text{only if } \lvert0.5z^{-1}\rvert < 1\ \Leftrightarrow\ \lvert z\rvert > 0.5 .
$$

The **region of convergence (ROC)** of a causal signal is always the **outside of a circle** through the largest pole (slide 10). For the exercises you can mostly ignore it; it matters for the final value theorem (§8) and, later in the course, for stability.

---

## 2. Transform pairs

### 2.1 The lecture table (slide 8)

| $x[k]$ (for $k\ge0$) | $X(z)$ | same, in powers of $z$ | ROC |
|---|---|---|---|
| $\delta[k]$ | $1$ | $1$ | all $z$ |
| $\sigma[k]$ | $\dfrac{1}{1 - z^{-1}}$ | $\dfrac{z}{z - 1}$ | $\lvert z\rvert > 1$ |
| $\alpha^k\sigma[k]$ | $\dfrac{1}{1 - \alpha z^{-1}}$ | $\dfrac{z}{z - \alpha}$ | $\lvert z\rvert > \lvert\alpha\rvert$ |
| $\cos(\varepsilon_0k)\sigma[k]$ | $\dfrac{1 - \cos(\varepsilon_0)z^{-1}}{1 - 2\cos(\varepsilon_0)z^{-1} + z^{-2}}$ | | $\lvert z\rvert > 1$ |
| $\sin(\varepsilon_0k)\sigma[k]$ | $\dfrac{\sin(\varepsilon_0)z^{-1}}{1 - 2\cos(\varepsilon_0)z^{-1} + z^{-2}}$ | | $\lvert z\rvert > 1$ |
| $a^k\cos(\varepsilon_0k)\sigma[k]$ | $\dfrac{1 - a\cos(\varepsilon_0)z^{-1}}{1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}}$ | | $\lvert z\rvert > a$ |
| $a^k\sin(\varepsilon_0k)\sigma[k]$ | $\dfrac{a\sin(\varepsilon_0)z^{-1}}{1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}}$ | | $\lvert z\rvert > a$ |

**Derivations (so you never have to memorise them blindly):**

- $\delta[k]$: only $x[0] = 1$ is nonzero, so $X(z) = 1\cdot z^0 = 1$.
- $\alpha^k$: geometric series with $q = \alpha z^{-1}$ (§1.2). $\sigma[k]$ is the special case $\alpha = 1$.
- $a^k\cos(\varepsilon_0k)$: write $\cos(\varepsilon_0k) = \frac12\big(e^{j\varepsilon_0k} + e^{-j\varepsilon_0k}\big)$ (Euler, as in Week 3). Each half is a geometric sequence with $\alpha = ae^{\pm j\varepsilon_0}$, so
  $$
  X(z) = \frac12\Big[\frac{1}{1 - ae^{j\varepsilon_0}z^{-1}} + \frac{1}{1 - ae^{-j\varepsilon_0}z^{-1}}\Big] = \frac{1 - a\cos(\varepsilon_0)z^{-1}}{1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}},
  $$
  using $(1 - pz^{-1})(1 - \bar pz^{-1}) = 1 - 2\operatorname{Re}(p)z^{-1} + \lvert p\rvert^2z^{-2}$. The sine pair is the same with $\sin = \frac{1}{2j}(\cdots - \cdots)$.

**Key fact:** the denominator $1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}$ has the complex pole pair $z = ae^{\pm j\varepsilon_0}$. **The radius $a$ is the decay per step, the angle $\varepsilon_0$ is the rotation per step** (Week 4, §4.3).

### 2.2 Additional pairs needed for the exercise

| $x[k]$ | $X(z)$ | where needed |
|---|---|---|
| $\delta[k - m]$ | $z^{-m}$ | FIR parts, Task 1(b), slide 13 |
| $x[k - m]\sigma[k - m]$ (delayed, switched on at $m$) | $z^{-m}X(z)$ | Task 3(b) impulse response |
| $k\,\alpha^k\sigma[k]$ | $\dfrac{\alpha z^{-1}}{(1 - \alpha z^{-1})^2}$ | repeated poles (from the $kx[k]$ rule of slide 9) |

### 2.3 Reading the table backwards — what to look for

| Factor in the denominator of $Y(z)$ (in $z^{-1}$) | Pole | Term in $y[k]$ |
|---|---|---|
| $1 - z^{-1}$ | $z = 1$ | constant |
| $1 - \alpha z^{-1}$ | $z = \alpha$ | $\alpha^k$ |
| $(1 - \alpha z^{-1})^2$ | double pole $\alpha$ | $\alpha^k$ and $k\alpha^k$ |
| $1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}$ | $ae^{\pm j\varepsilon_0}$ | $a^k\cos(\varepsilon_0k)$ and $a^k\sin(\varepsilon_0k)$ |
| $z^{-m}$ in the numerator | — | everything delayed by $m$ steps |

---

## 3. Properties — the rules that make it useful

### 3.1 The lecture table (slide 9)

| Property | Time domain | z-domain |
|---|---|---|
| Linearity | $ax[k] + by[k]$ | $aX(z) + bY(z)$ |
| Convolution (causal $x$, $y$) | $x[k] * y[k]$ | $X(z)Y(z)$ |
| **Time delay** | $x[k - 1]$ | $z^{-1}X(z) + x[-1]$ |
| Time advance | $x[k + 1]$ | $zX(z) - zx[0]$ |
| **z-domain scaling** | $a^kx[k]$ | $X(a^{-1}z)$ |
| Conjugation | $x^\ast[k]$ | $X^\ast(z^\ast)$ |
| Time-domain difference | $x[k] - x[k - 1]$ | $(1 - z^{-1})X(z) - x[-1]$ |
| z-domain differentiation | $kx[k]$ | $-z\frac{\mathrm{d}}{\mathrm{d}z}X(z)$ |
| Accumulation | $\sum_{n=0}^kx[n]$ | $\frac{1}{1 - z^{-1}}X(z)$ |

"Most operations change the ROC!" — e.g. scaling by $a^k$ stretches the circle by $\lvert a\rvert$.

### 3.2 Why convolution becomes a product

$y[k] = \sum_{j=0}^{k}h[k - j]u[j]$ (Week 4). Insert into the definition and swap the sums; each pair $(h[m], u[j])$ contributes $h[m]u[j]z^{-(m + j)} = \big(h[m]z^{-m}\big)\big(u[j]z^{-j}\big)$, which is exactly the product of the two power series. So $Y(z) = H(z)U(z)$. **This is the reason transfer functions exist.**

### 3.3 The delay rule — including initial conditions (needed for Task 1c)

**One step.** With $m = k - 1$:

$$
\mathcal{Z}\{x[k - 1]\} = \sum_{k=0}^\infty x[k - 1]z^{-k} = \underbrace{x[-1]}_{k = 0} + \sum_{m=0}^{\infty}x[m]z^{-(m + 1)} = z^{-1}X(z) + x[-1].
$$

The term $x[-1]$ appears because the delayed signal at $k = 0$ shows a value from *before* time $0$, which the sum $X(z)$ does not contain.

**Two steps** — apply the rule twice (treat $w[k] = x[k - 1]$, whose "previous value" is $w[-1] = x[-2]$):

$$
\boxed{\mathcal{Z}\{x[k - 2]\} = z^{-1}\big(z^{-1}X(z) + x[-1]\big) + x[-2] = z^{-2}X(z) + z^{-1}x[-1] + x[-2]}
$$

**With zero initial conditions** ($x[-1] = x[-2] = \cdots = 0$, e.g. a causal input that starts at $k = 0$) the rule is simply $x[k - m]\to z^{-m}X(z)$ (slide 11).

### 3.4 The scaling rule — multiplying by $(-1)^k$ (needed for Task 1a)

$$
\mathcal{Z}\{a^kx[k]\} = \sum_k x[k]\,a^kz^{-k} = \sum_k x[k]\,(a^{-1}z)^{-k} = X(a^{-1}z).
$$

For $a = -1$: $\mathcal{Z}\{(-1)^ku[k]\} = U(-z)$. Multiplying by $(-1)^k$ flips the sign of every odd sample, which in the z-domain flips the sign of $z$.

---

## 4. Inverse z-transform by partial fractions

### 4.1 The recipe

1. Write $Y(z)$ as a ratio of polynomials **in $z^{-1}$** (the form of the table).
2. If the numerator degree (in $z^{-1}$) is **not smaller** than the denominator degree, first split off constants and powers $z^{-m}$ (they give $\delta[k - m]$) — §4.4.
3. Factor the denominator into $(1 - p_iz^{-1})$ factors (real poles) and quadratic factors (complex pairs).
4. Partial fractions, then read each piece off the table.
5. **Check** the first two or three samples by iterating the difference equation. This always works and catches every sign error.

### 4.2 Distinct real poles — the cover-up method

$$
Y(z) = \frac{N(z^{-1})}{(1 - p_1z^{-1})(1 - p_2z^{-1})} = \frac{A_1}{1 - p_1z^{-1}} + \frac{A_2}{1 - p_2z^{-1}}\ \Longrightarrow\ y[k] = \big(A_1p_1^k + A_2p_2^k\big)\sigma[k].
$$

**Cover-up:** $A_1 = \big[(1 - p_1z^{-1})Y(z)\big]_{z^{-1} = 1/p_1}$, i.e. cover the factor $(1 - p_1z^{-1})$ and insert $z^{-1} = 1/p_1$ everywhere else.

*Equivalent alternative (often less error-prone):* expand $\frac{Y(z)}{z}$ in the usual way into $\frac{A_i}{z - p_i}$ and multiply back by $z$: $\frac{A_iz}{z - p_i} = \frac{A_i}{1 - p_iz^{-1}}\to A_ip_i^k$.

*Example:* $Y = \frac{1}{(1 - 0.5z^{-1})(1 + 0.5z^{-1})}$. $A_1 = \frac{1}{1 + 0.5\cdot2} = \frac12$ ($z^{-1} = 2$), $A_2 = \frac{1}{1 - 0.5\cdot(-2)} = \frac12$ ($z^{-1} = -2$). So $y[k] = \frac12(0.5)^k + \frac12(-0.5)^k$: $y[0] = 1$, $y[1] = 0$, $y[2] = 0.25$ ✓ (iterate $y[k] = 0.25y[k - 2] + \delta[k]$).

### 4.3 Complex pole pairs — match the table (needed for Task 1c)

Keep the quadratic factor $1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}$ together and write the numerator as a combination of the two table numerators:

$$
\frac{P + Qz^{-1}}{1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}}
= c_1\frac{1 - a\cos(\varepsilon_0)z^{-1}}{(\cdots)} + c_2\frac{a\sin(\varepsilon_0)z^{-1}}{(\cdots)}
\ \Longrightarrow\ c_1 = P,\quad c_2 = \frac{Q + Pa\cos\varepsilon_0}{a\sin\varepsilon_0},
$$

$$
y[k] = a^k\big(c_1\cos(\varepsilon_0k) + c_2\sin(\varepsilon_0k)\big).
$$

**How to find $a$ and $\varepsilon_0$:** compare the denominator with $1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}$: $a^2$ is the coefficient of $z^{-2}$, and $\cos\varepsilon_0 = -\frac{\text{coefficient of }z^{-1}}{2a}$.

*Example:* $1 + \frac12z^{-1} + \frac14z^{-2}$: $a^2 = \frac14\Rightarrow a = \frac12$; $-2a\cos\varepsilon_0 = \frac12\Rightarrow\cos\varepsilon_0 = -\frac12\Rightarrow\varepsilon_0 = \frac{2\pi}{3}$. Poles $\frac12e^{\pm j2\pi/3} = -\frac14\pm j\frac{\sqrt3}{4}$.

### 4.4 Improper fractions — split off the direct terms (needed for Task 3b)

If numerator and denominator have the **same** degree in $z^{-1}$, divide first:

$$
\frac{1 + 2z^{-1}}{1 - 0.8z^{-1}} = -2.5 + \frac{3.5}{1 - 0.8z^{-1}}\qquad\Big(\text{since } \frac{1 + 2z^{-1}}{1 - 0.8z^{-1}}\Big|_{z^{-1}\to\infty} = \frac{2}{-0.8} = -2.5\Big),
$$

so the inverse is $-2.5\,\delta[k] + 3.5(0.8)^k\sigma[k]$. Alternatively, use linearity and the delay pair directly: $\frac{1}{1 - 0.8z^{-1}} + 2z^{-1}\frac{1}{1 - 0.8z^{-1}}\to(0.8)^k\sigma[k] + 2(0.8)^{k - 1}\sigma[k - 1]$. Both give the same samples.

### 4.5 Repeated poles

$\frac{1}{(1 - \alpha z^{-1})^2}$ produces $(k + 1)\alpha^k$; in general a double pole gives terms $\alpha^k$ and $k\alpha^k$ (§2.2). Same idea as $te^{-\alpha t}$ in Week 5.

---

## 5. Transfer function from a difference equation

### 5.1 Derivation (slide 12)

A linear constant-coefficient difference equation

$$
\sum_{i=0}^{n}a_i\,y[k - i] = \sum_{i=0}^{q}b_i\,u[k - i]
$$

with zero initial conditions transforms term by term ($y[k - i]\to z^{-i}Y$):

$$
\Big(\sum_{i=0}^na_iz^{-i}\Big)Y(z) = \Big(\sum_{i=0}^qb_iz^{-i}\Big)U(z)\qquad\Longrightarrow\qquad
\boxed{H(z) = \frac{Y(z)}{U(z)} = \frac{\sum_{i=0}^qb_iz^{-i}}{\sum_{i=0}^na_iz^{-i}}}
$$

**Recipe: replace every "$[k - i]$" by "$z^{-i}$", collect $Y$ on the left and $U$ on the right, divide.**

### 5.2 Poles and zeros — multiply through by the highest power of $z$

Poles and zeros are defined in $z$, not $z^{-1}$. Multiply numerator and denominator by $z^{\max(n, q)}$:

$$
H(z) = \frac{1 + 2z^{-1}}{1 - 0.4z^{-1} - 0.45z^{-2}}\cdot\frac{z^2}{z^2} = \frac{z^2 + 2z}{z^2 - 0.4z - 0.45} = \frac{z(z + 2)}{(z - 0.9)(z + 0.5)} .
$$

**Watch the hidden zeros at the origin:** the factor $z$ in the numerator is a real zero at $z = 0$. It comes from the numerator having lower degree in $z^{-1}$ than the denominator. (A pole or zero at $z = 0$ is a pure delay or advance: $z^{-1}$ has a pole at $0$.)

### 5.3 Slide examples

- **Moving average / FIR (slide 13):** $y[k] = u[k] + 2u[k - 1] + u[k - 2]\Rightarrow H(z) = 1 + 2z^{-1} + z^{-2}$, $h[k] = \delta[k] + 2\delta[k - 1] + \delta[k - 2]$. The impulse response simply lists the coefficients; it is finite (FIR), and all poles sit at $z = 0$.
- **First-order recursion (slide 14):** $y[k] - ay[k - 1] = u[k]\Rightarrow H(z) = \frac{1}{1 - az^{-1}}$, $h[k] = a^k\sigma[k]$. The output feeds back, so the impulse response is infinitely long (IIR).
- **Pure delay (slide 11):** $y[k] = u[k - 2]\Rightarrow H(z) = z^{-2}$. A delay of $m$ steps is multiplication by $z^{-m}$.

### 5.4 Going backwards: from $H(z)$ to the difference equation (needed for Task 3c)

1. Expand numerator and denominator as polynomials in $z^{-1}$ (if $H$ is given in powers of $z$, divide by the highest power first).
2. Cross-multiply: $\text{den}(z^{-1})\,Y(z) = \text{num}(z^{-1})\,U(z)$.
3. Replace $z^{-i}Y\to y[k - i]$ and $z^{-i}U\to u[k - i]$.

*Example:* $H = \frac{1 + z^{-1}}{1 - 0.5z^{-1}}\Rightarrow Y - 0.5z^{-1}Y = U + z^{-1}U\Rightarrow y[k] - 0.5y[k - 1] = u[k] + u[k - 1]$.

(The exercise sheet says "ODE"; in discrete time this is a **difference equation** — the role the ODE plays in continuous time.)

### 5.5 Impulse response = inverse transform of $H(z)$

Since $\mathcal{Z}\{\delta[k]\} = 1$, the response to an impulse is $Y(z) = H(z)$, so $h[k] = \mathcal{Z}^{-1}\{H(z)\}$. Check: $h[0] = \lim_{z\to\infty}H(z)$ (IVT, §8), and the first samples by iterating the difference equation with $u = \delta$.

---

## 6. Block diagrams in discrete time

### 6.1 The elements

| Element | Symbol | Time domain | z-domain |
|---|---|---|---|
| Delay | box $z^{-1}$ | output $= $ input one step ago | $\cdot\,z^{-1}$ |
| Gain | $\otimes$ with a constant $c$, or a triangle | $c\cdot$input | $\cdot\,c$ |
| Summing junction | $\oplus$ | sum of all inputs (signs as marked) | sum |
| LTI system | box $h[k]$ or $H(z)$ | convolution $h * u$ | $\cdot\,H(z)$ |
| Branch point | dot | the same signal goes to several places | — |

### 6.2 Interconnections (same rules as Week 5)

| Connection | Equations | Overall transfer function |
|---|---|---|
| **Series** $U\to H_1\to H_2\to Y$ | $Y = H_2H_1U$ | $H_1H_2$ |
| **Parallel** (same input, outputs added) | $Y = H_1U + H_2U$ | $H_1 + H_2$ |
| **Feedback** ($Y = F[U + GY]$, positive sign at the junction) | $Y - FGY = FU$ | $\dfrac{F}{1 - FG}$ (with a minus sign at the junction: $\dfrac{F}{1 + FG}$) |

Always derive from the signs at the summing junctions rather than memorising.

### 6.3 Time-varying blocks: multiplying by a sequence (needed for Task 1a)

A multiplier $\otimes$ whose second input is a **known sequence** like $(-1)^k$ is a **modulator**: $v[k] = (-1)^ku[k]$. It is linear but **not time-invariant** (shifting $u$ by one step does not shift $v$ — the signs come out flipped). Consequences:

- It has **no transfer function** — there is no $H(z)$ with $V = H(z)U$. Instead, use the scaling rule: $V(z) = U(-z)$ (§3.4).
- A system that contains a modulator is described by the convolution formula of each LTI part, not by a single $h[k]$.

### 6.4 Reading a diagram with delay chains — recipe (needed for Task 1c)

1. **Name every node** after a delay. If a signal $s$ enters a chain $z^{-1}\to z^{-1}$, the nodes carry $s[k - 1]$ and $s[k - 2]$.
2. For a chain fed **from the output** $y$ (drawn right-to-left), the nodes are $y[k - 1]$, $y[k - 2]$ — that is recursion (feedback, IIR).
3. Write one equation per summing junction: output of the junction = sum of its inputs (with their gains).
4. Combine into one difference equation in $u$ and $y$, then transform (with initial conditions if given, §3.3).

*Example:* $u\to\otimes c\to$ node $v$; a chain $z^{-1}z^{-1}$ on $v$; the junction adds $v[k]$ and $v[k - 1]$. Then $q[k] = c\,u[k] + c\,u[k - 1]$, i.e. $Q(z) = c(1 + z^{-1})U(z)$.

---

## 7. Solving initial value problems

### 7.1 Recipe (slides 15–16)

1. Transform the difference equation **with** the delay rule including $y[-1]$, $y[-2]$, … (§3.3).
2. Insert the input transform (step: $U = \frac{1}{1 - z^{-1}}$).
3. Solve for $Y(z)$. It splits naturally into
   $$
   Y(z) = \underbrace{\frac{\text{terms with } y[-1], y[-2]}{\text{den}(z^{-1})}}_{\text{natural (zero-input) response}} + \underbrace{H(z)U(z)}_{\text{forced (zero-state) response}} .
   $$
4. Partial fractions (§4) and table.
5. **Check $y[0]$, $y[1]$ by iterating** the difference equation from the given initial conditions.

### 7.2 The lecture example (slides 15–16)

$y[k] = u[k] - \gamma y[k - 1]$, $y[-1] = \beta$, $u[k] = \alpha\sigma[k]$.

$$
Y = \frac{\alpha}{1 - z^{-1}} - \gamma\big(z^{-1}Y + \beta\big)\ \Longrightarrow\ Y(z) = \underbrace{\frac{-\gamma\beta}{1 + \gamma z^{-1}}}_{\text{natural}} + \underbrace{\frac{\alpha}{(1 + \gamma z^{-1})(1 - z^{-1})}}_{\text{forced}} .
$$

Cover-up on the forced part: $\frac{\alpha}{(1 + \gamma z^{-1})(1 - z^{-1})} = \frac{\alpha\gamma/(1 + \gamma)}{1 + \gamma z^{-1}} + \frac{\alpha/(1 + \gamma)}{1 - z^{-1}}$. Adding the natural part:

$$
y[k] = \Big[\gamma\Big(\frac{\alpha}{1 + \gamma} - \beta\Big)(-\gamma)^k + \frac{\alpha}{1 + \gamma}\Big]\sigma[k] .
$$

*Check:* $y[0] = \alpha - \gamma\beta$ from the recursion; formula: $\gamma\frac{\alpha}{1 + \gamma} - \gamma\beta + \frac{\alpha}{1 + \gamma} = \alpha - \gamma\beta$ ✓. For $\alpha = 8$, $\beta = 2$, $\gamma = \frac{10}{12}$ the mode $(-\gamma)^k$ alternates in sign and decays to the final value $\frac{\alpha}{1 + \gamma} = \frac{48}{11}\approx4.36$ (slide 16, recreated by `python/lecture_examples.py`):

![Lecture example: discrete initial value problem](python/figures/lecture_ivp.png)

---

## 8. Initial and final value theorems

Assume $x[k]$ is causal; for the FVT additionally that all poles of $(z - 1)X(z)$ lie **strictly inside the unit circle** (slide 17).

$$
\textbf{IVT:}\quad x[0] = \lim_{z\to\infty}X(z),\qquad\qquad
\textbf{FVT:}\quad \lim_{k\to\infty}x[k] = \lim_{z\to1}(z - 1)X(z).
$$

- **IVT:** as $z\to\infty$ every $z^{-k}$ with $k\ge1$ vanishes and only $x[0]$ survives.
- **FVT for a step response:** $Y = H(z)\frac{z}{z - 1}$, so $(z - 1)Y = zH(z)\to H(1)$: **the final value of a step response is $H(1)$** (the "DC gain"; compare $G(0)$ in continuous time — $z = 1$ corresponds to $s = 0$).
- **When the FVT lies:** if $H$ has a pole on or outside the unit circle (other than the step's own pole at $1$), the response has no final value, and $H(1)$ is meaningless.

---

## 9. Poles in the z-plane: modes and stability

Each pole $p$ contributes a mode $p^k$ whose size changes by $\lvert p\rvert$ per step (Week 4, §4.4):

| Pole location | Mode | Behaviour |
|---|---|---|
| $\lvert p\rvert < 1$ | $p^k\to0$ | decays (stable mode) |
| $\lvert p\rvert = 1$ | stays on the unit circle | constant ($p = 1$), alternating ($p = -1$), or sustained oscillation |
| $\lvert p\rvert > 1$ | $\lvert p^k\rvert\to\infty$ | diverges (unstable) |
| $p$ real negative | sign alternates each step | zig-zag |
| $p = ae^{\pm j\varepsilon_0}$ | $a^k\cos(\varepsilon_0k + \varphi)$ | rotates by $\varepsilon_0$ per step, shrinks by $a$ per step |

**The stability boundary in discrete time is the unit circle** (continuous time: the imaginary axis). Precise definitions follow in Weeks 9–10; for Task 2 "inside, on, or outside the unit circle" is all that is asked.

---

## 10. From the s-plane to the z-plane: exact mapping, forward Euler, bilinear transform

### 10.1 The exact mapping $z = e^{sT_s}$ (slide 20)

Sampling $x(t)$ every $T_s$ seconds and comparing the Laplace transform of the samples with the z-transform:

$$
X(s) = \sum_{k=0}^\infty x(kT_s)e^{-skT_s} = \sum_{k=0}^\infty x(kT_s)\big(e^{sT_s}\big)^{-k}\quad\overset{z = e^{sT_s}}{=}\quad X(z).
$$

$$
\boxed{z = e^{sT_s}\qquad\Longleftrightarrow\qquad s = \frac{1}{T_s}\ln z}
$$

**Why it is "exact":** a continuous mode $e^{pt}$ sampled at $t = kT_s$ is $e^{pkT_s} = \big(e^{pT_s}\big)^k$ — a discrete mode with pole $z = e^{pT_s}$. This is the same statement as $\boldsymbol{A}_d = e^{\boldsymbol{A}T_s}$ in Week 4: the eigenvalues of $\boldsymbol{A}_d$ are $e^{\lambda_iT_s}$.

**What it maps where.** With $s = \sigma + j\omega$: $\lvert z\rvert = e^{\sigma T_s}$ and $\angle z = \omega T_s$.

| s-plane | z-plane |
|---|---|
| left half-plane $\sigma < 0$ | inside the unit circle $\lvert z\rvert < 1$ |
| imaginary axis $\sigma = 0$ | on the unit circle $\lvert z\rvert = 1$ |
| right half-plane $\sigma > 0$ | outside the unit circle |
| $s = 0$ | $z = 1$ |

So stability is preserved exactly — but $e^{sT_s}$ is not a rational function, so substituting $s = \frac{1}{T_s}\ln z$ into a transfer function does not give a rational $H(z)$ (slide 21). Hence approximations.

### 10.2 Forward Euler: $s\approx\frac{z - 1}{T_s}$

**Origin.** Approximate the derivative by the forward difference: $\dot x(kT_s)\approx\frac{x[k + 1] - x[k]}{T_s}$. In the z-domain "$x[k + 1]$" is "$zX$", so $sX\approx\frac{zX - X}{T_s}$. Equivalently, it is the first-order Taylor approximation $z = e^{sT_s}\approx1 + sT_s$, and the same method as $\tilde{\boldsymbol{A}}_d = \boldsymbol{I} + T_s\boldsymbol{A}$ in Week 4.

**Pole mapping.** A continuous pole $p$ (a root of the denominator in $s$) becomes the root of the same polynomial in $\frac{z - 1}{T_s}$:

$$
\frac{z - 1}{T_s} = p\qquad\Longrightarrow\qquad\boxed{z_{\text{Euler}} = 1 + pT_s}
$$

**What it maps where.** $\lvert1 + pT_s\rvert < 1$ means $p$ lies inside the circle of radius $\frac{1}{T_s}$ around $-\frac{1}{T_s}$ in the s-plane. The left half-plane is mapped to $\operatorname{Re}z < 1$, which is **much larger** than the unit disk. Consequences:

- a stable pole far to the left (or a large $T_s$) can land **outside** the unit circle: **forward Euler can make a stable system unstable** (Week 4, §9.3);
- poles on the imaginary axis ($p = \pm j\omega$) land at $1\pm j\omega T_s$, with $\lvert z\rvert = \sqrt{1 + \omega^2T_s^2} > 1$: an undamped oscillator becomes **unstable**.

### 10.3 Bilinear transform (Tustin): $s\approx\frac{2}{T_s}\frac{z - 1}{z + 1}$ (slide 21)

**Origin.** The series $\ln z = 2\sum_{i\ge0}\frac{1}{2i + 1}\big(\frac{z - 1}{z + 1}\big)^{2i + 1}$ truncated after the first term gives $s = \frac{1}{T_s}\ln z\approx\frac{2}{T_s}\frac{z - 1}{z + 1}$. Equivalently, it is the trapezoidal rule for integration, or $z = e^{sT_s} = \frac{e^{sT_s/2}}{e^{-sT_s/2}}\approx\frac{1 + sT_s/2}{1 - sT_s/2}$.

**Pole mapping.** Solve $\frac{2}{T_s}\frac{z - 1}{z + 1} = p$ for $z$:

$$
2(z - 1) = pT_s(z + 1)\ \Rightarrow\ z\Big(2 - pT_s\Big) = 2 + pT_s\ \Rightarrow\ \boxed{z_{\text{bilinear}} = \frac{1 + pT_s/2}{1 - pT_s/2} = \frac{2 + pT_s}{2 - pT_s}}
$$

**What it maps where.** For $p = \sigma + j\omega$: $\lvert z\rvert^2 = \frac{(2 + \sigma T_s)^2 + (\omega T_s)^2}{(2 - \sigma T_s)^2 + (\omega T_s)^2}$, which is $< 1$ exactly when $\sigma < 0$. So, like the exact mapping,

| s-plane | bilinear z-plane |
|---|---|
| left half-plane | inside the unit circle |
| imaginary axis | on the unit circle (with **frequency warping**: $\angle z = 2\arctan\frac{\omega T_s}{2}$ instead of $\omega T_s$) |
| right half-plane | outside the unit circle |

**The bilinear transform preserves stability for every $T_s$.** Its price: the frequencies are distorted (warped), and it adds zeros at $z = -1$ (from the factor $z + 1$) that the exact discretization does not have.

### 10.4 Summary table — pole $p$ of $H(s)$ to pole of $H(z)$

| Method | $s\to$ | Pole $p\mapsto z$ | Stable $\mapsto$ stable? |
|---|---|---|---|
| Exact | $\frac1{T_s}\ln z$ | $e^{pT_s}$ | always ✓ |
| Forward Euler | $\frac{z - 1}{T_s}$ | $1 + pT_s$ | only if $\lvert1 + pT_s\rvert < 1$ (small $T_s$) |
| Bilinear | $\frac{2}{T_s}\frac{z - 1}{z + 1}$ | $\frac{2 + pT_s}{2 - pT_s}$ | always ✓ |

For small $T_s$ all three agree to first order: $e^{pT_s}\approx1 + pT_s\approx\frac{1 + pT_s/2}{1 - pT_s/2}$. The differences appear when $\lvert p\rvert T_s$ is not small.

### 10.5 Recipe for discretizing a transfer function

1. Substitute $s\to\frac{z - 1}{T_s}$ (Euler) or $s\to\frac{2}{T_s}\frac{z - 1}{z + 1}$ (bilinear) everywhere in $H(s)$.
2. Clear the inner fractions: multiply numerator and denominator by $T_s$ (Euler) or by $T_s(z + 1)$ (bilinear) to the highest power that appears.
3. Read off the poles (roots of the new denominator) — or use the pole mapping formulas of §10.4 directly.

*Example (slide 22):* the RLC transfer function $\frac{R/LC}{s^2 + (R/L)s + 1/LC}$ with the bilinear transform gives the second-order $H(z)$ on the slide; note the numerator $(z + 1)^2$ — two zeros at $z = -1$.

---

## 11. Cheat sheet

**Definition:** $X(z) = \sum_{k\ge0}x[k]z^{-k}$; coefficient of $z^{-k}$ = sample $x[k]$.

**Pairs:** $\delta[k]\to1$, $\delta[k - m]\to z^{-m}$, $\sigma[k]\to\frac{1}{1 - z^{-1}}$, $\alpha^k\to\frac{1}{1 - \alpha z^{-1}}$, $a^k\cos\varepsilon_0k\to\frac{1 - a\cos\varepsilon_0z^{-1}}{1 - 2a\cos\varepsilon_0z^{-1} + a^2z^{-2}}$, $a^k\sin\varepsilon_0k\to\frac{a\sin\varepsilon_0z^{-1}}{1 - 2a\cos\varepsilon_0z^{-1} + a^2z^{-2}}$.

**Rules:** $x[k - 1]\to z^{-1}X + x[-1]$, $x[k - 2]\to z^{-2}X + z^{-1}x[-1] + x[-2]$, $x * y\to XY$, $a^kx[k]\to X(z/a)$ (so $(-1)^kx[k]\to X(-z)$).

**Transfer function:** replace $[k - i]\to z^{-i}$; poles/zeros after multiplying by the highest power of $z$ (watch zeros at $0$). Series $H_1H_2$, parallel $H_1 + H_2$, feedback $\frac{F}{1\mp FG}$ (sign from the junction). Modulators $(-1)^k$ have no transfer function.

**Response recipe:** transform with initial conditions → $Y = $ natural $+$ $HU$ → partial fractions (cover-up; complex pairs: match $a$, $\varepsilon_0$ to the table) → table → check $y[0]$, $y[1]$ by iterating.

**IVT/FVT:** $x[0] = \lim_{z\to\infty}X(z)$; step response final value $= H(1)$ if all poles of $H$ are inside the unit circle.

**s → z:** exact $z = e^{pT_s}$; Euler $z = 1 + pT_s$ (can destabilise); bilinear $z = \frac{2 + pT_s}{2 - pT_s}$ (left half-plane ↔ unit disk, always stable, frequency warping). Stability: $\lvert z\rvert < 1$.
