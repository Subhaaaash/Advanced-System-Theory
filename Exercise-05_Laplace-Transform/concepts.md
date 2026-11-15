---
title: "Exercise 5 — Concepts"
subtitle: "Advanced System Theory · Week 05: Laplace Transform"
---

# Exercise 5 — Concepts

**Course:** Advanced System Theory (Paderborn University, Automatic Control Group RAT, Prof. Dr. Erdal Kayacan), winter semester 2026/27
**Lecture:** Week 05 — Laplace transform (complex frequency domain)
**Covers:** everything needed for Exercise 5 — Task 1 (transfer function from state space, step response), Task 2 (initial and final value theorems), Task 3 (spring–mass–damper, standard second-order system), Task 4 (poles, zeros, time delay, unstable responses)

This sheet starts with the **intuition** — why we leave the time domain at all and how the pieces fit together — then builds every tool from the ground up, each as a recipe with a worked example. The full solutions are in [`solutions.md`](solutions.md); the scripts in [`python/`](python/) check every number.

**Notation (as in the lecture slides).** Time signals in lower case, $x(t)$, $u(t)$, $y(t)$; their Laplace transforms in upper case, $X(s)$, $U(s)$, $Y(s)$; $X(s) = \mathcal{L}\{x(t)\}$, $x(t) = \mathcal{L}^{-1}\{X(s)\}$, and the correspondence is written $x(t)\;\circ\!\!-\!\!\bullet\;X(s)$. The complex frequency is $s = \sigma + j\omega$. The lecture calls the transfer function $H(s)$; the exercise sheet calls it $G(s)$ — same object. $\sigma(t)$ is the unit step (do not confuse with $\sigma = \operatorname{Re}s$), $\delta(t)$ the Dirac impulse. For the standard second-order system the lecture writes gain $K$, natural frequency $\omega_0$ and damping ratio $D$; the exercise writes $\omega_n$ and $\zeta$ — again the same quantities.

---

## Contents

0. [The big picture: what this lecture is about](#0-the-big-picture-what-this-lecture-is-about)
1. [The Laplace transform](#1-the-laplace-transform)
2. [Transform pairs](#2-transform-pairs)
3. [Properties — the rules that make it useful](#3-properties--the-rules-that-make-it-useful)
4. [Partial fraction expansion — the core skill](#4-partial-fraction-expansion--the-core-skill)
5. [Solving initial value problems](#5-solving-initial-value-problems)
6. [Initial and final value theorems](#6-initial-and-final-value-theorems)
7. [Transfer function from a differential equation](#7-transfer-function-from-a-differential-equation)
8. [Transfer function from a state-space model](#8-transfer-function-from-a-state-space-model)
9. [Interconnected systems](#9-interconnected-systems)
10. [Poles and zeros: reading the response from $G(s)$](#10-poles-and-zeros-reading-the-response-from-gs)
11. [The standard second-order system](#11-the-standard-second-order-system)
12. [$e^{\boldsymbol{A}t}$ via the Laplace transform](#12-eat-via-the-laplace-transform)
13. [Cheat sheet](#13-cheat-sheet)

---

## 0. The big picture: what this lecture is about

### 0.1 The problem

In Week 3 we computed system responses in the **time domain**: matrix exponentials, convolution integrals, eigenvectors. It works, but it is laborious, and it hides the most useful information — *how does the output depend on the input?* Connecting two systems (one after the other, side by side, in a feedback loop) is even worse: you would have to merge their differential equations by hand (slide 5).

### 0.2 The idea: turn calculus into algebra

The Laplace transform maps every time signal $x(t)$ to a function $X(s)$ of a complex variable $s$, with one magic property:

$$
\frac{\mathrm{d}}{\mathrm{d}t}\ \longleftrightarrow\ \text{multiply by } s,\qquad
\int\mathrm{d}t\ \longleftrightarrow\ \text{divide by } s,\qquad
\text{convolution } *\ \longleftrightarrow\ \text{ordinary product}.
$$

So a **differential equation becomes an algebraic equation**, which you solve by simple rearranging. Then you transform back.

**Analogy — logarithms.** Before calculators, multiplying large numbers was hard. Take logarithms, *add* them (easy), and take the antilog. Laplace does the same for differential equations: transform, *do algebra* (easy), transform back.

$$
\underbrace{\text{ODE in } t}_{\text{hard}}\ \xrightarrow{\ \mathcal{L}\ }\ \underbrace{\text{algebraic equation in } s}_{\text{easy}}\ \xrightarrow{\ \text{solve for } Y(s)\ }\ \underbrace{Y(s)}_{\text{partial fractions}}\ \xrightarrow{\ \mathcal{L}^{-1}\ \text{(table)}\ }\ y(t)
$$

You never compute the defining integrals in practice: you use a **table of transform pairs** (slide 26).

### 0.3 The transfer function — the system's fingerprint in $s$

With zero initial conditions every LTI system satisfies

$$
\boxed{Y(s) = G(s)\,U(s)}
$$

The **transfer function** $G(s)$ is one rational function that contains the complete input–output behaviour. It is the Laplace transform of the impulse response $h(t)$ from Week 3 — the convolution $y = h * u$ has simply become a product.

### 0.4 The lecture topic by topic, in one line each

| Topic | Intuition | Section |
|---|---|---|
| Laplace transform $X(s)$ | measures "how much of each exponential $e^{st}$" a signal contains | 1 |
| Region of convergence | the integral only converges if $e^{-\sigma t}$ tames the signal | 1.3 |
| Transform pairs | the dictionary between time and $s$ | 2 |
| Differentiation rule | $\dot x\to sX - x(0)$: derivatives become multiplication, initial conditions appear automatically | 3 |
| Partial fractions | split $Y(s)$ into simple pieces that are each in the table | 4 |
| Initial/final value theorem | read $y(0^+)$ and $y(\infty)$ **without** transforming back | 6 |
| Transfer function, poles, zeros | $G = \text{numerator}/\text{denominator}$; poles = natural modes, zeros = where inputs are blocked | 7, 10 |
| $G(s) = \boldsymbol{C}(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} + \boldsymbol{D}$ | from state space to transfer function in one formula; poles = eigenvalues of $\boldsymbol{A}$ | 8 |
| Interconnections | series ⇒ multiply, parallel ⇒ add, feedback ⇒ $\frac{F}{1 - FG}$ | 9 |
| Second-order system ($\omega_n$, $\zeta$) | every spring–mass–damper / RLC circuit looks the same after normalising; $\zeta$ decides oscillation | 11 |

### 0.5 Which section is needed for which task?

| Exercise task | Needs |
|---|---|
| Task 1(a) transfer function from state space | §8 (2×2 inverse) |
| Task 1(b) step response | §2, §4.1 (distinct poles), §7.3 (feedthrough ⇒ jump) |
| Task 2 initial/final value theorem | §6 |
| Task 3 spring–mass–damper | §7, §11 (coefficient matching, three damping cases), §4.2–4.3 |
| Task 4(a) poles, zeros, delay | §4.2 (repeated poles), §3 (time shift), §10 (effect of zeros) |
| Task 4(b) unstable system | §4.3 (complex poles), §6.3 (when the FVT fails), §10.1 |

---

## 1. The Laplace transform

### 1.1 Definition 1.1

The unilateral (one-sided) Laplace transform of a continuous-time signal $x(t)$ is

$$
X(s) = \mathcal{L}\{x(t)\} = \int_0^\infty x(t)\,e^{-st}\,\mathrm{d}t,\qquad s = \sigma + j\omega .
$$

The inverse transform is $x(t) = \mathcal{L}^{-1}\{X(s)\} = \frac{1}{2\pi j}\int_{\sigma - j\infty}^{\sigma + j\infty}X(s)e^{st}\,\mathrm{d}s$ — **you will never evaluate this integral**; tables do the job.

- "Unilateral" = only $t\ge0$ counts. Everything before $0$ is ignored, which is exactly why initial conditions at $t = 0$ appear in the derivative rule.
- With $s = j\omega$ (i.e. $\sigma = 0$) it is the one-sided Fourier transform. With $s = \sigma + j\omega$ it is the Fourier transform of $x(t)e^{-\sigma t}$: the extra factor $e^{-\sigma t}$ **damps** the signal so that the integral converges even for growing signals like $e^{2t}$.

### 1.2 Intuition

$e^{-st} = e^{-\sigma t}e^{-j\omega t}$ is a damped oscillation. $X(s)$ measures how strongly $x(t)$ "resonates" with the exponential $e^{st}$. A signal $e^{-at}$ resonates infinitely strongly at $s = -a$, which is why its transform $\frac{1}{s + a}$ has a **pole** (blows up) exactly there. **Poles of $X(s)$ mark the exponentials the signal is made of.** This is the single most useful idea of the lecture.

### 1.3 Region of convergence (slide 7)

For $x(t) = e^{-t/\tau}\sigma(t)$:

$$
X(s) = \int_0^\infty e^{-t(s + 1/\tau)}\,\mathrm{d}t = \left[\frac{-1}{s + 1/\tau}e^{-t(s + 1/\tau)}\right]_0^\infty = \frac{1}{s + 1/\tau}\qquad\text{only if } \operatorname{Re}\{s\} > -\frac{1}{\tau},
$$

because otherwise $e^{-t(s + 1/\tau)}$ does not vanish at $t\to\infty$. The **region of convergence (ROC)** is always a right half-plane to the right of the rightmost pole. For the exercises you can mostly ignore it, but it explains the conditions of the final value theorem (§6).

---

## 2. Transform pairs

### 2.1 The lecture table (slide 8)

| $x(t)$ (for $t\ge0$) | $X(s)$ | ROC |
|---|---|---|
| $\delta(t)$ | $1$ | all $s$ |
| $\sigma(t)$ | $\dfrac1s$ | $\sigma > 0$ |
| $e^{-\alpha t}$ | $\dfrac{1}{s + \alpha}$ | $\sigma > -\alpha$ |
| $\cos(\omega_0t)$ | $\dfrac{s}{s^2 + \omega_0^2}$ | $\sigma > 0$ |
| $\sin(\omega_0t)$ | $\dfrac{\omega_0}{s^2 + \omega_0^2}$ | $\sigma > 0$ |
| $e^{-\alpha t}\cos(\omega_0t)$ | $\dfrac{s + \alpha}{(s + \alpha)^2 + \omega_0^2}$ | $\sigma > -\alpha$ |
| $e^{-\alpha t}\sin(\omega_0t)$ | $\dfrac{\omega_0}{(s + \alpha)^2 + \omega_0^2}$ | $\sigma > -\alpha$ |

### 2.2 Additional pairs needed for the exercise

| $x(t)$ | $X(s)$ | where needed |
|---|---|---|
| $t$ | $\dfrac{1}{s^2}$ | ramp |
| $t\,e^{-\alpha t}$ | $\dfrac{1}{(s + \alpha)^2}$ | **repeated poles** (Task 3 $\zeta = 1$, Task 4a) |
| $\dfrac{t^{n}}{n!}e^{-\alpha t}$ | $\dfrac{1}{(s + \alpha)^{n+1}}$ | general repeated pole |
| $x(t - T)\sigma(t - T)$ | $e^{-sT}X(s)$ | **time delay** (Task 4a iii) |

$t\,e^{-\alpha t}$ follows from the "Laplace domain differentiation" rule ($-t\,x(t)\to\frac{\mathrm{d}}{\mathrm{d}s}X(s)$): $\frac{\mathrm{d}}{\mathrm{d}s}\frac{1}{s + \alpha} = -\frac{1}{(s+\alpha)^2}$. The delay rule is derived in §3.2.

### 2.3 Reading the table backwards — what to look for

| Denominator factor in $Y(s)$ | Term in $y(t)$ |
|---|---|
| $s$ | constant |
| $s + \alpha$ | $e^{-\alpha t}$ |
| $(s + \alpha)^2$ | $t\,e^{-\alpha t}$ (and $e^{-\alpha t}$) |
| $(s + \alpha)^2 + \omega^2$ (complex pair $-\alpha\pm j\omega$) | $e^{-\alpha t}\cos\omega t$ and $e^{-\alpha t}\sin\omega t$ |
| $e^{-sT}$ in the numerator | everything delayed by $T$ |

---

## 3. Properties — the rules that make it useful

### 3.1 The lecture table (slide 9)

| Property | Time domain | Laplace domain |
|---|---|---|
| Linearity | $ax(t) + by(t)$ | $aX(s) + bY(s)$ |
| Convolution (causal $x$, $y$) | $x(t) * y(t)$ | $X(s)Y(s)$ |
| Laplace-domain shift | $x(t)e^{s_0t}$ | $X(s - s_0)$ |
| Time scaling, $a > 0$ | $x(at)$ | $\frac1aX(s/a)$ |
| Conjugation | $x^\ast(t)$ | $X^\ast(s^\ast)$ |
| **Time-domain differentiation** | $\frac{\mathrm{d}}{\mathrm{d}t}x(t)$ | $sX(s) - x(0)$ |
| Laplace-domain differentiation | $-t\,x(t)$ | $\frac{\mathrm{d}}{\mathrm{d}s}X(s)$ |
| Time-domain integration | $\int_0^tx(\tau)\,\mathrm{d}\tau$ | $\frac1sX(s)$ |

### 3.2 The rules you use most

**Differentiation** (integration by parts on the definition): $\mathcal{L}\{\dot x\} = sX(s) - x(0)$. Applied twice:

$$
\mathcal{L}\{\ddot x\} = s\big(sX - x(0)\big) - \dot x(0) = s^2X(s) - s\,x(0) - \dot x(0).
$$

With **zero initial conditions** the derivatives are simply $s$, $s^2$, … — that is what makes transfer functions possible (§7).

**Laplace-domain shift** explains the damped pairs: $e^{-\alpha t}\cos\omega t$ is $\cos\omega t$ times $e^{-\alpha t}$, so replace $s$ by $s + \alpha$ in $\frac{s}{s^2 + \omega^2}$.

**Time delay** (not on the slide, needed for Task 4a iii). A signal that is switched on $T$ seconds later, $x(t - T)\sigma(t - T)$:

$$
\int_T^\infty x(t - T)e^{-st}\,\mathrm{d}t \overset{\tau = t - T}{=} \int_0^\infty x(\tau)e^{-s(\tau + T)}\,\mathrm{d}\tau = e^{-sT}X(s).
$$

**A factor $e^{-sT}$ in the $s$-domain is a pure delay of $T$ seconds.** It is not a rational function, so it adds no poles — it just shifts the whole response to the right.

---

## 4. Partial fraction expansion — the core skill

After the algebra you get $Y(s) = \frac{N(s)}{D(s)}$, which is usually not in the table. Partial fractions split it into simple terms that are.

**Before you start:** if $\deg N\ge\deg D$, first divide (polynomial division) so that a constant (or polynomial) plus a strictly proper fraction remains. For a step response $Y = G/s$ this is rarely needed, because the $1/s$ lowers the degree.

### 4.1 Distinct real poles — the cover-up method

$$
\frac{N(s)}{(s - p_1)(s - p_2)\cdots} = \frac{r_1}{s - p_1} + \frac{r_2}{s - p_2} + \cdots,\qquad
\boxed{r_i = \Big[(s - p_i)\,Y(s)\Big]_{s = p_i}}
$$

"Cover up" the factor $(s - p_i)$ and insert $s = p_i$ into what remains.

*Example (slide 11):* $\frac{2}{s(s + 1)(s + 2)}$:

$$
r_{s=0} = \frac{2}{(0 + 1)(0 + 2)} = 1,\quad r_{s=-1} = \frac{2}{(-1)(-1 + 2)} = -2,\quad r_{s=-2} = \frac{2}{(-2)(-2 + 1)} = 1
$$

$$
\Rightarrow\quad \frac{2}{s(s + 1)(s + 2)} = \frac1s - \frac{2}{s + 1} + \frac{1}{s + 2} .
$$

**Check:** put both forms over a common denominator, or evaluate both at one convenient $s$ (e.g. $s = 1$: $\frac{2}{1\cdot2\cdot3} = \frac13$ and $1 - 1 + \frac13 = \frac13$ ✓).

### 4.2 Repeated poles (needed for Tasks 3 and 4a)

A double pole needs **two** terms:

$$
\frac{N(s)}{(s - p)^2(\dots)} = \frac{r_{1}}{s - p} + \frac{r_{2}}{(s - p)^2} + \dots
$$

- **Highest power by cover-up:** $r_2 = \big[(s - p)^2Y(s)\big]_{s=p}$.
- **Lower power by differentiation:** $r_1 = \frac{\mathrm{d}}{\mathrm{d}s}\big[(s - p)^2Y(s)\big]_{s=p}$.
- Alternatively: compute the other residues by cover-up, then get $r_1$ by comparing at one value of $s$ (or the coefficient of the highest power of $s$).

Back-transform: $\frac{1}{(s - p)^2}\to t\,e^{pt}$.

*Example:* $\frac{s + 1}{s(s + 2)^2}$. $r_{s=0} = \frac{1}{4}$. $r_2 = \Big[\frac{s + 1}{s}\Big]_{s=-2} = \frac{-1}{-2} = \frac12$. $r_1 = \frac{\mathrm{d}}{\mathrm{d}s}\Big[\frac{s + 1}{s}\Big]_{s=-2} = \Big[-\frac{1}{s^2}\Big]_{s=-2} = -\frac14$. So $\frac{1/4}{s} - \frac{1/4}{s + 2} + \frac{1/2}{(s + 2)^2}\ \to\ \frac14 - \frac14e^{-2t} + \frac12te^{-2t}$.

### 4.3 Complex pole pairs — complete the square (needed for Tasks 3 and 4b)

Keep the quadratic factor together and match it to the damped sine/cosine pairs:

1. Write the quadratic as $(s + \alpha)^2 + \omega^2$ by **completing the square**: $s^2 + bs + c = \big(s + \frac b2\big)^2 + \big(c - \frac{b^2}{4}\big)$.
2. Write the numerator as $A(s + \alpha) + B\omega$.
3. Back-transform: $\frac{A(s + \alpha) + B\omega}{(s + \alpha)^2 + \omega^2}\to e^{-\alpha t}\big(A\cos\omega t + B\sin\omega t\big)$.

To find the term belonging to the quadratic, compute the **real-pole** residues by cover-up first and subtract them; what remains is $\frac{\text{linear}}{\text{quadratic}}$.

*Example:* $\frac{s + 1}{s^2 - 3s + 4}$: $s^2 - 3s + 4 = \big(s - \frac32\big)^2 + \frac74$, so $\alpha = -\frac32$, $\omega = \frac{\sqrt7}{2}$. Numerator $s + 1 = \big(s - \frac32\big) + \frac52 = 1\cdot\big(s - \frac32\big) + \frac{5}{\sqrt7}\cdot\frac{\sqrt7}{2}$. Result: $e^{3t/2}\big(\cos\frac{\sqrt7}{2}t + \frac{5}{\sqrt7}\sin\frac{\sqrt7}{2}t\big)$.

Optionally combine $A\cos + B\sin = \sqrt{A^2 + B^2}\,\sin(\omega t + \varphi)$ with $\tan\varphi = A/B$ — this is the form on slide 29.

---

## 5. Solving initial value problems

Slides 10–12: $\ddot y + 3\dot y + 2y = u(t)$, $y(0) = \beta$, $\dot y(0) = \theta$, $u = \alpha\sigma(t)$.

1. **Transform every term** (derivative rule with initial conditions, $U = \alpha/s$):
   $$s^2Y - \beta s - \theta + 3(sY - \beta) + 2Y = \frac{\alpha}{s}.$$
2. **Solve for $Y$** — pure algebra:
   $$Y(s) = \underbrace{\frac{\beta(s + 3) + \theta}{(s + 1)(s + 2)}}_{\text{natural response}} + \underbrace{\frac{\alpha}{s(s + 1)(s + 2)}}_{\text{forced response}}.$$
   The split from Week 3 appears automatically: initial conditions → natural part, input → forced part. **Both share the denominator $(s + 1)(s + 2)$**, the characteristic polynomial — the same modes.
3. **Partial fractions** with $\alpha = 2$, $\beta = 3$, $\theta = -5$: $Y = \frac{3s + 4}{(s + 1)(s + 2)} + \frac{2}{s(s + 1)(s + 2)} = \frac1s - \frac{1}{s + 1} + \frac{3}{s + 2}$.
4. **Table:** $y(t) = \big(1 - e^{-t} + 3e^{-2t}\big)\sigma(t)$. Check: $y(0) = 3 = \beta$ ✓.

![Slide 12: natural, forced and total response](python/figures/lecture_ivp.png)

---

## 6. Initial and final value theorems

### 6.1 Statements (slide 13)

**Theorem 1.1 (initial value):** $\displaystyle x(0^+) = \lim_{s\to\infty}sX(s)$.
**Theorem 1.2 (final value):** $\displaystyle \lim_{t\to\infty}x(t) = \lim_{s\to0}sX(s)$.

**Conditions:** $x(t)$ is causal and contains **no impulses** at $t = 0$; for the FVT additionally $sX(s)$ must have **no poles in the closed right half-plane** (no poles with $\operatorname{Re}\ge0$ — in particular none on the imaginary axis, except the single pole at $0$ that the factor $s$ cancels).

**Why it works (intuition):** large $s$ means $e^{-st}$ dies very fast, so the integral only "sees" the beginning of the signal; $s\to0$ means $e^{-st}\approx1$ for a long time, so it sees the end.

### 6.2 For a step response — the version you use most

With $u = \sigma(t)$, $Y(s) = G(s)\cdot\frac1s$, so $sY(s) = G(s)$:

$$
\boxed{y(0^+) = \lim_{s\to\infty}G(s),\qquad y(\infty) = \lim_{s\to0}G(s) = G(0)\ \ (\text{the "DC gain"}).}
$$

- $y(\infty) = G(0)$: at steady state nothing changes, all derivatives (all $s$) are zero.
- $y(0^+) = \lim_{s\to\infty}G(s)$: zero if the numerator degree is smaller than the denominator degree (strictly proper); equal to the ratio of leading coefficients if the degrees are equal (the feedthrough $D$, §7.3).
- The **initial slope** works the same way: $\dot y(0^+) = \lim_{s\to\infty}s\big[sY(s) - y(0^+)\big]$, for zero initial conditions and $y(0^+) = 0$ simply $\lim_{s\to\infty}sG(s)$.

### 6.3 When the FVT lies — check the poles first

| Situation | What happens | FVT |
|---|---|---|
| all poles of $sY(s)$ in the left half-plane | $y(t)$ settles | correct |
| pole in the right half-plane | $y(t)$ grows without bound | **gives a finite but meaningless number** |
| complex poles on the imaginary axis | $y(t)$ oscillates forever | meaningless |
| double pole at $0$ in $Y$ (e.g. integrator + step) | $y(t)\to\infty$ (ramp) | $\lim_{s\to0}sY = \infty$, at least signals the problem |

**Always check the poles before applying the FVT** (Task 4b is the classic trap). Similarly, the IVT requires that $y(t)$ has no impulse at $0$: for an **impulse** input into a system with feedthrough $D\ne0$, $y(t)$ contains $D\delta(t)$ and the IVT does not apply.

---

## 7. Transfer function from a differential equation

### 7.1 Derivation (slide 15)

For a SISO linear constant-coefficient ODE

$$
a_ny^{(n)} + \dots + a_1\dot y + a_0y = b_qu^{(q)} + \dots + b_1\dot u + b_0u,
$$

take the Laplace transform with **zero initial conditions** (each derivative becomes a power of $s$):

$$
\Big(\sum_{k=0}^na_ks^k\Big)Y(s) = \Big(\sum_{k=0}^qb_ks^k\Big)U(s)\quad\Longrightarrow\quad
\boxed{G(s) = \frac{Y(s)}{U(s)} = \frac{b_qs^q + \dots + b_1s + b_0}{a_ns^n + \dots + a_1s + a_0}.}
$$

**Recipe:** replace every $\frac{\mathrm{d}^k}{\mathrm{d}t^k}$ by $s^k$, collect $Y$ on the left and $U$ on the right, divide. *Example:* $\ddot y + 3\dot y + 2y = u$ ⇒ $(s^2 + 3s + 2)Y = U$ ⇒ $G(s) = \frac{1}{s^2 + 3s + 2}$.

### 7.2 Poles and zeros

- **Zeros:** roots of the numerator. **Poles:** roots of the denominator.
- The denominator is the **characteristic polynomial** of the ODE — the poles are the exponents $\lambda$ of the modes $e^{\lambda t}$ (Week 3).
- $G(s)$ describes **only the input–output behaviour** at zero initial conditions (slide 35): it knows nothing about internal states (Weeks 11–14 will show that some modes can even be hidden from $G$).

### 7.3 Proper, strictly proper, and the jump at $t = 0$

| | degree condition | step response at $0^+$ |
|---|---|---|
| strictly proper | $q < n$ | $y(0^+) = 0$, continuous start |
| proper (biproper) | $q = n$ | $y(0^+) = b_n/a_n$ — **jumps** (direct feedthrough, $D\ne0$) |
| improper | $q > n$ | not physically realisable (would need to differentiate the input) |

### 7.4 Impulse response and transfer function

$Y(s) = G(s)U(s)$ is the Laplace version of $y(t) = h(t) * u(t)$ (slide 16): **$G(s) = \mathcal{L}\{h(t)\}$**. For $u = \delta(t)$, $U = 1$ and $Y = G$.

---

## 8. Transfer function from a state-space model

### 8.1 Formula (slide 23)

Transform $\dot{\boldsymbol{x}} = \boldsymbol{A}\boldsymbol{x} + \boldsymbol{B}u$, $y = \boldsymbol{C}\boldsymbol{x} + \boldsymbol{D}u$ with $\boldsymbol{x}(0) = \boldsymbol{0}$:

$$
s\boldsymbol{X} = \boldsymbol{A}\boldsymbol{X} + \boldsymbol{B}U\ \Rightarrow\ (s\boldsymbol{I} - \boldsymbol{A})\boldsymbol{X} = \boldsymbol{B}U\ \Rightarrow\ \boldsymbol{X} = (s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B}U,
$$

$$
\boxed{G(s) = \frac{Y(s)}{U(s)} = \boldsymbol{C}(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} + \boldsymbol{D}.}
$$

(Careful: $s\boldsymbol{I} - \boldsymbol{A}$, not $s - \boldsymbol{A}$ — you cannot subtract a matrix from a number.)

### 8.2 Recipe for 2×2

1. $s\boldsymbol{I} - \boldsymbol{A} = \begin{bmatrix}s - a_{11} & -a_{12}\\ -a_{21} & s - a_{22}\end{bmatrix}$.
2. $\det(s\boldsymbol{I} - \boldsymbol{A})$ — the **characteristic polynomial**; its roots are the eigenvalues of $\boldsymbol{A}$ = the poles of $G$.
3. Inverse: swap the diagonal, negate the off-diagonal, divide by the determinant:
   $$(s\boldsymbol{I} - \boldsymbol{A})^{-1} = \frac{1}{\det(s\boldsymbol{I} - \boldsymbol{A})}\begin{bmatrix}s - a_{22} & a_{12}\\ a_{21} & s - a_{11}\end{bmatrix}.$$
4. Multiply **$\boldsymbol{B}$ first** (gives a vector), then $\boldsymbol{C}$ (gives a scalar), then add $\boldsymbol{D}$ and bring everything over one denominator.

**Shortcut for companion form** $\boldsymbol{A} = \begin{bmatrix}0 & 1\\ -a_0 & -a_1\end{bmatrix}$, $\boldsymbol{B} = \begin{bmatrix}0\\ 1\end{bmatrix}$: $(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} = \frac{1}{s^2 + a_1s + a_0}\begin{bmatrix}1\\ s\end{bmatrix}$, so with $\boldsymbol{C} = [c_0\ c_1]$: $G(s) = \frac{c_1s + c_0}{s^2 + a_1s + a_0} + D$.

### 8.3 Representations are interchangeable (slide 24)

ODE ⇄ state-space ⇄ transfer function all describe the same (SISO) I/O behaviour. From $G(s)$ back to an ODE: cross-multiply and replace $s^k$ by $\frac{\mathrm{d}^k}{\mathrm{d}t^k}$.

*Lecture example (slides 27–28), RLC circuit:* $\boldsymbol{A} = \begin{bmatrix}0 & -1/C\\ 1/L & -R/L\end{bmatrix}$, $\boldsymbol{B} = \begin{bmatrix}1/C\\ 0\end{bmatrix}$, $\boldsymbol{C} = [0\ 1]$ ⇒ $H(s) = \frac{1}{LCs^2 + RCs + 1}$.

### 8.4 MIMO (slides 21–22)

With $m$ inputs and $p$ outputs the same formula gives a $p\times m$ **transfer function matrix** $\boldsymbol{H}(s)$; entry $H_{ij}(s)$ is the transfer function from input $j$ to output $i$.

---

## 9. Interconnected systems

Because $Y = HU$ is just multiplication, block diagrams become algebra (slides 18–22):

| Connection | Equations | Overall transfer function |
|---|---|---|
| **Series** $U\to H_1\to Y_1\to H_2\to Y$ | $Y = H_2Y_1 = H_2H_1U$ | $H = H_1H_2$ (SISO: order irrelevant) |
| **Parallel** (same input, outputs added) | $Y = H_1U + H_2U$ | $H = H_1 + H_2$ |
| **Feedback** (lecture convention: $Y = F[U + GY]$) | $Y - FGY = FU$ | $H = \dfrac{F}{1 - FG}$ |
| MIMO feedback | $Y = F(U + GY)$ | $\boldsymbol{H} = [\boldsymbol{I} - \boldsymbol{F}\boldsymbol{G}]^{-1}\boldsymbol{F}$ — order matters! |

**Sign convention:** the lecture *adds* the fed-back signal (positive feedback). The usual control loop *subtracts* it ($Y = F[U - GY]$), which gives $\frac{F}{1 + FG}$. Always derive from the summing-junction signs rather than memorising.

$G(s) = \boldsymbol{C}(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} + \boldsymbol{D}$ itself is such an interconnection: an integrator loop $(s\boldsymbol{I} - \boldsymbol{A})^{-1}$ in series with $\boldsymbol{B}$ and $\boldsymbol{C}$, in parallel with $\boldsymbol{D}$.

---

## 10. Poles and zeros: reading the response from $G(s)$

### 10.1 Poles decide the modes

Each pole $p$ of $Y(s)$ contributes a term to $y(t)$ (§2.3):

| Pole location | Term in $y(t)$ | Behaviour |
|---|---|---|
| real, $p < 0$ | $e^{pt}$ | decays; further left = faster |
| real, $p > 0$ | $e^{pt}$ | **grows** — unstable |
| $p = 0$ | constant | from the step input $1/s$: the steady-state value |
| complex pair $\sigma\pm j\omega$, $\sigma < 0$ | $e^{\sigma t}\cos/\sin\omega t$ | **damped oscillation** |
| complex pair, $\sigma > 0$ | $e^{\sigma t}\cos/\sin\omega t$ | **growing oscillation** — unstable |
| complex pair, $\sigma = 0$ | $\cos/\sin\omega t$ | sustained oscillation |
| repeated pole $p$ | $t\,e^{pt}$ | like $e^{pt}$, but can rise first |

**Real part = decay/growth rate, imaginary part = oscillation frequency.** Same rule as for eigenvalues in Week 3 — because the poles *are* the eigenvalues.

### 10.2 Zeros shape the transient

Zeros do not create new modes; they change **how much** of each mode appears.

- **Left-half-plane zero** (e.g. $s + 1$): the numerator contains a derivative of the input ($\dot u + u$). The system reacts faster and can **overshoot** even with real poles.
- **Right-half-plane zero** (e.g. $1 - s$): the derivative enters with a **minus** sign. The step response first moves in the **wrong direction** (undershoot) before turning towards its final value. Such systems are called **non-minimum phase**. Everyday example: an aircraft that pulls up first drops slightly; a boiler water level first sinks when cold water is added.
- **Quick test:** $\dot y(0^+) = \lim_{s\to\infty}sG(s)$ for a strictly proper $G$ whose denominator degree is one higher than the numerator degree; its sign shows the initial direction.

### 10.3 Time delay $e^{-sT}$

$G(s)e^{-sT}$: identical response, shifted right by $T$ — nothing happens for $0\le t < T$ (dead time, e.g. transport in a pipe).

---

## 11. The standard second-order system

### 11.1 Standard form

Many physical systems (spring–mass–damper, RLC circuit, pendulum near the bottom) have the form

$$
\ddot y + 2\zeta\omega_n\dot y + \omega_n^2y = K\omega_n^2u
\qquad\Longleftrightarrow\qquad
G(s) = \frac{K\omega_n^2}{s^2 + 2\zeta\omega_ns + \omega_n^2} = \frac{K}{\frac{s^2}{\omega_n^2} + \frac{2\zeta}{\omega_n}s + 1}.
$$

The right-hand form is the lecture's (slide 28) with $\omega_0 = \omega_n$, $D = \zeta$.

| Parameter | Name | Meaning |
|---|---|---|
| $K$ | static gain | $y(\infty) = K$ for a unit step ($G(0) = K$) |
| $\omega_n$ (lecture $\omega_0$) | natural frequency | how fast; the oscillation frequency without damping |
| $\zeta$ (lecture $D$) | damping ratio | how much oscillation |

### 11.2 Matching coefficients — recipe

1. Divide the ODE by the coefficient of $\ddot y$ so that it is $1$.
2. Compare the coefficient of $y$: $\omega_n^2$ ⇒ $\omega_n = \sqrt{\cdot}$.
3. Compare the coefficient of $\dot y$: $2\zeta\omega_n$ ⇒ $\zeta = \frac{\cdot}{2\omega_n}$.
4. Compare the right-hand side: $K\omega_n^2$ ⇒ $K$. (Check: $K$ = the right-hand coefficient divided by the coefficient of $y$, i.e. the static deflection.)

*RLC (slide 28):* $LCs^2 + RCs + 1$ ⇒ $\omega_0 = \frac{1}{\sqrt{LC}}$, $D = \frac R2\sqrt{\frac CL}$, $K = 1$.

### 11.3 Poles and the three damping cases

$$
s_{1,2} = -\zeta\omega_n\pm\omega_n\sqrt{\zeta^2 - 1}.
$$

| Case | Poles | Step response $y(t)$, $t\ge0$ | Shape |
|---|---|---|---|
| $0 < \zeta < 1$ underdamped | complex: $-\zeta\omega_n\pm j\omega_d$, $\omega_d = \omega_n\sqrt{1 - \zeta^2}$ | $K\Big[1 - e^{-\zeta\omega_nt}\Big(\cos\omega_dt + \frac{\zeta}{\sqrt{1 - \zeta^2}}\sin\omega_dt\Big)\Big]$ | overshoots and oscillates |
| $\zeta = 1$ critically damped | double real: $-\omega_n$ | $K\big[1 - (1 + \omega_nt)e^{-\omega_nt}\big]$ | fastest without overshoot |
| $\zeta > 1$ overdamped | two real: $s_{1,2}$ above, both $< 0$ | $K\Big[1 + \dfrac{s_2e^{s_1t} - s_1e^{s_2t}}{s_1 - s_2}\Big]$ | slow, no overshoot |

- The underdamped formula is equivalent to the lecture's $K\Big[1 - \frac{e^{-D\omega_0t}}{\sqrt{1 - D^2}}\sin\big(\omega_0\sqrt{1 - D^2}\,t + \arccos D\big)\Big]$ (slide 29).
- $\omega_d$ is the **damped** frequency actually seen in the oscillation; $\zeta\omega_n$ is the decay rate of the envelope.
- Percentage overshoot (underdamped): $e^{-\pi\zeta/\sqrt{1 - \zeta^2}}$ — e.g. $\zeta = 0.2$ gives 53 %.
- All three start with $y(0) = 0$ and $\dot y(0) = 0$ and end at $K$ (FVT: $G(0) = K$).
- $\zeta = 0$: undamped, $y = K(1 - \cos\omega_nt)$, oscillates forever. $\zeta < 0$: unstable.

The derivations are in the solutions (Task 3c).

---

## 12. $e^{\boldsymbol{A}t}$ via the Laplace transform

Slides 31–33 — a fifth method for the matrix exponential (in addition to Week 3). Transform $\dot{\boldsymbol{x}} = \boldsymbol{A}\boldsymbol{x}$, $\boldsymbol{x}(0) = \boldsymbol{x}_0$: $s\boldsymbol{X} - \boldsymbol{x}_0 = \boldsymbol{A}\boldsymbol{X}$ ⇒ $\boldsymbol{X}(s) = (s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{x}_0$. Comparing with $\boldsymbol{x}(t) = e^{\boldsymbol{A}t}\boldsymbol{x}_0$ for every $\boldsymbol{x}_0$:

$$
\boxed{e^{\boldsymbol{A}t} = \mathcal{L}^{-1}\big\{(s\boldsymbol{I} - \boldsymbol{A})^{-1}\big\}.}
$$

**Recipe:** invert $s\boldsymbol{I} - \boldsymbol{A}$ symbolically, partial-fraction **each entry**, look up each term.

*Example:* $\boldsymbol{A} = \begin{bmatrix}2 & 1\\ 1 & 2\end{bmatrix}$: $(s\boldsymbol{I} - \boldsymbol{A})^{-1} = \frac{1}{(s - 1)(s - 3)}\begin{bmatrix}s - 2 & 1\\ 1 & s - 2\end{bmatrix}$; $\frac{s - 2}{(s - 1)(s - 3)} = \frac12\big(\frac{1}{s - 1} + \frac{1}{s - 3}\big)$, $\frac{1}{(s - 1)(s - 3)} = \frac12\big(-\frac{1}{s - 1} + \frac{1}{s - 3}\big)$, so $e^{\boldsymbol{A}t} = \frac12\begin{bmatrix}e^t + e^{3t} & -e^t + e^{3t}\\ -e^t + e^{3t} & e^t + e^{3t}\end{bmatrix}$ — identical to Week 3's diagonalization result.

This also shows **why the poles of $G(s)$ are eigenvalues of $\boldsymbol{A}$**: every entry of $(s\boldsymbol{I} - \boldsymbol{A})^{-1}$ has the denominator $\det(s\boldsymbol{I} - \boldsymbol{A})$.

All lecture examples were re-checked symbolically (`python/lecture_examples.py`) and are correct.

---

## 13. Cheat sheet

**Pairs:** $\delta\to1$, $\sigma(t)\to\frac1s$, $t\to\frac{1}{s^2}$, $e^{-\alpha t}\to\frac{1}{s + \alpha}$, $te^{-\alpha t}\to\frac{1}{(s + \alpha)^2}$, $e^{-\alpha t}\cos\omega t\to\frac{s + \alpha}{(s + \alpha)^2 + \omega^2}$, $e^{-\alpha t}\sin\omega t\to\frac{\omega}{(s + \alpha)^2 + \omega^2}$, $x(t - T)\sigma(t - T)\to e^{-sT}X(s)$.

**Rules:** $\dot x\to sX - x(0)$, $\ddot x\to s^2X - sx(0) - \dot x(0)$, $\int_0^tx\to\frac1sX$, $x * y\to XY$.

**Transfer function:** ODE: replace $\frac{\mathrm{d}^k}{\mathrm{d}t^k}\to s^k$; state space: $G = \boldsymbol{C}(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} + \boldsymbol{D}$; poles = eigenvalues of $\boldsymbol{A}$. Series $H_1H_2$, parallel $H_1 + H_2$, feedback $\frac{F}{1 \mp FG}$ (sign from the junction).

**Response recipe:** $Y = G\cdot U$ (step: $U = 1/s$) → partial fractions (cover-up; repeated: differentiate; complex: complete the square) → table.

**IVT/FVT for a step:** $y(0^+) = \lim_{s\to\infty}G(s)$, $y(\infty) = G(0)$ — FVT only if all poles of $G$ are in the open left half-plane.

**Second order:** $\frac{K\omega_n^2}{s^2 + 2\zeta\omega_ns + \omega_n^2}$; $\zeta < 1$ oscillates ($\omega_d = \omega_n\sqrt{1 - \zeta^2}$), $\zeta = 1$ fastest without overshoot, $\zeta > 1$ sluggish. LHP zero ⇒ faster/overshoot, RHP zero ⇒ undershoot, $e^{-sT}$ ⇒ delay.

**Matrix exponential:** $e^{\boldsymbol{A}t} = \mathcal{L}^{-1}\{(s\boldsymbol{I} - \boldsymbol{A})^{-1}\}$.
