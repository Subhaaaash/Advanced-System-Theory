---
title: "Exercise 5 — Step-by-Step Solutions"
subtitle: "Advanced System Theory · Laplace Transform"
---

# Exercise 5 — Step-by-Step Solutions

**Course:** Advanced System Theory (Paderborn University, Automatic Control Group RAT, Prof. Dr. Erdal Kayacan)
**Covers:** Task 1 (a–b), Task 2 (a–b), Task 3 (a–c), Task 4 (a i–iii, b)
**Checking:** no official solution was available when this was written. Every result is verified by the scripts in [`python/`](python/) — symbolic Laplace transforms and partial fractions (SymPy), and comparison with simulated responses (`scipy.signal.step`).

Every step is written out. References like "Concepts §4.2" point to [`concepts.md`](concepts.md). Notation as in the lecture: $G(s) = Y(s)/U(s)$ (the lecture writes $H(s)$), $\sigma(t)$ unit step with $\mathcal{L}\{\sigma(t)\} = \frac1s$, zero initial conditions unless stated otherwise.

---

## Contents

- [Task 1 — Transfer function of LTI systems](#task-1--transfer-function-of-lti-systems)
- [Task 2 — Initial and final value theorem](#task-2--initial-and-final-value-theorem)
- [Task 3 — Spring–mass–damper system](#task-3--springmassdamper-system)
- [Task 4 — Poles and zeros](#task-4--poles-and-zeros)
- [Summary of results](#summary-of-results)

---

## Task 1 — Transfer function of LTI systems

$$
\dot{\boldsymbol{x}}(t) = \underbrace{\begin{bmatrix}0 & 1\\ -5 & -6\end{bmatrix}}_{\boldsymbol{A}}\boldsymbol{x}(t) + \underbrace{\begin{bmatrix}0\\ 1\end{bmatrix}}_{\boldsymbol{B}}u(t),\qquad
y(t) = \underbrace{\begin{bmatrix}-18 & -24\end{bmatrix}}_{\boldsymbol{C}}\boldsymbol{x}(t) + \underbrace{4}_{\boldsymbol{D}}u(t).
$$

### 1(a) — Transfer function

Use $G(s) = \boldsymbol{C}(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} + \boldsymbol{D}$ (Concepts §8).

**Step 1 — $s\boldsymbol{I} - \boldsymbol{A}$ and its determinant.**

$$
s\boldsymbol{I} - \boldsymbol{A} = \begin{bmatrix}s & -1\\ 5 & s + 6\end{bmatrix},\qquad
\det(s\boldsymbol{I} - \boldsymbol{A}) = s(s + 6) - (-1)(5) = s^2 + 6s + 5 = (s + 1)(s + 5).
$$

The poles will be $-1$ and $-5$ (the eigenvalues of $\boldsymbol{A}$).

**Step 2 — Inverse** (swap the diagonal, negate the off-diagonal, divide by the determinant):

$$
(s\boldsymbol{I} - \boldsymbol{A})^{-1} = \frac{1}{(s + 1)(s + 5)}\begin{bmatrix}s + 6 & 1\\ -5 & s\end{bmatrix}.
$$

**Step 3 — Multiply by $\boldsymbol{B}$ first.** $\boldsymbol{B} = [0, 1]^\top$ picks the second column:

$$
(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} = \frac{1}{(s + 1)(s + 5)}\begin{bmatrix}1\\ s\end{bmatrix}.
$$

**Step 4 — Multiply by $\boldsymbol{C}$:**

$$
\boldsymbol{C}(s\boldsymbol{I} - \boldsymbol{A})^{-1}\boldsymbol{B} = \frac{-18\cdot1 - 24\cdot s}{(s + 1)(s + 5)} = \frac{-24s - 18}{(s + 1)(s + 5)}.
$$

**Step 5 — Add $\boldsymbol{D} = 4$ over a common denominator:**

$$
G(s) = \frac{-24s - 18 + 4(s^2 + 6s + 5)}{(s + 1)(s + 5)} = \frac{4s^2 + 24s + 20 - 24s - 18}{(s + 1)(s + 5)}
$$

$$
\boxed{\;G(s) = \frac{4s^2 + 2}{s^2 + 6s + 5} = \frac{4s^2 + 2}{(s + 1)(s + 5)}\;}
$$

Poles $-1$, $-5$; zeros from $4s^2 + 2 = 0$: $s = \pm\frac{j}{\sqrt2}$ (on the imaginary axis). Numerator and denominator have the same degree (biproper) because $D\ne0$.

### 1(b) — Step response

**Step 1 — Output in the Laplace domain.** $U(s) = \frac1s$:

$$
Y(s) = G(s)\,\frac1s = \frac{4s^2 + 2}{s(s + 1)(s + 5)}.
$$

**Step 2 — Partial fractions by cover-up** (three distinct real poles, Concepts §4.1):

$$
\frac{4s^2 + 2}{s(s + 1)(s + 5)} = \frac{r_0}{s} + \frac{r_1}{s + 1} + \frac{r_5}{s + 5}
$$

$$
r_0 = \frac{4\cdot0 + 2}{(0 + 1)(0 + 5)} = \frac25,\qquad
r_1 = \frac{4\cdot1 + 2}{(-1)(-1 + 5)} = \frac{6}{-4} = -\frac32,\qquad
r_5 = \frac{4\cdot25 + 2}{(-5)(-5 + 1)} = \frac{102}{20} = \frac{51}{10}.
$$

*Check at $s = 1$:* left $\frac{6}{1\cdot2\cdot6} = \frac12$; right $\frac25 - \frac34 + \frac{51}{60} = \frac{24 - 45 + 51}{60} = \frac12$ ✓.

**Step 3 — Table** ($\frac1s\to1$, $\frac{1}{s + a}\to e^{-at}$):

$$
\boxed{\;y(t) = \Big(\frac25 - \frac32e^{-t} + \frac{51}{10}e^{-5t}\Big)\sigma(t)\;}
$$

**Checks and interpretation.**

- $y(0^+) = \frac25 - \frac32 + \frac{51}{10} = \frac{4 - 15 + 51}{10} = 4 = D$ — the output **jumps** to 4 at $t = 0$: the feedthrough $D = 4$ passes the step straight to the output (Concepts §7.3).
- $y(\infty) = \frac25 = G(0)$.
- Both modes $e^{-t}$ and $e^{-5t}$ decay; $e^{-5t}$ is the fast one that produces the quick drop from 4 just after $t = 0$; $e^{-t}$ dominates afterwards. The drop overshoots: $\dot y = \frac32e^{-t} - \frac{51}{2}e^{-5t} = 0$ gives $e^{4t} = 17$, i.e. a minimum at $t = \frac{\ln17}{4}\approx0.71$ with $y\approx-0.19$ — the output even becomes negative before it rises to $\frac25$. (The zeros $\pm j/\sqrt2$ on the imaginary axis shape this transient.)

*Check:* `python/task1_task2_transfer_function.py` (symbolic + `scipy.signal.step` of the state-space model).

![Task 1(b): step response](python/figures/task1_step.png)

---

## Task 2 — Initial and final value theorem

The input is not stated on the sheet; as in the lecture example (slides 10–13) and Task 1(b) we use a **unit step**, $U(s) = \frac1s$. Then $sY(s) = G(s)$ and (Concepts §6.2)

$$
y(0^+) = \lim_{s\to\infty}sY(s) = \lim_{s\to\infty}G(s),\qquad y(\infty) = \lim_{s\to0}sY(s) = G(0).
$$

### 2(a) — $\ddot y + 3\dot y + 2y = u$

**Transfer function.** Zero initial conditions, replace $\frac{\mathrm{d}^k}{\mathrm{d}t^k}$ by $s^k$:

$$
s^2Y + 3sY + 2Y = U\quad\Longrightarrow\quad \boxed{\;G(s) = \frac{1}{s^2 + 3s + 2} = \frac{1}{(s + 1)(s + 2)}\;}
$$

**Conditions.** Poles $-1$, $-2$ (left half-plane) ⇒ the FVT is allowed; $y(t)$ has no impulse ⇒ the IVT is allowed.

**Initial value:**

$$
y(0^+) = \lim_{s\to\infty}s\cdot\frac{1}{s(s^2 + 3s + 2)} = \lim_{s\to\infty}\frac{1}{s^2 + 3s + 2} = \boxed{0}
$$

**Final value:**

$$
y(\infty) = \lim_{s\to0}s\cdot\frac{1}{s(s^2 + 3s + 2)} = \frac{1}{0 + 0 + 2} = \boxed{\frac12}
$$

**Interpretation.** $y(0^+) = 0$: strictly proper $G$ (numerator degree $0 <$ denominator degree $2$) — no jump. $y(\infty) = \frac12$: at steady state $\ddot y = \dot y = 0$, so $2y = 1$ — you can read it directly off the ODE. (Bonus: $\dot y(0^+) = \lim_{s\to\infty}s\cdot sY(s) = \lim\frac{s}{s^2 + 3s + 2} = 0$ as well — a second-order system needs time to start moving.)

*Check by full inverse transform:* $Y = \frac{1}{s(s + 1)(s + 2)} = \frac{1/2}{s} - \frac{1}{s + 1} + \frac{1/2}{s + 2}$ ⇒ $y(t) = \frac12 - e^{-t} + \frac12e^{-2t}$: $y(0) = 0$ ✓, $y(\infty) = \frac12$ ✓.

### 2(b) — $G(s) = \dfrac{4s^2 + 2}{(s + 1)(s + 5)}$ from Task 1

**Conditions.** Poles $-1$, $-5$ ⇒ FVT allowed. The step response contains a jump but no impulse ⇒ IVT allowed.

**Initial value** — divide numerator and denominator by $s^2$:

$$
y(0^+) = \lim_{s\to\infty}\frac{4s^2 + 2}{s^2 + 6s + 5} = \lim_{s\to\infty}\frac{4 + 2/s^2}{1 + 6/s + 5/s^2} = \boxed{4}
$$

**Final value:**

$$
y(\infty) = G(0) = \frac{0 + 2}{0 + 0 + 5} = \boxed{\frac25}
$$

Both agree with Task 1(b) ✓. $y(0^+) = 4$ is the ratio of the leading coefficients = the feedthrough $D$.

**Caution.** For an **impulse** input the IVT would *not* apply to this system: $Y = G(s)$ is not strictly proper, so $y(t)$ contains $4\delta(t)$ (Concepts §6.3).

---

## Task 3 — Spring–mass–damper system

$$
m\ddot p(t) + d\,v(t) + c\,p(t) = K_FF(t),\qquad v = \dot p,\qquad y = p,\qquad u = F .
$$

Mass $m$, damping coefficient $d$, spring constant $c$, force gain $K_F$ (all positive).

### 3(a) — $\omega_n$ and $\zeta$ (and $K$)

**Step 1 — Normalise.** With $v = \dot p = \dot y$, divide by $m$ so that $\ddot y$ has coefficient 1:

$$
\ddot y + \frac dm\dot y + \frac cm y = \frac{K_F}{m}u .
$$

**Step 2 — Compare with** $\ddot y + 2\zeta\omega_n\dot y + \omega_n^2y = K\omega_n^2u$ (Concepts §11.2):

| coefficient of | given | standard form | result |
|---|---|---|---|
| $y$ | $\frac cm$ | $\omega_n^2$ | $\omega_n = \sqrt{\dfrac cm}$ |
| $\dot y$ | $\frac dm$ | $2\zeta\omega_n$ | $\zeta = \dfrac{d}{2\sqrt{mc}}$ |
| $u$ | $\frac{K_F}{m}$ | $K\omega_n^2$ | $K = \dfrac{K_F}{c}$ |

(Middle row: $\zeta = \frac{d}{2m\omega_n} = \frac{d}{2m}\sqrt{\frac mc} = \frac{d}{2\sqrt{mc}}$. Last row: $K = \frac{K_F}{m\omega_n^2} = \frac{K_F}{m\cdot c/m} = \frac{K_F}{c}$.)

$$
\boxed{\;\omega_n = \sqrt{\frac cm},\qquad \zeta = \frac{d}{2\sqrt{mc}},\qquad K = \frac{K_F}{c},\qquad u = F\;}
$$

**Interpretation.** $\omega_n$: a stiffer spring or a lighter mass oscillates faster. $\zeta$: more damper relative to $\sqrt{mc}$ means less oscillation. $K = K_F/c$: a constant force $F = 1$ compresses the spring until $cp = K_F$, the static deflection.

### 3(b) — Transfer function

Laplace transform with zero initial conditions ($\ddot y\to s^2Y$, $\dot y\to sY$):

$$
(s^2 + 2\zeta\omega_ns + \omega_n^2)Y(s) = K\omega_n^2U(s)
\quad\Longrightarrow\quad
\boxed{\;G(s) = \frac{K\omega_n^2}{s^2 + 2\zeta\omega_ns + \omega_n^2} = \frac{K_F}{ms^2 + ds + c}\;}
$$

(Second form: insert (a), or transform the original equation directly.) Poles:

$$
s_{1,2} = -\zeta\omega_n\pm\omega_n\sqrt{\zeta^2 - 1}.
$$

### 3(c) — Step responses for the three damping cases

In all cases

$$
Y(s) = G(s)\frac1s = \frac{K\omega_n^2}{s\,(s^2 + 2\zeta\omega_ns + \omega_n^2)}.
$$

The residue at $s = 0$ is always $\frac{K\omega_n^2}{\omega_n^2} = K$. Subtracting it:

$$
Y(s) - \frac Ks = \frac{K\omega_n^2 - K(s^2 + 2\zeta\omega_ns + \omega_n^2)}{s(s^2 + 2\zeta\omega_ns + \omega_n^2)} = -K\frac{s + 2\zeta\omega_n}{s^2 + 2\zeta\omega_ns + \omega_n^2}.
\tag{$\ast$}
$$

So $Y(s) = \frac Ks - K\frac{s + 2\zeta\omega_n}{s^2 + 2\zeta\omega_ns + \omega_n^2}$; only the second term differs between the cases.

#### Case $\zeta\in(0, 1)$ — underdamped (complex poles)

**Complete the square:** $s^2 + 2\zeta\omega_ns + \omega_n^2 = (s + \zeta\omega_n)^2 + \omega_n^2(1 - \zeta^2) = (s + \zeta\omega_n)^2 + \omega_d^2$ with $\omega_d = \omega_n\sqrt{1 - \zeta^2}$.

**Rewrite the numerator** as (shifted variable) + constant: $s + 2\zeta\omega_n = (s + \zeta\omega_n) + \zeta\omega_n = (s + \zeta\omega_n) + \frac{\zeta\omega_n}{\omega_d}\cdot\omega_d$.

$$
Y(s) = \frac Ks - K\left[\frac{s + \zeta\omega_n}{(s + \zeta\omega_n)^2 + \omega_d^2} + \frac{\zeta}{\sqrt{1 - \zeta^2}}\cdot\frac{\omega_d}{(s + \zeta\omega_n)^2 + \omega_d^2}\right].
$$

**Table** (damped cosine and sine with $\alpha = \zeta\omega_n$, $\omega_0 = \omega_d$):

$$
\boxed{\;y(t) = K\left[1 - e^{-\zeta\omega_nt}\left(\cos\omega_dt + \frac{\zeta}{\sqrt{1 - \zeta^2}}\sin\omega_dt\right)\right],\qquad \omega_d = \omega_n\sqrt{1 - \zeta^2}\;}
$$

Equivalently (combine $\cos$ and $\sin$; $\sqrt{1 + \frac{\zeta^2}{1 - \zeta^2}} = \frac{1}{\sqrt{1 - \zeta^2}}$): $y(t) = K\Big[1 - \frac{e^{-\zeta\omega_nt}}{\sqrt{1 - \zeta^2}}\sin\big(\omega_dt + \arccos\zeta\big)\Big]$ — the lecture's slide 29 formula with $D = \zeta$, $\omega_0 = \omega_n$.

**Behaviour:** overshoots $K$ (by the factor $e^{-\pi\zeta/\sqrt{1 - \zeta^2}}$, e.g. 53 % for $\zeta = 0.2$) and oscillates with frequency $\omega_d$ inside the envelope $e^{-\zeta\omega_nt}$ before settling at $K$.

#### Case $\zeta = 1$ — critically damped (double pole)

The denominator is a perfect square: $s^2 + 2\omega_ns + \omega_n^2 = (s + \omega_n)^2$. From $(\ast)$, with $s + 2\omega_n = (s + \omega_n) + \omega_n$:

$$
Y(s) = \frac Ks - K\left[\frac{1}{s + \omega_n} + \frac{\omega_n}{(s + \omega_n)^2}\right].
$$

**Table** ($\frac{1}{(s + \omega_n)^2}\to te^{-\omega_nt}$, Concepts §2.2):

$$
\boxed{\;y(t) = K\big[1 - (1 + \omega_nt)\,e^{-\omega_nt}\big]\;}
$$

**Behaviour:** no overshoot, and the fastest response that has none.

#### Case $\zeta\in(1, \infty)$ — overdamped (two distinct real poles)

Poles $s_{1,2} = -\omega_n\big(\zeta\mp\sqrt{\zeta^2 - 1}\big)$, both real and negative (since $\sqrt{\zeta^2 - 1} < \zeta$); note $s_1s_2 = \omega_n^2$. Partial fractions by cover-up:

$$
Y(s) = \frac{K\omega_n^2}{s(s - s_1)(s - s_2)} = \frac Ks + \frac{r_1}{s - s_1} + \frac{r_2}{s - s_2},\qquad
r_1 = \frac{K\omega_n^2}{s_1(s_1 - s_2)} = \frac{Ks_2}{s_1 - s_2},\quad
r_2 = \frac{K\omega_n^2}{s_2(s_2 - s_1)} = -\frac{Ks_1}{s_1 - s_2},
$$

(using $\omega_n^2 = s_1s_2$). **Table:**

$$
\boxed{\;y(t) = K\left[1 + \frac{s_2e^{s_1t} - s_1e^{s_2t}}{s_1 - s_2}\right],\qquad s_{1,2} = -\omega_n\big(\zeta\mp\sqrt{\zeta^2 - 1}\big)\;}
$$

Written out with $\zeta$: $y(t) = K\Big[1 - \frac{1}{2\sqrt{\zeta^2 - 1}}\Big(\big(\zeta + \sqrt{\zeta^2 - 1}\big)e^{s_1t} - \big(\zeta - \sqrt{\zeta^2 - 1}\big)e^{s_2t}\Big)\Big]$.

**Behaviour:** no overshoot, but sluggish: $s_1$ lies close to $0$, so $e^{s_1t}$ decays slowly — the more damping, the slower.

**Checks for all three cases:** $y(0) = 0$ and $\dot y(0) = 0$ (e.g. overdamped: $1 + \frac{s_2 - s_1}{s_1 - s_2} = 0$ and $\frac{s_1s_2 - s_1s_2}{s_1 - s_2} = 0$), and $y(\infty) = K = G(0)$ by the FVT. The script also verifies that each formula solves the ODE.

*Check:* `python/task3_second_order.py`.

![Task 3(c): step responses for the three damping cases](python/figures/task3_step_cases.png)

---

## Task 4 — Poles and zeros

### 4(a) — $G_1(s) = \dfrac{s + 1}{(s + 2)^2}$, $\;G_2(s) = \dfrac{1 - s}{(s + 2)^2}$

#### i) Poles and zeros

| | zeros (numerator $= 0$) | poles (denominator $= 0$) |
|---|---|---|
| $G_1$ | $s = -1$ (left half-plane) | $s = -2$ (double) |
| $G_2$ | $s = +1$ (**right** half-plane) | $s = -2$ (double) |

Same poles ⇒ same modes ($e^{-2t}$ and $te^{-2t}$). The zeros differ in sign ⇒ different transients. $G_2$ is **non-minimum phase** (Concepts §10.2).

#### ii) Step responses

**$G_1$.** $Y_1 = \frac{s + 1}{s(s + 2)^2} = \frac{r_0}{s} + \frac{r_1}{s + 2} + \frac{r_2}{(s + 2)^2}$ (repeated pole, Concepts §4.2):

- $r_0 = \Big[\frac{s + 1}{(s + 2)^2}\Big]_{s=0} = \frac14$
- $r_2 = \Big[\frac{s + 1}{s}\Big]_{s=-2} = \frac{-1}{-2} = \frac12$
- $r_1 = \frac{\mathrm{d}}{\mathrm{d}s}\Big[\frac{s + 1}{s}\Big]_{s=-2} = \frac{\mathrm{d}}{\mathrm{d}s}\Big[1 + \frac1s\Big]_{s=-2} = \Big[-\frac{1}{s^2}\Big]_{s=-2} = -\frac14$

$$
\boxed{\;y_1(t) = \Big(\frac14 - \frac14e^{-2t} + \frac12te^{-2t}\Big)\sigma(t)\;}
$$

**$G_2$.** $Y_2 = \frac{1 - s}{s(s + 2)^2}$:

- $r_0 = \frac{1}{4}$
- $r_2 = \Big[\frac{1 - s}{s}\Big]_{s=-2} = \frac{3}{-2} = -\frac32$
- $r_1 = \frac{\mathrm{d}}{\mathrm{d}s}\Big[\frac1s - 1\Big]_{s=-2} = -\frac14$

$$
\boxed{\;y_2(t) = \Big(\frac14 - \frac14e^{-2t} - \frac32te^{-2t}\Big)\sigma(t)\;}
$$

**Checks.** Both: $y(0) = \frac14 - \frac14 = 0$ (strictly proper ✓) and $y(\infty) = \frac14 = G(0)$ (FVT ✓).

**Comparison** (figure below):

| | initial slope $\dot y(0^+) = \lim_{s\to\infty}sG(s)$ | extremum ($\dot y = 0$) | shape |
|---|---|---|---|
| $y_1$ | $+1$ | $\dot y_1 = e^{-2t}(1 - t) = 0$ at $t = 1$: $y_1(1) = \frac14 + \frac14e^{-2}\approx0.284$ | **overshoot** of 14 % |
| $y_2$ | $-1$ | $\dot y_2 = e^{-2t}(3t - 1) = 0$ at $t = \frac13$: $y_2(\frac13) = \frac14 - \frac34e^{-2/3}\approx-0.135$ | **undershoot**: first goes negative |

(Derivatives: $\dot y_1 = \frac12e^{-2t} + \frac12e^{-2t} - te^{-2t}$; $\dot y_2 = \frac12e^{-2t} - \frac32e^{-2t} + 3te^{-2t}$.)

**Why.** Write the numerator as derivative action: $G_1$ corresponds to $\ddot y + 4\dot y + 4y = \dot u + u$, $G_2$ to $\ddot y + 4\dot y + 4y = -\dot u + u$. At the step, $\dot u$ is a huge positive spike; with $+\dot u$ the output is kicked upwards (fast rise, overshoot although the poles are real), with $-\dot u$ it is kicked **downwards** first — the typical inverse response of a right-half-plane zero.

#### iii) $G_3(s) = G_1(s)e^{-s}$

$e^{-s} = e^{-sT}$ with $T = 1$ is a **pure time delay of 1 s** (Concepts §3.2): $Y_3(s) = e^{-s}Y_1(s)$, so

$$
\boxed{\;y_3(t) = y_1(t - 1)\,\sigma(t - 1) = \begin{cases}0, & t < 1\\[2pt] \frac14 - \frac14e^{-2(t-1)} + \frac12(t - 1)e^{-2(t-1)}, & t\ge1\end{cases}\;}
$$

Identical shape to $y_1$ (same overshoot $0.284$, now at $t = 2$), shifted right by one second. The delay adds no poles or zeros; it is a "dead time" (e.g. transport through a pipe).

*Check:* `python/task4_poles_zeros.py`.

![Task 4(a): step responses of G1, G2, G3](python/figures/task4a_step.png)

### 4(b) — $G(s) = \dfrac{s - 1}{s^2 - 3s + 4}$

**Step 1 — Zeros and poles.**

- Zero: $s - 1 = 0$ ⇒ $s = 1$ (right half-plane).
- Poles: $s^2 - 3s + 4 = 0$ ⇒ $s = \frac{3\pm\sqrt{9 - 16}}{2} = \frac32\pm j\frac{\sqrt7}{2}$.

Both poles have **positive real part** $\frac32$ ⇒ the system is **unstable**; the response will be a growing oscillation with frequency $\frac{\sqrt7}{2}\approx1.32$ rad/s and envelope $e^{3t/2}$.

**Step 2 — Output in the Laplace domain.**

$$
Y(s) = \frac{s - 1}{s(s^2 - 3s + 4)}.
$$

**Step 3 — Partial fractions.** Real pole by cover-up: $r_0 = \Big[\frac{s - 1}{s^2 - 3s + 4}\Big]_{s=0} = -\frac14$. Subtract it to get the quadratic part (Concepts §4.3):

$$
Y(s) + \frac{1}{4s} = \frac{4(s - 1) + (s^2 - 3s + 4)}{4s(s^2 - 3s + 4)} = \frac{s^2 + s}{4s(s^2 - 3s + 4)} = \frac{s + 1}{4(s^2 - 3s + 4)}.
$$

$$
Y(s) = -\frac{1}{4s} + \frac14\cdot\frac{s + 1}{s^2 - 3s + 4}.
$$

**Step 4 — Complete the square and match the table.** $s^2 - 3s + 4 = \big(s - \frac32\big)^2 + \frac74 = \big(s - \frac32\big)^2 + \omega^2$, $\omega = \frac{\sqrt7}{2}$. Numerator: $s + 1 = \big(s - \frac32\big) + \frac52 = \big(s - \frac32\big) + \frac{5}{\sqrt7}\omega$ (since $\frac52 = \frac{5}{\sqrt7}\cdot\frac{\sqrt7}{2}$). With $\alpha = -\frac32$ in the damped pairs:

$$
\frac{s + 1}{(s - \frac32)^2 + \omega^2}\ \longrightarrow\ e^{3t/2}\Big(\cos\omega t + \frac{5}{\sqrt7}\sin\omega t\Big).
$$

**Step 5 — Result.**

$$
\boxed{\;y(t) = \left[-\frac14 + \frac14e^{3t/2}\left(\cos\frac{\sqrt7}{2}t + \frac{5}{\sqrt7}\sin\frac{\sqrt7}{2}t\right)\right]\sigma(t)\;}
$$

*Checks:* $y(0) = -\frac14 + \frac14 = 0$ ✓ (strictly proper). $\dot y(0^+) = \lim_{s\to\infty}sG(s) = 1$, and from the formula $\frac14\big(\frac32 + \frac{5}{\sqrt7}\cdot\frac{\sqrt7}{2}\big) = \frac14\cdot4 = 1$ ✓.

**Step 6 — Behaviour as $t\to\infty$.** The bracket $\cos + \frac{5}{\sqrt7}\sin$ has amplitude $\sqrt{1 + \frac{25}{7}} = \frac{4\sqrt2}{\sqrt7}$, so

$$
y(t) = -\frac14 + \sqrt{\tfrac27}\,e^{3t/2}\sin\big(\omega t + \varphi\big),\qquad \tan\varphi = \frac{\sqrt7}{5}.
$$

The output **oscillates with exponentially growing amplitude** $\sqrt{2/7}\,e^{1.5t}$ (it doubles roughly every $0.46$ s) — it is unbounded and has **no** final value. This is caused by the right-half-plane poles; the right-half-plane zero only affects the transient.

**Trap — the final value theorem does not apply.** Blindly using it would give $y(\infty) = G(0) = \frac{-1}{4} = -\frac14$, a finite but **wrong** answer: the FVT requires all poles of $sY(s) = G(s)$ in the left half-plane (Concepts §6.3). The $-\frac14$ is only the constant around which the exploding oscillation swings.

*Check:* `python/task4_poles_zeros.py` (formula vs. `scipy.signal.step`).

![Task 4(b): unstable step response](python/figures/task4b_step.png)

---

## Summary of results

- **Task 1:** $G(s) = \frac{4s^2 + 2}{(s + 1)(s + 5)}$; step response $y(t) = \frac25 - \frac32e^{-t} + \frac{51}{10}e^{-5t}$ (jumps to $4 = D$ at $t = 0^+$).
- **Task 2:** (a) $G = \frac{1}{s^2 + 3s + 2}$, $y(0^+) = 0$, $y(\infty) = \frac12$; (b) $y(0^+) = 4$, $y(\infty) = \frac25$ (unit-step input).
- **Task 3:** $\omega_n = \sqrt{c/m}$, $\zeta = \frac{d}{2\sqrt{mc}}$, $K = K_F/c$; $G = \frac{K\omega_n^2}{s^2 + 2\zeta\omega_ns + \omega_n^2} = \frac{K_F}{ms^2 + ds + c}$; step responses: $K\big[1 - e^{-\zeta\omega_nt}(\cos\omega_dt + \frac{\zeta}{\sqrt{1-\zeta^2}}\sin\omega_dt)\big]$ ($\zeta < 1$), $K[1 - (1 + \omega_nt)e^{-\omega_nt}]$ ($\zeta = 1$), $K\big[1 + \frac{s_2e^{s_1t} - s_1e^{s_2t}}{s_1 - s_2}\big]$ ($\zeta > 1$).
- **Task 4(a):** $G_1$: zero $-1$, $G_2$: zero $+1$, both double pole $-2$; $y_1 = \frac14 - \frac14e^{-2t} + \frac12te^{-2t}$ (overshoot), $y_2 = \frac14 - \frac14e^{-2t} - \frac32te^{-2t}$ (undershoot), $y_3(t) = y_1(t - 1)\sigma(t - 1)$.
- **Task 4(b):** zero $1$, poles $\frac32\pm j\frac{\sqrt7}{2}$; $y(t) = -\frac14 + \frac14e^{3t/2}\big(\cos\frac{\sqrt7}{2}t + \frac{5}{\sqrt7}\sin\frac{\sqrt7}{2}t\big)$ — unbounded growing oscillation; the FVT is not applicable.
