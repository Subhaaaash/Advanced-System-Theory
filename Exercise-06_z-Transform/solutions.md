---
title: "Exercise 6 — Step-by-Step Solutions"
subtitle: "Advanced System Theory · z-Transform"
---

# Exercise 6 — Step-by-Step Solutions

**Course:** Advanced System Theory (Paderborn University, Automatic Control Group RAT, Prof. Dr. Erdal Kayacan)
**Covers:** Task 1 (a–c), Task 2 (a–d), Task 3 (a–c)
**Checking:** no official solution was available when this was written. Every result is verified by the scripts in [`python/`](python/) — symbolic z-transforms and partial fractions (SymPy), and comparison with the sample-by-sample iteration of each difference equation.

Every step is written out. References like "Concepts §4.3" point to [`concepts.md`](concepts.md). Notation as in the lecture: $\mathcal{Z}\{\delta[k]\} = 1$, $\mathcal{Z}\{\sigma[k]\} = \frac{1}{1 - z^{-1}}$, $\mathcal{Z}\{\alpha^k\sigma[k]\} = \frac{1}{1 - \alpha z^{-1}}$; zero initial conditions unless stated otherwise. The sheet's convention: $h[k]$ impulse response, $y = h * u$ with zero initial state.

---

## Contents

- [Task 1 — Block diagram representation of systems](#task-1--block-diagram-representation-of-systems)
- [Task 2 — Bilinear transform vs. forward Euler](#task-2--bilinear-transform-vs-forward-euler)
- [Task 3 — Discrete transfer function](#task-3--discrete-transfer-function)
- [Summary of results](#summary-of-results)

---

## Task 1 — Block diagram representation of systems

### 1(a) — Modulator in one branch, two LTI systems in parallel

**The diagram.** The input $u[k]$ splits at a branch point:

- **upper branch:** $u[k]$ is multiplied by the sequence $(-1)^k$, then passes through the system $h_2[k]$; the result is $y_1[k]$;
- **lower branch:** $u[k]$ passes through the system $h_1[k]$; the result is $y_2[k]$;
- the summing junction adds both: $y[k] = y_1[k] + y_2[k]$.

**Step 1 — Name the modulated signal.** Call the output of the multiplier

$$
v[k] = (-1)^ku[k] .
$$

**Step 2 — Output of each LTI block.** An LTI system with impulse response $h$ and zero initial state answers its input with the convolution (Week 4; sheet introduction):

$$
y_1[k] = v[k] * h_2[k] = \sum_{j}h_2[k - j]\,v[j] = \sum_{j}h_2[k - j]\,(-1)^ju[j],\qquad
y_2[k] = u[k] * h_1[k] = \sum_{j}h_1[k - j]\,u[j] .
$$

**Step 3 — Add at the junction.**

$$
\boxed{\;y[k] = y_1[k] + y_2[k] = \Big[(-1)^ku[k]\Big] * h_2[k] + u[k] * h_1[k]\;}
$$

This is the expression to be verified ✓. (Convolution is commutative, $v * h_2 = h_2 * v$, so the order inside each term does not matter.)

**Step 4 — Read the bracket correctly.** The square bracket means: **first** modulate, **then** convolve. The sign $(-1)^j$ sits on the input sample $u[j]$ inside the sum, not on the output. In general

$$
\Big[(-1)^ku[k]\Big] * h_2[k] = \sum_j h_2[k - j](-1)^ju[j]\ \ne\ (-1)^k\sum_jh_2[k - j]u[j] = (-1)^k\big(u * h_2\big)[k] .
$$

*Example:* $h_2 = \sigma$ (accumulator), $u = \sigma$. Left: $\sum_{j=0}^{k}(-1)^j = 1, 0, 1, 0, \dots$ Right: $(-1)^k(k + 1) = 1, -2, 3, -4, \dots$ — different.

**Step 5 — z-domain view (Concepts §3.4).** The scaling rule with $a = -1$ gives $\mathcal{Z}\{(-1)^ku[k]\} = U(-z)$, so

$$
Y(z) = H_2(z)\,U(-z) + H_1(z)\,U(z) .
$$

**Remark — the whole system is not time-invariant.** Because of the multiplier, there is **no** single transfer function $G(z) = Y(z)/U(z)$ (Concepts §6.3). *Test:* $u = \delta[k]$ gives $y = h_2[k] + h_1[k]$; the shifted input $u = \delta[k - 1]$ gives $v = (-1)^1\delta[k - 1] = -\delta[k - 1]$ and $y = -h_2[k - 1] + h_1[k - 1]$, which is **not** the first response shifted by one step. The system is linear (each branch is), but time-varying.

### 1(b) — Feedforward branch into a summing junction, then $h_2$

**The diagram.** $u[k]$ splits: one path goes straight to the summing junction, the other through $h_1[k]$ into the same junction. The junction output is the input of $h_2[k]$, whose output is $y[k]$.

**Step 1 — Transfer functions of the blocks** (Concepts §2):

$$
h_1[k] = \beta\,\delta[k - 1]\ \Longrightarrow\ H_1(z) = \beta z^{-1},\qquad
h_2[k] = \alpha^k\sigma[k]\ \Longrightarrow\ H_2(z) = \frac{1}{1 - \alpha z^{-1}} = \frac{z}{z - \alpha}\quad(\lvert z\rvert > \lvert\alpha\rvert).
$$

($h_1$ is a delay by one step with gain $\beta$: $h_1 * u = \beta u[k - 1]$.)

**Step 2 — Junction.** Call its output $w$. It adds the direct path and the $h_1$ path (a **parallel** connection, Concepts §6.2):

$$
W(z) = U(z) + H_1(z)U(z) = \big(1 + H_1(z)\big)U(z) .
$$

**Step 3 — Series with $h_2$.**

$$
Y(z) = H_2(z)W(z) = H_2(z)\big(1 + H_1(z)\big)U(z) .
$$

**Step 4 — Result.**

$$
\boxed{\;G(z) = \frac{Y(z)}{U(z)} = \big(1 + \beta z^{-1}\big)\frac{1}{1 - \alpha z^{-1}} = \frac{1 + \beta z^{-1}}{1 - \alpha z^{-1}} = \frac{z + \beta}{z - \alpha}\;}
$$

One pole at $z = \alpha$, one zero at $z = -\beta$; ROC $\lvert z\rvert > \lvert\alpha\rvert$.

**Interpretation and checks.**

- *Difference equation* (Concepts §5.4): $(1 - \alpha z^{-1})Y = (1 + \beta z^{-1})U\Rightarrow y[k] = \alpha y[k - 1] + u[k] + \beta u[k - 1]$.
- *Impulse response* (linearity + delay pair): $g[k] = \alpha^k\sigma[k] + \beta\alpha^{k - 1}\sigma[k - 1]$, so $g[0] = 1$, $g[1] = \alpha + \beta$. Iterating the difference equation with $u = \delta$: $y[0] = 1$, $y[1] = \alpha\cdot1 + 0 + \beta = \alpha + \beta$ ✓.
- *Special case* $\beta = -\alpha$: the zero cancels the pole and $G = 1$ — the system passes the input through unchanged.

### 1(c) — Two delay chains: transfer function and step response with initial conditions

**Step 1 — Read the diagram node by node (Concepts §6.4).**

*Left part (feedforward, input side).* The input is first multiplied by $\frac14$; call the result $v[k] = \frac14u[k]$. $v$ enters a chain of two delays, so the chain nodes carry $v[k - 1]$ and $v[k - 2]$.

- First summing junction: adds $v[k]$ (the lower straight path) and $v[k - 1]$ (tapped after the first $z^{-1}$).
- Second summing junction: adds that sum and $-1\cdot v[k - 2]$ (output of the second $z^{-1}$, through the gain $-1$). Its output is $Q$:

$$
q[k] = v[k] + v[k - 1] - v[k - 2] = \tfrac14\big(u[k] + u[k - 1] - u[k - 2]\big).
$$

*Right part (feedback, output side).* The output $y[k]$ is fed back into a chain of two delays drawn from right to left: the node after the first $z^{-1}$ carries $y[k - 1]$, the node after the second carries $y[k - 2]$.

- $y[k - 2]$ goes through the gain $-\frac14$ into the third junction, which adds it to $q[k]$.
- $y[k - 1]$ goes through the gain $-\frac12$ into the fourth junction, whose output is $y[k]$:

$$
y[k] = q[k] - \tfrac14y[k - 2] - \tfrac12y[k - 1].
$$

**Step 2 — One difference equation.** Insert $q$ and sort:

$$
\boxed{\;y[k] + \tfrac12y[k - 1] + \tfrac14y[k - 2] = \tfrac14\big(u[k] + u[k - 1] - u[k - 2]\big)\;}
$$

**Step 3 — Transform with initial conditions (Concepts §3.3).** The input is causal ($u[-1] = u[-2] = 0$), so the right side transforms with zero initial conditions. For $y$ we keep $y[-1]$ and $y[-2]$:

$$
\mathcal{Z}\{y[k - 1]\} = z^{-1}Y + y[-1],\qquad \mathcal{Z}\{y[k - 2]\} = z^{-2}Y + z^{-1}y[-1] + y[-2] .
$$

Insert:

$$
Y + \tfrac12\big(z^{-1}Y + y[-1]\big) + \tfrac14\big(z^{-2}Y + z^{-1}y[-1] + y[-2]\big) = \tfrac14\big(1 + z^{-1} - z^{-2}\big)U .
$$

Collect the $Y$ terms on the left and move the initial-condition terms to the right:

$$
\Big(1 + \tfrac12z^{-1} + \tfrac14z^{-2}\Big)Y(z) = \tfrac14\big(1 + z^{-1} - z^{-2}\big)U(z) - \tfrac12y[-1] - \tfrac14y[-2] - \tfrac14y[-1]z^{-1} .
$$

**Step 4 — Total z-domain output (general form).**

$$
\boxed{\;Y(z) = \underbrace{\frac{\frac14\big(1 + z^{-1} - z^{-2}\big)}{1 + \frac12z^{-1} + \frac14z^{-2}}}_{G(z)}\,U(z)\ \ \underbrace{-\ \frac{\frac12y[-1] + \frac14y[-2] + \frac14y[-1]z^{-1}}{1 + \frac12z^{-1} + \frac14z^{-2}}}_{\text{natural response}}\;}
$$

The first term is the forced (zero-state) response with transfer function $G(z) = \frac{\frac14(z^2 + z - 1)}{z^2 + \frac12z + \frac14}$; the second is the natural (zero-input) response caused by the initial conditions (Concepts §7.1).

**Step 5 — Insert the given data.** $y[-1] = 1$, $y[-2] = -1$: $-\frac12\cdot1 - \frac14\cdot(-1) - \frac14\cdot1\cdot z^{-1} = -\frac14 - \frac14z^{-1}$. Step input: $U(z) = \frac{1}{1 - z^{-1}}$. With the abbreviation $D(z^{-1}) = 1 + \frac12z^{-1} + \frac14z^{-2}$:

$$
Y(z) = \frac{\frac14\big(1 + z^{-1} - z^{-2}\big)}{(1 - z^{-1})\,D} - \frac{\frac14\big(1 + z^{-1}\big)}{D} .
$$

**Step 6 — Poles.** $D$ has no real roots ($z^2 + \frac12z + \frac14$ has discriminant $\frac14 - 1 < 0$). Match it with the table denominator $1 - 2a\cos(\varepsilon_0)z^{-1} + a^2z^{-2}$ (Concepts §4.3):

$$
a^2 = \tfrac14\Rightarrow a = \tfrac12,\qquad -2a\cos\varepsilon_0 = \tfrac12\Rightarrow\cos\varepsilon_0 = -\tfrac12\Rightarrow\varepsilon_0 = \tfrac{2\pi}{3},\quad\sin\varepsilon_0 = \tfrac{\sqrt3}{2} .
$$

Poles $z = \frac12e^{\pm j2\pi/3} = -\frac14\pm j\frac{\sqrt3}{4}$, inside the unit circle, plus the step's pole at $z = 1$.

**Step 7 — Partial fractions of the forced part.** Write $w = z^{-1}$:

$$
\frac{\frac14(1 + w - w^2)}{(1 - w)D} = \frac{A}{1 - w} + \frac{B + Cw}{D}
\quad\Longleftrightarrow\quad
\tfrac14\big(1 + w - w^2\big) = A\big(1 + \tfrac12w + \tfrac14w^2\big) + (B + Cw)(1 - w).
$$

- Cover-up for $A$ ($w = 1$): $A = \frac{\frac14(1 + 1 - 1)}{1 + \frac12 + \frac14} = \frac{1/4}{7/4} = \frac17$.
- Constant term: $\frac14 = A + B\Rightarrow B = \frac14 - \frac17 = \frac{3}{28}$.
- $w^2$ term: $-\frac14 = \frac14A - C\Rightarrow C = \frac{1}{28} + \frac14 = \frac{8}{28} = \frac27$.
- Check with the $w$ term: $\frac14 \overset{?}{=} \frac12A + C - B = \frac{2}{28} + \frac{8}{28} - \frac{3}{28} = \frac{7}{28} = \frac14$ ✓.

**Step 8 — Add the natural part.** It has the same denominator: $-\frac14(1 + w) = -\frac{7}{28} - \frac{7}{28}w$. So

$$
Y(z) = \frac{1/7}{1 - z^{-1}} + \frac{P + Qz^{-1}}{D},\qquad P = \frac{3}{28} - \frac{7}{28} = -\frac17,\quad Q = \frac{8}{28} - \frac{7}{28} = \frac{1}{28} .
$$

**Step 9 — Match the table (Concepts §4.3).** $\frac{P + Qz^{-1}}{D} = c_1\frac{1 - a\cos(\varepsilon_0)z^{-1}}{D} + c_2\frac{a\sin(\varepsilon_0)z^{-1}}{D}$ with $a\cos\varepsilon_0 = -\frac14$, $a\sin\varepsilon_0 = \frac{\sqrt3}{4}$:

$$
c_1 = P = -\frac17,\qquad c_2 = \frac{Q + Pa\cos\varepsilon_0}{a\sin\varepsilon_0} = \frac{\frac{1}{28} + \frac{1}{28}}{\frac{\sqrt3}{4}} = \frac{1}{14}\cdot\frac{4}{\sqrt3} = \frac{2}{7\sqrt3} .
$$

**Step 10 — Step response.**

$$
\boxed{\;y[k] = \left[\frac17 - \frac17\Big(\frac12\Big)^k\cos\Big(\frac{2\pi}{3}k\Big) + \frac{2}{7\sqrt3}\Big(\frac12\Big)^k\sin\Big(\frac{2\pi}{3}k\Big)\right]\sigma[k]\;}
$$

**Checks.**

- *Iteration* from $y[-1] = 1$, $y[-2] = -1$ with $y[k] = \frac14(u[k] + u[k - 1] - u[k - 2]) - \frac12y[k - 1] - \frac14y[k - 2]$:
  - $y[0] = \frac14(1) - \frac12(1) - \frac14(-1) = 0$; formula: $\frac17 - \frac17 + 0 = 0$ ✓
  - $y[1] = \frac14(2) - 0 - \frac14(1) = \frac14$; formula: $\frac17 - \frac17\cdot\frac12\cdot(-\frac12) + \frac{2}{7\sqrt3}\cdot\frac12\cdot\frac{\sqrt3}{2} = \frac{4 + 1 + 2}{28} = \frac14$ ✓
  - $y[2] = \frac14(1) - \frac18 - 0 = \frac18$; formula: $\frac17 + \frac{1}{56} - \frac{1}{28} = \frac18$ ✓
- *Final value* (Concepts §8): the poles of $D$ have $\lvert z\rvert = \frac12 < 1$, so the FVT applies: $y[\infty] = G(1) = \frac{\frac14(1 + 1 - 1)}{1 + \frac12 + \frac14} = \frac17$ ✓. The initial conditions do not affect the final value — the natural response dies out.
- *Shape:* the mode $\big(\frac12\big)^k$ halves every step and rotates by $120°$ per step, so the response settles within a few steps with a small ripple of period 3.

**Natural and forced parts separately** (useful to see what the initial conditions do):

$$
y_{\text{forced}}[k] = \frac17 + \Big(\frac12\Big)^k\Big[\frac{3}{28}\cos\frac{2\pi k}{3} + \frac{29}{28\sqrt3}\sin\frac{2\pi k}{3}\Big],\qquad
y_{\text{natural}}[k] = -\Big(\frac12\Big)^k\Big[\frac14\cos\frac{2\pi k}{3} + \frac{\sqrt3}{4}\sin\frac{2\pi k}{3}\Big].
$$

($y_{\text{forced}}[0] = \frac14$ is the response with $y[-1] = y[-2] = 0$; $y_{\text{natural}}[0] = -\frac12y[-1] - \frac14y[-2] = -\frac14$ ✓; their sum is the boxed result.)

*Check:* `python/task1_block_diagrams.py` (symbolic $Y(z)$, inverse transform, iteration).

![Task 1(c): step response with initial conditions](python/figures/task1c_step_response.png)

---

## Task 2 — Bilinear transform vs. forward Euler

$$
H_1(s) = \frac{1}{s + 1},\qquad H_2(s) = \frac{1}{s - 1},\qquad H_3(s) = \frac1s,\qquad H_4(s) = \frac{1}{s^2 + 1} .
$$

### 2(a) — Poles in the s-plane

Set each denominator to zero:

| System | Denominator | Pole(s) | Location (Note: the open left half-plane excludes the imaginary axis) |
|---|---|---|---|
| $H_1$ | $s + 1$ | $s = -1$ | open left half-plane — stable |
| $H_2$ | $s - 1$ | $s = +1$ | open right half-plane — unstable |
| $H_3$ | $s$ | $s = 0$ | on the imaginary axis — integrator (marginal) |
| $H_4$ | $s^2 + 1$ | $s = \pm j$ | on the imaginary axis — undamped oscillator (marginal) |

### 2(b) — Discretized transfer functions

**Forward Euler, $s\to\frac{z - 1}{T_s}$.** Substitute and multiply numerator and denominator by $T_s$ (by $T_s^2$ for $H_4$):

$$
H_1^{\text{E}}(z) = \frac{1}{\frac{z - 1}{T_s} + 1} = \frac{T_s}{z - 1 + T_s},\qquad
H_2^{\text{E}}(z) = \frac{T_s}{z - 1 - T_s},
$$

$$
H_3^{\text{E}}(z) = \frac{T_s}{z - 1},\qquad
H_4^{\text{E}}(z) = \frac{T_s^2}{(z - 1)^2 + T_s^2} .
$$

**Bilinear, $s\to\frac{2}{T_s}\frac{z - 1}{z + 1}$.** Substitute and multiply numerator and denominator by $T_s(z + 1)$ (by $T_s^2(z + 1)^2$ for $H_4$):

$$
H_1^{\text{B}}(z) = \frac{1}{\frac{2}{T_s}\frac{z - 1}{z + 1} + 1} = \frac{T_s(z + 1)}{2(z - 1) + T_s(z + 1)} = \frac{T_s(z + 1)}{(2 + T_s)z - (2 - T_s)},
$$

$$
H_2^{\text{B}}(z) = \frac{T_s(z + 1)}{(2 - T_s)z - (2 + T_s)},\qquad
H_3^{\text{B}}(z) = \frac{T_s(z + 1)}{2(z - 1)},\qquad
H_4^{\text{B}}(z) = \frac{T_s^2(z + 1)^2}{4(z - 1)^2 + T_s^2(z + 1)^2} .
$$

Every bilinear result has zeros at $z = -1$ (from the factor $z + 1$); the Euler results have none.

**Pole formulas** (Concepts §10.4) — each continuous pole $p$ moves to

$$
z_{\text{E}} = 1 + pT_s,\qquad z_{\text{B}} = \frac{2 + pT_s}{2 - pT_s},\qquad z_{\text{exact}} = e^{pT_s} .
$$

*Check for $H_4^{\text{B}}$:* the denominator is $(4 + T_s^2)z^2 - 2(4 - T_s^2)z + (4 + T_s^2)$; its roots are $\frac{2\pm jT_s}{2\mp jT_s}$, i.e. $z_{\text{B}}$ with $p = \pm j$ ✓.

### 2(c) — Pole locations for $T_s = 0.5$ and $T_s = 3$

Insert $p$ and $T_s$ into the three formulas.

**$T_s = 0.5$:**

| System | $p$ | Forward Euler $1 + pT_s$ | Bilinear $\frac{2 + pT_s}{2 - pT_s}$ | Exact $e^{pT_s}$ |
|---|---|---|---|---|
| $H_1$ | $-1$ | $0.5$ | $\frac{1.5}{2.5} = 0.6$ | $e^{-0.5} = 0.607$ |
| $H_2$ | $+1$ | $1.5$ | $\frac{2.5}{1.5} = 1.667$ | $e^{0.5} = 1.649$ |
| $H_3$ | $0$ | $1$ | $1$ | $1$ |
| $H_4$ | $\pm j$ | $1\pm0.5j$, $\lvert z\rvert = 1.118$ | $0.882\pm0.471j$, $\lvert z\rvert = 1$ | $0.878\pm0.479j$, $\lvert z\rvert = 1$ |

**$T_s = 3$:**

| System | $p$ | Forward Euler | Bilinear | Exact |
|---|---|---|---|---|
| $H_1$ | $-1$ | $1 - 3 = -2$ | $\frac{-1}{5} = -0.2$ | $e^{-3} = 0.050$ |
| $H_2$ | $+1$ | $4$ | $\frac{5}{-1} = -5$ | $e^{3} = 20.09$ |
| $H_3$ | $0$ | $1$ | $1$ | $1$ |
| $H_4$ | $\pm j$ | $1\pm3j$, $\lvert z\rvert = \sqrt{10} = 3.162$ | $-0.385\pm0.923j$, $\lvert z\rvert = 1$ | $-0.990\pm0.141j$, $\lvert z\rvert = 1$ |

*How the complex values come about:* bilinear for $H_4$, $T_s = 0.5$: $\frac{2 + 0.5j}{2 - 0.5j} = \frac{(2 + 0.5j)^2}{4 + 0.25} = \frac{3.75 + 2j}{4.25} = 0.882 + 0.471j$. For $T_s = 3$: $\frac{(2 + 3j)^2}{13} = \frac{-5 + 12j}{13} = -0.385 + 0.923j$. Exact: $e^{\pm j0.5} = \cos0.5\pm j\sin0.5$, $e^{\pm3j} = \cos3\pm j\sin3$.

**Comparison with the exact mapping.**

- For $T_s = 0.5$ both approximations are close to $e^{pT_s}$; the bilinear transform is the closer one for $H_1$, $H_2$ and $H_4$ (it is second-order accurate, Euler only first-order).
- For $T_s = 3$ ($\lvert p\rvert T_s = 3$ is not small) both are far off. Euler's $H_1$ pole jumps to $-2$; bilinear gives $-0.2$ (inside the unit circle, but **negative**, so the discrete mode alternates in sign, while the true sampled mode $0.05^k$ does not). For $H_4$, the bilinear pole angle is $2\arctan\frac{T_s}{2} = 1.97$ rad instead of the exact $T_s\cdot1 = 3$ rad — **frequency warping**.
- $H_3$: the integrator pole $s = 0$ maps to $z = 1$ for every method and every $T_s$ (all three formulas give $1$ at $p = 0$).

### 2(d) — Inside, on, or outside the unit circle?

| System (s-plane) | Forward Euler | Bilinear | Exact |
|---|---|---|---|
| $H_1$, stable | inside for $T_s = 0.5$; **outside** for $T_s = 3$ | inside for both | inside |
| $H_2$, unstable | outside | outside | outside |
| $H_3$, pole at $0$ | on ($z = 1$) | on | on |
| $H_4$, poles on the imaginary axis | **outside** for both | on | on |

**Observations.**

1. **The bilinear transform preserves the stability classification** for every sampling time: open left half-plane → inside, imaginary axis → on, open right half-plane → outside the unit circle — exactly like the exact mapping $z = e^{sT_s}$ (Concepts §10.3).
2. **Forward Euler does not.** It maps the left half-plane to $\operatorname{Re}z < 1$, not to the unit disk. A stable pole lands inside only if $\lvert1 + pT_s\rvert < 1$; for $p = -1$ that requires $T_s < 2$. So $H_1$ becomes **unstable** for $T_s = 3$ (pole $-2$, an alternating growing mode $(-2)^k$).
3. Euler moves imaginary-axis poles **outside**: $\lvert1\pm jT_s\rvert = \sqrt{1 + T_s^2} > 1$ for every $T_s > 0$. The undamped oscillator $H_4$ becomes an unstable, growing oscillation — even for small $T_s$, only more slowly.
4. Unstable poles stay unstable with both methods ($H_2$). Bilinear even produces a negative pole for $T_s > 2$ (at $T_s = 2$ the pole passes through $z = \infty$).
5. Accuracy: both approximations agree with $e^{pT_s}$ only for small $\lvert p\rvert T_s$. Bilinear's price is frequency warping and extra zeros at $z = -1$; Euler's price is possible loss of stability.

*Check:* `python/task2_euler_vs_bilinear.py` (pole tables, symbolic substitution, figure).

![Task 2: pole locations in the z-plane](python/figures/task2_pole_map.png)

---

## Task 3 — Discrete transfer function

(In this task $x[n]$ is the **input** and $y[n]$ the output; $n$ is the time index.)

### 3(a) — $y[n] - 0.4y[n - 1] - 0.45y[n - 2] = x[n] + 2x[n - 1]$

**Step 1 — Transform with zero initial conditions** (Concepts §5.1, replace $[n - i]\to z^{-i}$):

$$
Y(z)\big(1 - 0.4z^{-1} - 0.45z^{-2}\big) = X(z)\big(1 + 2z^{-1}\big).
$$

**Step 2 — Transfer function.**

$$
\boxed{\;G(z) = \frac{Y(z)}{X(z)} = \frac{1 + 2z^{-1}}{1 - 0.4z^{-1} - 0.45z^{-2}} = \frac{z^2 + 2z}{z^2 - 0.4z - 0.45} = \frac{z(z + 2)}{(z - 0.9)(z + 0.5)}\;}
$$

(multiplied numerator and denominator by $z^2$, Concepts §5.2).

**Step 3 — Poles.** $z^2 - 0.4z - 0.45 = 0\Rightarrow z = \frac{0.4\pm\sqrt{0.16 + 1.8}}{2} = \frac{0.4\pm1.4}{2}$:

$$
\textbf{poles: } z = 0.9,\quad z = -0.5\qquad(\text{both inside the unit circle — stable}).
$$

**Step 4 — Zeros.** $z(z + 2) = 0$:

$$
\textbf{zeros: } z = 0,\quad z = -2 .
$$

(The zero at the origin is easy to miss: it appears because the numerator has degree 1 and the denominator degree 2 in $z^{-1}$.)

**Step 5 — Impulse response.** $h[n] = \mathcal{Z}^{-1}\{G(z)\}$. Partial fractions in the form of Concepts §4.2:

$$
G(z) = \frac{1 + 2z^{-1}}{(1 - 0.9z^{-1})(1 + 0.5z^{-1})} = \frac{A}{1 - 0.9z^{-1}} + \frac{B}{1 + 0.5z^{-1}} .
$$

Cover-up:

- $A$: cover $(1 - 0.9z^{-1})$, insert $z^{-1} = \frac{1}{0.9}$: $A = \frac{1 + \frac{2}{0.9}}{1 + \frac{0.5}{0.9}} = \frac{2.9/0.9}{1.4/0.9} = \frac{2.9}{1.4} = \frac{29}{14}$.
- $B$: cover $(1 + 0.5z^{-1})$, insert $z^{-1} = -2$: $B = \frac{1 - 4}{1 + 1.8} = \frac{-3}{2.8} = -\frac{15}{14}$.

$$
\boxed{\;h[n] = \left[\frac{29}{14}(0.9)^n - \frac{15}{14}(-0.5)^n\right]\sigma[n]\;}
$$

*Check by iteration* ($x = \delta$): $y[0] = 1$, $y[1] = 0.4\cdot1 + 2 = 2.4$, $y[2] = 0.4\cdot2.4 + 0.45\cdot1 = 1.41$. Formula: $h[0] = \frac{29 - 15}{14} = 1$ ✓, $h[1] = \frac{29\cdot0.9 + 15\cdot0.5}{14} = \frac{33.6}{14} = 2.4$ ✓, $h[2] = \frac{29\cdot0.81 - 15\cdot0.25}{14} = \frac{19.74}{14} = 1.41$ ✓. IVT: $h[0] = \lim_{z\to\infty}G(z) = 1$ ✓.

The impulse response is a slowly decaying $0.9^n$ term plus a quickly decaying alternating $(-0.5)^n$ term.

### 3(b) — $y[n] - 0.8y[n - 1] = x[n] + 2x[n - 1]$

**Step 1 — Transfer function.**

$$
Y(z)\big(1 - 0.8z^{-1}\big) = X(z)\big(1 + 2z^{-1}\big)\quad\Longrightarrow\quad
\boxed{\;H(z) = \frac{1 + 2z^{-1}}{1 - 0.8z^{-1}} = \frac{z + 2}{z - 0.8}\;}
$$

**Step 2 — Pole and zero.**

$$
\textbf{pole: } z = 0.8\ \ (\text{inside — stable}),\qquad \textbf{zero: } z = -2 .
$$

(Here numerator and denominator have the same degree, so there is no extra zero at the origin.)

**Step 3 — Impulse response.** Numerator and denominator have the same degree in $z^{-1}$, so split it first (Concepts §4.4). Two equivalent ways:

*Way 1 — linearity and the delay pair:*

$$
H(z) = \frac{1}{1 - 0.8z^{-1}} + 2z^{-1}\frac{1}{1 - 0.8z^{-1}}\ \Longrightarrow\ h[n] = (0.8)^n\sigma[n] + 2(0.8)^{n - 1}\sigma[n - 1] .
$$

*Way 2 — division:* $H(z) = -2.5 + \frac{3.5}{1 - 0.8z^{-1}}$ (check: $-2.5(1 - 0.8z^{-1}) + 3.5 = 1 + 2z^{-1}$ ✓), so

$$
\boxed{\;h[n] = 3.5(0.8)^n\sigma[n] - 2.5\,\delta[n]\;}\qquad\text{i.e. } h[0] = 1,\quad h[n] = 3.5(0.8)^n\ \text{for } n\ge1 .
$$

Both ways agree: for $n\ge1$, $(0.8)^n + 2(0.8)^{n - 1} = (0.8)^n(1 + 2.5) = 3.5(0.8)^n$.

*Check by iteration:* $y[0] = 1$, $y[1] = 0.8 + 2 = 2.8 = 3.5\cdot0.8$ ✓, $y[2] = 0.8\cdot2.8 = 2.24 = 3.5\cdot0.64$ ✓.

### 3(c) — From $G(z)$ back to the difference equation

$$
G(z) = \frac{1}{(1 - 0.4z^{-1})(1 - 0.9z^{-1})} .
$$

**Step 1 — Multiply out the denominator.**

$$
(1 - 0.4z^{-1})(1 - 0.9z^{-1}) = 1 - 0.9z^{-1} - 0.4z^{-1} + 0.36z^{-2} = 1 - 1.3z^{-1} + 0.36z^{-2} .
$$

**Step 2 — Cross-multiply and transform back** (Concepts §5.4; $z^{-i}Y\to y[n - i]$):

$$
\big(1 - 1.3z^{-1} + 0.36z^{-2}\big)Y(z) = X(z)\quad\Longrightarrow\quad
\boxed{\;y[n] - 1.3\,y[n - 1] + 0.36\,y[n - 2] = x[n]\;}
$$

(The sheet says "ODE"; in discrete time this is the **difference equation**, the counterpart of the ODE.)

**Step 3 — Poles.** They can be read directly from the factors $(1 - p_iz^{-1})$, or from $G(z) = \frac{z^2}{(z - 0.4)(z - 0.9)}$:

$$
\textbf{poles: } z = 0.4,\quad z = 0.9\qquad(\text{both inside — stable});\qquad\text{double zero at } z = 0 .
$$

*Bonus — impulse response:* cover-up gives $\frac{1}{(1 - 0.4z^{-1})(1 - 0.9z^{-1})} = \frac{-0.8}{1 - 0.4z^{-1}} + \frac{1.8}{1 - 0.9z^{-1}}$, so $h[n] = \big[1.8(0.9)^n - 0.8(0.4)^n\big]\sigma[n]$; $h[0] = 1$, $h[1] = 1.3$ ✓ (iteration: $y[1] = 1.3\cdot1$).

*Check:* `python/task3_transfer_functions.py` (poles, zeros, partial fractions, iteration, figure).

![Task 3: impulse responses](python/figures/task3_impulse_responses.png)

---

## Summary of results

- **Task 1(a):** $y[k] = \big[(-1)^ku[k]\big] * h_2[k] + u[k] * h_1[k]$, i.e. $Y(z) = H_2(z)U(-z) + H_1(z)U(z)$; the modulator makes the overall system time-varying (no single $G(z)$).
- **Task 1(b):** $G(z) = H_2(1 + H_1) = \frac{1 + \beta z^{-1}}{1 - \alpha z^{-1}} = \frac{z + \beta}{z - \alpha}$.
- **Task 1(c):** $y[k] + \frac12y[k - 1] + \frac14y[k - 2] = \frac14(u[k] + u[k - 1] - u[k - 2])$; $Y(z) = G(z)U(z) - \frac{\frac12y[-1] + \frac14y[-2] + \frac14y[-1]z^{-1}}{1 + \frac12z^{-1} + \frac14z^{-2}}$ with $G(z) = \frac{\frac14(1 + z^{-1} - z^{-2})}{1 + \frac12z^{-1} + \frac14z^{-2}}$; step response with $y[-1] = 1$, $y[-2] = -1$: $y[k] = \frac17 - \frac17\big(\frac12\big)^k\cos\frac{2\pi k}{3} + \frac{2}{7\sqrt3}\big(\frac12\big)^k\sin\frac{2\pi k}{3}$, $k\ge0$.
- **Task 2:** poles $-1$, $+1$, $0$, $\pm j$. Euler $z = 1 + pT_s$, bilinear $z = \frac{2 + pT_s}{2 - pT_s}$, exact $e^{pT_s}$. Bilinear keeps inside/on/outside for every $T_s$; Euler destabilises $H_1$ at $T_s = 3$ (pole $-2$) and $H_4$ for every $T_s$ ($\lvert z\rvert = \sqrt{1 + T_s^2}$).
- **Task 3(a):** $G = \frac{z(z + 2)}{(z - 0.9)(z + 0.5)}$; poles $0.9$, $-0.5$; zeros $0$, $-2$; $h[n] = \frac{29}{14}0.9^n - \frac{15}{14}(-0.5)^n$.
- **Task 3(b):** $H = \frac{z + 2}{z - 0.8}$; pole $0.8$; zero $-2$; $h[n] = 3.5(0.8)^n - 2.5\delta[n]$.
- **Task 3(c):** $y[n] - 1.3y[n - 1] + 0.36y[n - 2] = x[n]$; poles $0.4$, $0.9$.
