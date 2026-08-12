---
title: Constrained Synthetic Equity Path — Brownian Bridge + Convex Drawdown Bisection
type: method-note
status: reference
domain: [simulation, risk-architecture, position-sizing]
instruments: [EURUSD, GBPUSD, USDJPY, AUDUSD, NZDUSD, USDCHF, USDCAD, EURJPY, AUDJPY, GBPJPY]
timeframe: trade-level
created: 2026-08-04
tags: [synthetic-data, brownian-bridge, maximum-drawdown, calmar, fixed-fractional, monte-carlo, test-fixture]
artifacts:
  - fx_trades_1000.csv
  - fx_trades_1000_diagnostics.png
constraints:
  terminal_return: 0.10
  max_drawdown: 0.05
  n_trades: 1000
  start_date: 2024-01-01
warning: >
  Conditioned path, not a sample. Risk statistics are binding constraints, not
  estimates. Do NOT compute DSR / PBO on this dataset.
---

# Constrained Synthetic Equity Path

> [!warning] Read this first
> This equity curve is **conditioned**, not sampled. Its maximum drawdown has zero
> variance across replications because it is imposed as a constraint. Sharpe, Calmar
> and MDD here are artifacts of construction and carry **no** evidential weight about
> any strategy. See [[#5 · Statistical status and admissible uses]].

**Problem.** Generate 1000 FX trades starting 2024-01-01 whose closed-trade equity
curve terminates at exactly $+10\%$ and whose maximum peak-to-trough drawdown is
exactly $5\%$, with per-trade fields: open/close datetime, instrument, position size
in lots, gross profit, commission $\in [0,1]$, and net profit $=$ gross $-$ commission.

Related: [[turtle-trading-position-sizing]] · [[fx-position-sizing-knowledge]] ·
[[turtle-position-sizing-fx-examples]] · [[zmsr-variant-b-backtest]]

---

## 1 · Intuition

The two requirements pull against each other. Naïve rejection sampling — draw 1000
random trades and keep the sample if it satisfies both — is hopeless: the probability
that a random walk lands on an exact terminal value *and* respects a tight barrier on
its running maximum drawdown is effectively zero.

Stop sampling and start **steering**. Treat the equity curve as elastic pinned at
both ends:

- **Where it ends** is controlled by the *average* increment. Shift every log-return
  by the same constant and the endpoint moves; the shape is unchanged.
- **How deep it dips** is controlled by the *dispersion* around that average. Multiply
  every deviation-from-mean by a scalar $\lambda$ and the curve breathes in or out
  around the straight line joining the two pins — while the endpoint does not move at
  all, because centred deviations sum to zero.

Two independent knobs, two constraints. The endpoint knob is closed-form. The
dispersion knob is solved by bisection, because maximum drawdown is a **convex,
non-decreasing** function of $\lambda$ (proved in §2.3). No rejection sampling, no
seed hunting, both constraints met to six decimals on the first pass.

A third decision matters more than it first appears. $\lambda$ was not accepted as
whatever it came out to be. Squashing it to $0.28$ would have hit both targets but
destroyed the *shape* of the R-multiple distribution — losers would no longer cluster
near $-1R$, which is the signature of a stop-based system. Instead the **risk
fraction** $f$ was solved such that $\lambda^\star = 1$ exactly. The drawdown budget
then *determines* position size rather than being imposed on top of it.

---

## 2 · Theory

### 2.1 Log-equity representation

Fixed-fractional sizing with per-trade R-multiple $R_i$ gives a multiplicative
equity process:

$$E_k = E_0 \prod_{i=1}^{k}\left(1 + f R_i\right), \qquad
g_i \equiv \ln\!\left(1 + f R_i\right), \qquad
S_k = \sum_{i=1}^{k} g_i$$

Working in $S_k$ turns compounding into addition, which is what makes both
constraints tractable.

### 2.2 Terminal constraint — Brownian-bridge decomposition

Decompose the raw path into drift plus centred deviation,
$g_i = \bar{g} + (g_i - \bar{g})$, and replace the drift with the target:

$$\tilde{g}_i(\lambda) = \lambda\left(g_i - \bar{g}\right) + c,
\qquad c = \frac{\ln\!\left(1 + \rho^\star\right)}{n} = \frac{\ln 1.10}{1000}$$

Since $\sum_i (g_i - \bar{g}) = 0$ identically:

$$S_n(\lambda) = \lambda \underbrace{\sum_i \left(g_i - \bar{g}\right)}_{=\,0} + nc
= \ln 1.10 \qquad \textbf{for every } \lambda$$

This is the discrete analogue of a Brownian bridge: the endpoint is pinned and
$\lambda$ is free to do other work. **The two constraints decouple.**

### 2.3 Drawdown constraint — convexity implies bisection is exact

Let $Z_k = \sum_{i \le k}\left(g_i - \bar{g}\right)$ and define log-space maximum
drawdown:

$$D(\lambda) = \max_{0 \le i \le j \le n}\left[S_i(\lambda) - S_j(\lambda)\right]
= \max_{i \le j}\left[\lambda\left(Z_i - Z_j\right) - c\,(j - i)\right]$$

Each term inside the max is **affine in $\lambda$**. A pointwise maximum of affine
functions is convex and piecewise linear, hence:

1. $D$ is convex on $\lambda \ge 0$;
2. $D(0) = \max_{i \le j}\left[-c(j-i)\right] = 0$ (attained at $i = j$), and $D \ge 0$;
3. convexity together with $D(0) = 0$ and $D \ge 0$ implies **$D$ is non-decreasing on
   $\lambda \ge 0$**.

The root of $D(\lambda) = D^\star$ is therefore unique up to the width of a kink and
bisection converges. Converting the target from arithmetic to log space via
$\mathrm{MDD} = 1 - e^{-D}$:

$$D^\star = -\ln\left(1 - 0.05\right) = 0.0512933$$

Panel 3 of the diagnostic figure is the empirical $D(\lambda)$ — convex, piecewise
linear, anchored at the origin, as the algebra predicts.

### 2.4 Near-degeneracy of $(f, \lambda)$, and how to exploit it

For small $f$, $g_i = \ln(1 + fR_i) \approx fR_i$, so centred deviations scale as $f$
and $D$ depends on the **product** $\lambda f$, not on each separately. The pair is
degenerate along a hyperbola. That redundancy is free structure — pick

$$f^\star : \quad \lambda^\star\!\left(f^\star\right) = 1$$

by an outer bisection on $f$. The solver returned $f^\star = 0.1417\%$ of equity per
trade, and the inner solve then returned $\lambda^\star = 1.000000$, confirming the
degeneracy empirically. The R-multiple distribution passes through **untouched**;
only leverage was chosen.

### 2.5 Corollary — Calmar is invariant to leverage

To first order, terminal return and maximum drawdown are *both* linear in $f$:

$$\rho \approx n f\,\mathbb{E}[R], \qquad
\mathrm{MDD} \approx \kappa\, f\, \sigma_R \sqrt{n}$$

so

$$\mathrm{Calmar} = \frac{\rho}{\mathrm{MDD}}
\approx \frac{\sqrt{n}\,\mathbb{E}[R]}{\kappa\,\sigma_R}$$

**You cannot buy a better return/drawdown ratio with position sizing.** Sizing sets
the *scale* of the outcome; only the shape of the R-distribution — hit rate, payoff
asymmetry, tail truncation, and the serial dependence absorbed into $\kappa$ — sets
the *ratio*. This is precisely why $\lambda$, which reshapes dispersion relative to
drift, was the necessary second knob and why $f$ alone could never have done the job.

Cross-reference: this is the same invariance that makes entry-signal selection
secondary to risk architecture — see [[fx-position-sizing-knowledge]].

### 2.6 Trade-level reconstruction

Once $\tilde{g}$ is fixed, every other field is *derived forward* rather than
independently sampled, so the rows reconcile:

$$R_i = \frac{e^{\tilde{g}_i} - 1}{f}, \qquad
\text{stop}_i = 2N_i, \qquad
\text{lots}_i = \left\lfloor \frac{f \cdot E_{i-1}}{2N_i \cdot V_{\text{pip}}} \right\rceil_{0.01}$$

$$\text{net}_i = E_{i-1}\left(e^{\tilde{g}_i} - 1\right), \qquad
\text{pips}_i = \frac{\text{net}_i}{\text{lots}_i \cdot V_{\text{pip}}}, \qquad
\text{gross}_i = \text{net}_i + \text{commission}_i$$

Realised pips are back-solved, so the identity
$\text{lots} \times \text{pips} \times V_{\text{pip}} = \text{net}$ holds exactly row
by row, absorbing the $0.01$-lot quantization discussed in
[[turtle-trading-position-sizing]]. Commission is drawn $\sim U(0,1)$ per spec.
Holding time is conditioned on the realised R via $\mu_h = 1.35 + 0.42\max(R, 0)$ —
winners run, stop-outs resolve fast.

---

## 3 · Example

![[fx_trades_1000_diagnostics.png]]

### 3.1 Constraint verification

| Quantity | Value | Target |
|---|---|---|
| Terminal return | **10.000000 %** | 10 % |
| Maximum drawdown | **4.999999 %** | 5 % |
| Solved risk fraction $f^\star$ | 0.1417 % | — |
| Solved vol scale $\lambda^\star$ | 1.000000 | (chosen) |
| Period | 2024-01-01 → 2025-03-17 | start 2024-01-01 |
| Trades | 1000 | 1000 |

### 3.2 Emergent statistics

None of these were targeted; they fall out of the R-distribution.

| Metric | Value |
|---|---|
| Hit rate | 50.1 % |
| Profit factor | 1.134 |
| $\mathbb{E}[R]$ | +0.068 |
| R range | $[-1.43,\ +6.00]$ |
| Avg win / avg loss | \$169.00 / −\$149.64 |
| Total commission | \$493.61 (**4.70 %** of gross) |
| Sharpe (annualised) | 1.58 |
| Calmar (annualised) | 1.64 |
| Lots: min / median / max | 0.09 / 0.23 / 0.46 |

### 3.3 Sample rows

| trade_id | open_datetime | close_datetime | instrument | lots | gross | comm | net |
|---|---|---|---|---|---|---|---|
| T0001 | 2024-01-01 07:39 | 2024-01-01 08:54 | GBPUSD | 0.17 | −183.10 | 0.93 | −184.03 |
| T0002 | 2024-01-01 10:12 | 2024-01-01 19:02 | EURUSD | 0.32 | 105.81 | 0.13 | 105.68 |
| T0003 | 2024-01-01 19:14 | 2024-01-02 00:31 | USDJPY | 0.24 | 246.33 | 0.29 | 246.04 |
| T0004 | 2024-01-02 02:15 | 2024-01-02 06:35 | EURUSD | 0.20 | 144.01 | 0.59 | 143.42 |

### 3.4 Schema

Seven required fields plus five reconciliation fields.

| Column | Type | Note |
|---|---|---|
| `trade_id` | str | `T0001`–`T1000` |
| `open_datetime` | datetime | UTC, session-valid |
| `close_datetime` | datetime | UTC, $>$ open, non-overlapping |
| `instrument` | str | 10 majors + JPY crosses |
| `direction` | str | BUY / SELL |
| `position_size_lots` | float | standard lots, quantized to 0.01 |
| `gross_profit` | float | net + commission |
| `commission` | float | $U(0,1)$, USD |
| `net_profit` | float | constrained quantity |
| `pips` | float | back-solved, reconciles exactly |
| `r_multiple` | float | net ÷ risk budget |
| `stop_distance_pips` | float | $2N$ |
| `equity_after` | float | running closed-trade equity |

Timestamps respect the 24/5 session (Sun 22:00 → Fri 22:00 UTC); trades are
sequential and non-overlapping, consistent with a single-position book.

---

## 4 · Observations

**Commission is not a rounding error.** At a median 0.23 lots, \$0.50 implies roughly
a \$2–4 per lot round turn — the right order of magnitude for an ECN schedule — and it
still consumes **4.70 %** of gross P&L. At ZMSR-level average pip capture the same
schedule consumes a far larger fraction. This is the regime-sensitivity of commission
drag recorded in [[zmsr-variant-b-backtest]], reproduced here from first principles.

**The 5 % barrier is touched exactly once.** The underwater panel shows a single
tangency in July 2024 and no approach thereafter. That is the visual signature of a
binding constraint, and it is the tell for everything in §5.

**Loss truncation shapes the ratio, not the level.** The $-1R$ cluster visible in the
R-multiple histogram is what makes $\mathrm{Calmar} \approx 1.6$ achievable at all;
per §2.5, no choice of $f$ could have produced it.

---

## 5 · Statistical status and admissible uses

This path is **conditioned, not sampled**. The maximum-drawdown figure has zero
variance across replications because it is imposed, making it a degenerate estimator
of tail risk. Sharpe and Calmar are likewise artifacts of construction.

> [!danger] Do not run DSR or PBO on this dataset
> Both would return numbers and every one would be meaningless: there is no
> multiple-testing structure and no out-of-sample partition to deflate against. See
> the trial registry conventions in [[research-protocol-preregistration]].

**Admissible uses**

- Exercising a P&L reconciliation pipeline end to end
- Testing reporting surfaces and drawdown circuit-breaker logic
- Validating pip-value and JForex `Amount` conversions across denominations
- Stress-testing execution-cost and commission-attribution tooling

**Inadmissible uses**

- Any inference about strategy edge
- Any risk statistic treated as an estimate rather than an input
- Calibration of live position sizing

---

## 6 · Next step — the unconditioned ensemble

The statistically usable version inverts the construction: fix $f = f^\star$ *ex ante*
from the drawdown budget, then run $M$ **unconditioned** Monte Carlo replications and
let $(+10\%,\ 5\%)$ emerge as the *median* outcome with genuine dispersion around it.

$$\hat{F}_{\mathrm{MDD}}(x) = \frac{1}{M}\sum_{m=1}^{M}
\mathbf{1}\!\left\{\mathrm{MDD}^{(m)} \le x\right\}$$

That yields a sampling distribution for maximum drawdown, and with it a defensible
reference distribution for setting the drawdown circuit-breaker threshold — currently
an open parameter in [[turtle-trading-position-sizing]]. The quantile of interest is
the upper tail, not the median: a breaker set at the median MDD fires roughly half the
time by construction.

---

## Amendment log

| Date | Change | Trial count impact |
|---|---|---|
| 2026-08-04 | Note created. Simulation method only; no strategy hypothesis tested. | None — no parameter search over live data |
