---
title: Synthetic Losing Equity Path — Unconstrained Drawdown and the Drift-Regime Asymmetry
type: method-note
status: reference
domain: [simulation, risk-architecture, drawdown-theory]
instruments: [EURUSD, GBPUSD, USDJPY, AUDUSD, NZDUSD, USDCHF, USDCAD, EURJPY, AUDJPY, GBPJPY]
timeframe: trade-level
created: 2026-08-04
tags: [synthetic-data, brownian-bridge, maximum-drawdown, negative-drift, magdon-ismail, test-fixture, negative-control]
artifacts:
  - fx_trades_1000_losing.csv
  - fx_trades_1000_losing_diagnostics.png
constraints:
  terminal_return: -0.15
  max_drawdown: null    # FREE — emergent output
  n_trades: 1000
  start_date: 2024-01-01
control_pairing:
  counterpart: synthetic-constrained-equity-path
  shared: [seed, raw_R_draws, risk_fraction, instrument_weights, session_calendar]
  differs_only_in: drift constant c
warning: >
  Conditioned terminal value. MDD is emergent and IS a meaningful output here,
  but the path is still a single realisation, not a distribution.
---

# Synthetic Losing Equity Path

> [!info] Controlled counterpart
> Identical seed, identical raw R-multiple draws, identical risk fraction
> $f = 0.1417\%$, identical instrument weights and session calendar as
> [[synthetic-constrained-equity-path]]. **Only the drift constant $c$ differs.**
> Every divergence between the two datasets is attributable to drift alone.

**Problem.** Same generator, same 1000-trade schema, but terminal P&L
$= -15\%$ and maximum drawdown left **unconstrained**.

Related: [[synthetic-constrained-equity-path]] · [[turtle-trading-position-sizing]] ·
[[fx-position-sizing-knowledge]] · [[stop-run-sweep-reclaim-strategy]]

---

## 1 · Intuition

Removing the drawdown constraint sounds like it makes the problem easier — one
constraint instead of two, one knob instead of two. It does: the vol scale $\lambda$
is simply fixed at $1$, the raw dispersion passes through untouched, and no bisection
is needed at all.

But "free" is the wrong word for what happens to the drawdown. It is not free — it is
**squeezed from below by arithmetic**. A path that ends below where it started must
have drawn down by at least the full terminal loss, because the starting equity is
itself a candidate high-water mark. Fifteen percent is the floor, not a possibility.

What is genuinely interesting is how *close* to that floor the realised drawdown lands:
$15.57\%$ against a bound of $15.00\%$, a ratio of $1.038$. The losing path barely
excursions beyond its own terminal loss. That is the signature of **negative drift
dominating dispersion** — the equity curve stops behaving like a random walk that
wanders and starts behaving like a ramp with noise on it. Time under water is
$99.1\%$; the account is at a new low almost continuously.

Contrast the winning run, where a $+10\%$ terminal produced a $5\%$ drawdown — half the
gain, and the curve spent long stretches at new highs. Same trades, same sizing, same
dispersion. Only the drift sign changed. The asymmetry between those two outcomes is
not a quirk of this seed; it is a theorem, and §2.3 states it.

---

## 2 · Theory

### 2.1 One constraint, one knob

The Brownian-bridge decomposition from
[[synthetic-constrained-equity-path]] carries over unchanged:

$$\tilde{g}_i(\lambda) = \lambda\left(g_i - \bar{g}\right) + c,
\qquad c = \frac{\ln\!\left(1 + \rho^\star\right)}{n} = \frac{\ln 0.85}{1000} = -1.625 \times 10^{-4}$$

With no second constraint, $\lambda \equiv 1$. There is no root to find, no convexity
argument needed, and the R-multiple distribution is transported with **zero** shape
distortion — only translated in log space.

The required per-trade expectancy follows immediately from $g_i \approx f R_i$:

$$\mathbb{E}[R] \approx \frac{c}{f} = \frac{-1.625 \times 10^{-4}}{1.417 \times 10^{-3}} = -0.1147\,R$$

Realised: $\mathbb{E}[R] = -0.1136$. The control run required $+0.0673$. Note the
**log-space asymmetry**: $|\ln 0.85| = 0.1625$ against $\ln 1.10 = 0.0953$, so losing
$15\%$ demands $1.70\times$ the per-trade drift magnitude that gaining $10\%$ does.
This is the same convexity that makes the recovery from a drawdown harder than the
drawdown itself.

### 2.2 The drawdown floor

> [!note] Lemma
> For any equity path with $E_n < E_0$,
> $$\mathrm{MDD} = \max_{k}\left(1 - \frac{E_k}{\max_{j \le k} E_j}\right) \ \ge\ 1 - \frac{E_n}{E_0}$$

*Proof.* The running maximum satisfies $\max_{j \le n} E_j \ge E_0$ since $E_0$ is in
the set. Evaluating the drawdown functional at $k = n$ gives
$1 - E_n / \max_{j\le n} E_j \ge 1 - E_n/E_0$, and the maximum over all $k$ is at
least the value at $k=n$. $\blacksquare$

So "unconstrained" MDD is really $\mathrm{MDD} \in [15\%, \infty)$. The dashed line in
panel 3 is exactly this bound, $\mathrm{MDD} \ge \max(-\rho, 0)$, and the shaded gap
between it and the realised curve is the **excursion premium** — the part of the
drawdown attributable to dispersion rather than to drift.

### 2.3 Drift regimes — why the asymmetry is structural

For a Brownian motion with drift $\mu$ and volatility $\sigma$ over horizon $T$, the
expected maximum drawdown obeys three distinct asymptotic regimes
(Magdon-Ismail & Atiya):

$$\mathbb{E}\!\left[\mathrm{MDD}(T)\right] \sim
\begin{cases}
\lvert\mu\rvert\,T & \mu < 0 \quad \text{(linear — grows without bound)}\\[4pt]
\sigma\sqrt{\tfrac{\pi T}{2}} \cdot \gamma & \mu = 0 \quad \text{(square-root)}\\[4pt]
\dfrac{\sigma^{2}}{2\mu}\ln T & \mu > 0 \quad \text{(logarithmic — nearly bounded)}
\end{cases}$$

This is the deep reason the two datasets diverge so sharply. With positive drift the
drawdown is *dispersion-dominated* and grows only logarithmically in the number of
trades — which is why $5\%$ was attainable over 1000 trades. With negative drift the
drawdown is *drift-dominated* and grows **linearly** in $T$: every additional trade
mechanically deepens it. Doubling the sample would roughly double this dataset's MDD,
while barely moving the control's.

**Operational corollary.** A drawdown circuit breaker is a *drift-sign detector*, not a
volatility filter. Its statistical power comes from the fact that a losing system's
drawdown grows on a different order of $T$ than a winning system's — see the open
threshold parameter in [[turtle-trading-position-sizing]].

### 2.4 The leverage invariance still holds, and still bites

From [[synthetic-constrained-equity-path#2.5 · Corollary — Calmar is invariant to leverage]],
both $\rho$ and $\mathrm{MDD}$ scale linearly in $f$ to first order. Halving position
size here would produce roughly $-7.5\%$ terminal on roughly $7.8\%$ MDD. **The ratio
is unchanged.** Position sizing cannot convert a negative-expectancy system into a
survivable one; it only sets how long the funeral takes.

### 2.5 Trade-level reconstruction

Unchanged from the control:

$$R_i = \frac{e^{\tilde{g}_i} - 1}{f}, \quad
\text{lots}_i = \left\lfloor \frac{f\,E_{i-1}}{2N_i\,V_{\text{pip}}}\right\rceil_{0.01}, \quad
\text{net}_i = E_{i-1}\!\left(e^{\tilde{g}_i}-1\right), \quad
\text{gross}_i = \text{net}_i + \text{comm}_i$$

Note the sign consequence for the commission field: with $\text{net} < 0$,
$\text{gross} = \text{net} + \text{comm}$ means gross loss is *smaller* in magnitude
than net loss. Commission converts a $-14.51\%$ gross outcome into the $-15.00\%$ net
target.

---

## 3 · Example

![[fx_trades_1000_losing_diagnostics.png]]

### 3.1 Constraint verification

| Quantity | Value | Status |
|---|---|---|
| Terminal return | **−15.000000 %** | imposed |
| Maximum drawdown | **15.5671 %** | **free / emergent** |
| Theoretical floor $1 - E_n/E_0$ | 15.0000 % | bound, §2.2 |
| Excursion premium | 0.5671 pp (ratio 1.038) | — |
| Vol scale $\lambda$ | 1.000000 | fixed, not solved |
| Risk fraction $f$ | 0.1417 % | inherited from control |
| Period | 2024-01-01 → 2025-02-24 (1.15 y) | — |

### 3.2 Emergent statistics, side by side

| Metric | **−15% run** | +10% control | Δ |
|---|---|---|---|
| Terminal return | −15.00 % | +10.00 % | — |
| Maximum drawdown | 15.57 % | 5.00 % | 3.1× |
| Time under water | 99.1 % | — | — |
| Hit rate | 47.1 % | 50.1 % | −3.0 pp |
| Profit factor | 0.807 | 1.134 | −0.33 |
| $\mathbb{E}[R]$ | −0.1136 | +0.0673 | −0.181 |
| Avg win / avg loss | \$133.52 / −\$147.24 | \$169.00 / −\$149.64 | — |
| Sharpe (annualised) | **−2.69** | +1.58 | — |
| Negative months | 14 / 14 | 3 / 15 | — |
| Total commission | \$493.61 | \$493.61 | identical |
| Commission share | 3.29 % of net loss | 4.70 % of gross gain | — |

The hit rate moved only $3$ percentage points and the average loss barely moved at all.
A $25$-percentage-point swing in terminal outcome is produced by a payoff-ratio shift
that would be nearly invisible on a trade blotter — which is the practical argument for
tracking $\mathbb{E}[R]$ with confidence intervals rather than eyeballing win rate.

### 3.3 Sample rows

| trade_id | open_datetime | close_datetime | instrument | lots | gross | comm | net |
|---|---|---|---|---|---|---|---|
| T0001 | 2024-01-01 07:39 | 2024-01-01 08:54 | GBPUSD | 0.17 | −208.77 | 0.93 | −209.70 |
| T0002 | 2024-01-01 10:12 | 2024-01-01 18:23 | EURUSD | 0.32 | 80.00 | 0.13 | 79.87 |
| T0003 | 2024-01-01 18:35 | 2024-01-01 23:28 | USDJPY | 0.24 | 220.31 | 0.29 | 220.02 |

Schema is byte-identical to the control dataset — see
[[synthetic-constrained-equity-path#3.4 · Schema]].

---

## 4 · Observations

**The floor is nearly binding.** A realised MDD of $15.57\%$ against a $15.00\%$ floor
means dispersion contributed only $0.57$ percentage points. The drawdown here is
essentially *the loss itself*, not a wander around it. That is what negative drift
does to path geometry.

**The drawdown trough is at trade 997.** Not trade 400, not trade 700 — the worst point
is the end. In a drift-dominated regime the maximum drawdown is almost always the most
recent one, which is precisely why "we're at a new equity low" carries so much more
information in a losing system than in a winning one.

**Commission is a smaller share of a loss than of a gain.** $3.29\%$ of net loss versus
$4.70\%$ of gross gain, on an *identical* commission bill of \$493.61. The denominator
grew. This is an accounting artifact and should not be read as costs mattering less —
the absolute drag is unchanged, and it is what turned $-14.51\%$ into $-15.00\%$.

**Fourteen of fourteen months negative.** With $\mathbb{E}[R] = -0.114$ and roughly 70
trades per month, monthly aggregation almost fully suppresses the noise. Monthly
reporting on a negative-expectancy system produces an unbroken run of red — useful for
detection, useless for diagnosis.

---

## 5 · Statistical status and admissible uses

The terminal value is conditioned, so it is not an estimate. The **maximum drawdown,
however, is a genuine emergent output** of this realisation — unlike in the control,
where it was imposed. That makes it more informative and also more dangerous: it is
still a single path, and the sampling variability of MDD under negative drift is large.

> [!danger] Still not evidence
> One realisation of an MDD is not a distribution. Do not use $15.57\%$ to calibrate a
> circuit-breaker threshold. Do not run DSR or PBO on this file — there is no
> multiple-testing structure and no out-of-sample partition.

**Admissible uses**

- **Negative control** for reporting, alerting, and risk-dashboard logic — the paired
  design means any monitor that flags this file but not the control is responding to
  drift, which is what you want
- Testing drawdown circuit-breaker trigger paths and kill-switch code
- Validating that P&L reconciliation handles sign changes and negative gross correctly
- Stress-testing loss-attribution and commission-allocation reports

**Inadmissible uses**

- Calibrating any threshold from the single realised MDD
- Any inference about how a real losing system would look

---

## 6 · Next step — the paired ensemble

The two datasets now form a matched pair differing in exactly one parameter, which is
the right structure for a **power analysis of the drawdown circuit breaker**. Run $M$
unconditioned replications at each drift, then evaluate the breaker rule
$\tau$ as a classifier:

$$\text{Power}(\tau) = \Pr\!\left[\text{trigger} \mid \mu < 0\right], \qquad
\alpha(\tau) = \Pr\!\left[\text{trigger} \mid \mu > 0\right]$$

Sweeping $\tau$ traces an ROC curve, and the operating point should be chosen from the
loss function — the cost of halting a good system versus the cost of running a bad one
for another $k$ trades. Given §2.3, the discriminating statistic is likely not the
drawdown *level* but its **growth rate in $T$**: linear versus logarithmic separates the
regimes far earlier than any fixed threshold does.

That analysis would resolve the open circuit-breaker parameter in
[[turtle-trading-position-sizing]] with something better than a round number.

---

## Amendment log

| Date | Change | Trial count impact |
|---|---|---|
| 2026-08-04 | Note created as paired negative control to [[synthetic-constrained-equity-path]]. Simulation method only; no strategy hypothesis tested. | None — no parameter search over live data |
