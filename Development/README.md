# Coupled Gumowski–Mira ring

Interactive simulation of a ring of diffusively coupled Gumowski–Mira (GM) maps, following the model of Fatoyinbo & Ghosh ([arXiv:2607.03686](https://arxiv.org/abs/2607.03686); compared against v2, 26 Nov 2026). The GM map itself (definition, history, parameters, attractors) is covered in the [root README](../README.md). This file covers only the coupled system.

## Model

N identical nodes (default N = 50) on a ring with periodic boundaries, coupled through x only:

```txt
F(x)  = μx + 2(1 − μ)x² / (1 + x²)
u_i   = y_i + a·y_i(1 − b·y_i²) + F(x_i)
x_i'  = (1 − ε)·u_i + ε/(2k) · Σ_{d=1..k} (x_{i−d} + x_{i+d})
y_i'  = −x_i + F(x_i')
```

- Neighbours enter through their current x, not through their updated u.
- k = 1 is the paper's nearest-neighbour ring. k > 1 is an extension added in this script (not in the paper).
- ε = 0 gives N independent GM maps, used below as a control.
- Initial conditions: x_i, y_i drawn independently from U[−1, 1].
- If |x| or |y| exceeds 10⁶, the network is re-seeded. (The paper labels such trajectories "undefined".)

## Run

Requires `numpy` and `matplotlib`.

```txt
python coupled_GM_maps.py                      # interactive window
python coupled_GM_maps.py --preset 5           # start from paper state 0–7 (default 2)
python coupled_GM_maps.py --n 100 --seed 3
python coupled_GM_maps.py --check --trials 5   # headless: classify every preset, with ε = 0 control
```

`--check` costs roughly 6 s per trial on one core (8 presets, each run coupled and at ε = 0); the default is `--trials 10`.

GUI controls: sliders for ε, μ, a, b, k and steps per frame; **Reset ICs** (new random start); **Kick** (Gaussian noise, σ = 0.2, added to every x_i, y untouched); space bar pauses. Moving a slider keeps the current state and restarts the settling clock and the λ average. Only **Reset ICs** and selecting a preset re-initialise; selecting a preset also sets k = 1.

Slider ranges are wider than the region the paper explored:

| | GUI slider | Paper |
| --- | --- | --- |
| μ | [−0.9, 0.9] | [−0.6, 0.6] |
| ε | [0, 0.5] | [0, 0.30] |
| (a, b) | a ∈ [0, 0.4], b ∈ [0.01, 0.2] | two pairs only: (0.01, 0.05) and (0.33, 0.10) |
| k | 1 … min(10, N/2 − 1) | 1 |

Outside the paper's region nothing here has been compared with the paper. In 150 random points of the full slider box (3000 steps each) the 10⁶ re-seed never triggered.

## Diagnostics

Definitions follow the paper.

| Quantity | Definition |
| --- | --- |
| E | Variance of the x_i about their mean (not normalised): (1/N) Σ (x_i − x̄)² |
| N_c | Sort the x_i; N_c = 1 + number of adjacent gaps larger than η = 0.05 |
| λ | Largest Lyapunov exponent, two-trajectory method: perturbation 10⁻⁸, renormalised every step, averaged after 1500 settling steps. Finite-time estimate. |

State label (paper Table IV; λ_tol = 10⁻³, E_tol = 10⁻⁸, N_c* = 3):

| Condition | State |
| --- | --- |
| N_c = 1, E ≤ E_tol | synchronized (periodic / neutral / chaotic by λ; fixed points count as period-1, as in the paper) |
| 2 ≤ N_c ≤ 3, E > E_tol | periodic / neutral / chaotic cluster |
| N_c > 3 | incoherent (chaotic if λ > λ_tol) |
| N_c = 1, E > E_tol | labelled "one group, E above tolerance (not yet synchronized)"; the paper's Table IV has no row for this case |

The label is "settling …" in the GUI until λ is available (at least 200 samples after 1500 settling steps, i.e. 1700 steps after the last reset, kick or slider move).

### Protocol compared with the paper

| | Paper | `--check` | GUI |
| --- | --- | --- | --- |
| Transient discarded | 1500 steps | 1500 steps | 1500 steps (for λ) |
| E | mean over the next 2000 steps | mean over the next 2000 steps | mean over the last 200 steps |
| N_c | rounded median of 20 samples spread over those 2000 steps | median over all 2000 steps | median over the last 200 steps |
| λ (label) | 3000 steps after the transient | **2000** steps after the transient | running mean since the last reset or slider move, shown from 200 samples on |
| Complete Lyapunov spectrum | QR, 5000 transient + 20 000 steps (eight representative states only) | not implemented | not implemented |
| Divergent trajectory | "undefined" | re-seeded | re-seeded |

### How far λ can be trusted

λ is one finite-time number, so it cannot separate chaos from hyperchaos (the paper does that with the full spectrum). It also has limited resolution. In chaotic regimes the exponent fluctuates by roughly ±0.02 between 10 000-step blocks (state 2), so λ_tol = 10⁻³ is only a meaningful boundary for regular states, and the GUI's 200-sample estimate is coarser still. Near-zero values can also be long transients (state 6 below): the running mean then decays roughly as 1/T instead of converging.

## Presets

States 0–7 are the paper's representative states (Figs. 5–6). Script values come from `--check --trials 4` (N = 50, 1500 settling + 2000 measured steps): median N_c over runs, and λ range over runs.

| # | State | a, b | μ | ε | N_c (script) | N_c at ε = 0 | N_c (paper) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | A: synchronized fixed point | 0.01, 0.05 | 0.5760 | 0.2940 | 1 | 12 | 1 |
| 1 | A: periodic cluster (multistable†) | 0.01, 0.05 | 0.4918 | 0.0174 | 1† | 6 | 1† |
| 2 | A: chaotic cluster (metastable‡) | 0.01, 0.05 | −0.5760 | 0.2928 | 2 | 37 | 2 |
| 3 | A: chaotic incoherent | 0.01, 0.05 | −0.4942 | 0.0992 | 41 | 42 | 41 |
| 4 | B: synchronized fixed point | 0.33, 0.10 | 0.4100 | 0.2940 | 1 | 27 | 1 |
| 5 | B: periodic cluster | 0.33, 0.10 | −0.1046 | 0.0060 | 3 | 3 | 3 (Table V); text says 2 |
| 6 | B: chaotic cluster (long transient§) | 0.33, 0.10 | 0.5351 | 0.2477 | 2 | 10 | 2 |
| 7 | B: chaotic incoherent | 0.33, 0.10 | −0.5735 | 0.1756 | 35 | 3 | 36 |

Largest Lyapunov exponent, same states, in three windows:

| # | λ, `--check` window (1500 + 2000) | λ, paper's spectrum window (5000 + 20 000) | λ₁ paper (complete QR spectrum, same window) |
| --- | --- | --- | --- |
| 0 | −0.169 | −0.1691 | −0.1691 |
| 1 | −0.004 | −0.0038 | −0.0038 |
| 2 | +0.11 … +0.20 | +0.142, +0.149 in 2 of 4 runs; the other 2 had synchronized part-way through, giving −0.09, −0.10 | +0.1592 |
| 3 | +0.36 … +0.37 | +0.374 … +0.379 | +0.3761 |
| 4 | −0.031 | −0.0315 | −0.0315 |
| 5 | −0.44 | −0.4402 … −0.4404 | −0.4405 |
| 6 | +0.014 … +0.015 | +0.0022 … +0.0030 | +0.0026 |
| 7 | +0.40 … +0.41 | +0.4055 … +0.4089 | +0.4071 |

Compare like with like. The paper's λ₁ is a 20 000-step quantity and the `--check` column is a 2000-step one. The paper also reports its own finite-time exponents (T_λ = 3000) for the two chaotic-cluster states: +0.132 (state 2) and +0.0061 (state 6).

† State 1 is multistable. Over 100 random starts and 20 000 steps, 89 synchronized (E → 10⁻⁶⁷) and 11 stayed in 2–4 clusters (five with N_c = 2, five with 3, one with 4). The paper reports 90 % / 10 %. See "Long-time behaviour" for why `--check` mostly labels the synchronizing runs "E above tolerance".

‡ State 2 is a long chaotic transient. See below.

§ State 6's positive λ is a finite-window result. See below.

## Long-time behaviour of three presets

The classification uses 3500 steps, as in the paper. Three presets behave differently over longer runs, and the paper's own Sec. VII.D reports similar window sensitivity for state 6.

**State 1 (A: periodic cluster).** E of a synchronizing run falls through 10⁻⁸ at 2350–2410 steps (52 of 60 starts; the timing is almost deterministic). The median E is 9×10⁻⁶ at step 1500 and 2×10⁻¹² at step 3500. The mean E over steps 1500–3500 is therefore about 10⁻⁶, which is above E_tol, so the stated protocol labels these runs "one group, E above tolerance" rather than "synchronized periodic". Under the paper's exact protocol with 50 starts the script gives 9 periodic cluster, 40 one-group-above-tolerance, and 1 incoherent (regular). The 10 % / 90 % split between cluster and one-group outcomes matches the paper, but the paper reports the 90 % as synchronized periodic with a median E of 8.6×10⁻¹⁹. With the stated 1500-step transient the script's median E over 50 starts is 5×10⁻⁷. With a 5000-step transient (the paper's spectrum transient) it is 1.5×10⁻¹⁸, the same order as the paper's value, so the paper's table most likely used the longer transient. In the GUI the "synchronized (periodic)" label first appears at about 2460–2520 steps after the last reset (17 of 20 starts within 6000 steps; the other three stay in clusters).

**State 2 (A: chaotic cluster).** The chaotic cluster is a long transient, not a permanent attractor, for part of the initial conditions. Of 30 random starts, the fraction that reach complete synchronization (E ≤ 10⁻⁸, λ ≈ −0.168) is 0/30 by 3500 steps, 4/30 by 20 000, 9/30 by 50 000 and 12/30 by 10⁵. Collapse from ~37 groups to N_c ≤ 3 is fast: median 400 steps, interquartile range 350–512, slowest of 40 starts 1850. Under the paper's exact protocol, a first sample of 50 starts gave 41 chaotic cluster, 5 labelled chaotic incoherent (median N_c > 3), 3 one-group-above-tolerance and 1 synchronized periodic. A further 300 starts (N_c and E only, no λ) gave 89 % cluster, 7 % one group and 4 % with N_c > 3. The paper's Table II gives 92 % chaotic cluster and 8 % synchronized periodic. The two are compatible within sampling error: at a 4 % incoherent rate, 0 of 50 occurs about 13 % of the time. This is the default GUI preset, so a long run may collapse to synchronization.

**State 6 (B: chaotic cluster).** The running λ keeps falling as the window grows: +0.014 at 2000 steps, +0.010 at 5000, +0.0042 at 20 000, +0.0017 at 50 000, +0.0008 at 10⁵ (start 0; other starts agree to within about 0.0002 at 10⁵). In 10 000-step blocks λ is +0.006 to +0.009 for steps 1500–11 500, +0.001 to +0.002 for the next block, and indistinguishable from 0 afterwards (6 of 6 starts). E stays near 1.7×10⁻², and the median N_c is 1 or 2 depending on the start and window. That is a continuous spread of x values with every gap below η, not synchronization. By the script's own rule a window of about 10⁵ steps would label this state neutral rather than chaotic. At the paper's 5000 + 20 000 window the script reproduces the paper's λ₁ = +0.0026. The paper's complete-spectrum result for this state (21 exponents above 10⁻³ after 20 000 steps) is not reproduced here. Since the leading exponent only drops below 10⁻³ after about 10⁵ steps, counts of exponents near that threshold depend on the window.

## Reading the results

- **Clusters are not automatically a coupling effect.** Compare with ε = 0 (drag ε to 0, or read the `--check` column). State 5 has N_c = 3 with or without coupling. All 200 uncoupled starts settle on the single map's period-4 cycle, so its groups are that cycle seen at different phases. There are only three groups because two of the four x-values on the cycle lie 0.036 apart, below η = 0.05. With η = 0.025, one of the paper's sensitivity values, the same state reads N_c = 4. State 2 goes from about 37 groups uncoupled to 2 coupled, so there the organisation is produced by the coupling.
- **Coupling can also disorder.** State 7 is a regular 3-group state at ε = 0 (all 200 uncoupled starts are period-3 with well-separated x-values) and chaotic incoherent at ε = 0.1756.
- **N_c is an amplitude-gap measure on x at one instant.** It does not establish synchronization: N_c = 1 can come with E ≫ E_tol (state 6 at long times), and in chaotic states its instantaneous value fluctuates around the median.
- **"Chaotic cluster" is a statement about the observation window.** States 2 and 6 are chaotic clusters over the paper's 3500-step window, but state 2 can synchronize later and state 6's exponent decays toward zero.
- **Multistability.** Outcomes depend on initial conditions (states 1 and 2). For protocol-faithful results use **Reset ICs** after changing parameters.

## Validation and limits

Compared against arXiv v2 of the paper.

**Checked against independent implementations** (throwaway scripts, not part of this repo):

- the vectorised map against a per-node scalar loop, for k = 1, 2, 3, 5, 7 and N from 7 to 50, agreeing to rounding error;
- the two-trajectory λ against a tangent-vector calculation with the analytic Jacobian, on all eight presets (agreement within about 0.002);
- model equations, thresholds, preset parameters and quoted λ₁ values against the paper's text and tables;
- `--check --trials 4` output against the table above (exact);
- GUI semantics (slider keeps state, preset re-initialises, Kick statistics) headlessly under the Agg backend with simulated widget callbacks.

**Agreement with the paper.** At the paper's windows the script reproduces λ₁ for all eight states. N_c agrees for states 0, 2, 3, 4, 5, 6 and 7 (state 7: 35 in the four-trial table, 36 with 50 starts, 36 in the paper; state 5: 3 matches Table V, not the text). Median E over 50 starts under the paper's protocol matches Table V for states 5, 6 and 7 (8.7 vs 8.5; 1.6×10⁻² vs 1.2×10⁻²; 4.42 vs 4.43) and for state 0 (both essentially zero). State 1 matches in its cluster / synchronized split, and in its median E when the transient is 5000 steps rather than the stated 1500. State 6 reproduces the paper's own sensitivity to the observation window. State 2's chaotic-cluster / synchronized split agrees with Table II within sampling error, and the script shows a long synchronization transient that the paper does not appear to discuss.

**Open discrepancies** (on the paper's side, or unexplained).

- State 1: the paper's median E of 8.6×10⁻¹⁹ is reproduced with a 5000-step transient, not with the stated 1500 steps.
- State 4: the paper's median E of 4.85×10⁻¹⁴ is reproduced by neither (script: 3×10⁻⁴⁴ at 1500 steps, 6×10⁻¹⁴⁰ at 5000). No single transient explains both this entry and state 1's, so the cause is unknown.
- State 5: the paper's text says N_c = 2 for periodic clusters while its Table V gives 3.

**Not implemented or not tested:**

- complete Lyapunov spectra, so the paper's hyperchaos counts (19, 21 and 50 positive exponents) are untested;
- the 200 × 200 (μ, ε) parameter scans;
- N ≠ 50 (the paper reports N = 25 and 100 results that were not reproduced);
- the dynamics for k > 1 (only the map's implementation was checked);
- a desktop matplotlib backend (only Agg was used). With N = 4 or 5 the k slider has a single value and matplotlib warns.

## Reference

H. O. Fatoyinbo and I. Ghosh, *Collective Phase Reorganization and Cluster Synchronization in Networks of Coupled Gumowski–Mira Maps*, arXiv:2607.03686.
