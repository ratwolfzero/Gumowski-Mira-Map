# Coupled Gumowski–Mira ring

Interactive simulation of a ring of diffusively coupled Gumowski–Mira (GM) maps, following the model of Fatoyinbo & Ghosh ([arXiv:2607.03686](https://arxiv.org/abs/2607.03686), v2 of 26 Nov 2026). The GM map itself (definition, history, parameters, attractors) is covered in the [root README](../README.md). This file covers only the coupled system.

The script was compared with the paper **and** with the authors' own code, `NetworkGMmap.ipynb` in [ratwolfzero/Coupled-Gumowski-Mira-Maps](https://github.com/ratwolfzero/Coupled-Gumowski-Mira-Maps) (referred to below as "the authors' notebook"). Where the paper's text and the authors' notebook disagree, both are listed (see "Paper versus authors' notebook"). The authors' `isolatedGMmap.ipynb` was not compared.

## Model

N identical nodes (default N = 50) on a ring with periodic boundaries, coupled through x only:

```
F(x)  = μx + 2(1 − μ)x² / (1 + x²)
u_i   = y_i + a·y_i(1 − b·y_i²) + F(x_i)
x_i'  = (1 − ε)·u_i + ε/(2k) · Σ_{d=1..k} (x_{i−d} + x_{i+d})
y_i'  = −x_i + F(x_i')
```

- Neighbours enter through their current x, not through their updated u.
- k = 1 is the paper's nearest-neighbour ring. k > 1 is an extension added in this script (not in the paper).
- ε = 0 gives N independent GM maps, used below as a control.
- Initial conditions: x_i, y_i drawn independently from U[−1, 1].
- If |x| or |y| exceeds 10⁶, the network is re-seeded. (The paper and the authors' notebook label such trajectories "undefined", with an escape bound of 10⁸.)

## Run

Requires `numpy` and `matplotlib`.

```
python coupled_GM_maps.py                      # interactive window
python coupled_GM_maps.py --preset 5           # start from paper state 0–7 (default 2)
python coupled_GM_maps.py --n 100 --seed 3
python coupled_GM_maps.py --check --trials 5   # headless: classify every preset, with ε = 0 control
```

`--check` costs roughly 6 s per trial on one core (8 presets, each run coupled and at ε = 0); the default is `--trials 10`.

GUI controls: sliders for ε, μ, a, b, k and steps per frame; **Reset ICs** (new random start); **Kick** (Gaussian noise, σ = 0.2, added to every x_i, y untouched); space bar pauses. Moving a slider keeps the current state and restarts the settling clock and the λ average. Only **Reset ICs** and selecting a preset re-initialise; selecting a preset also sets k = 1.

Slider ranges are wider than the region the paper explored:

| | GUI slider | Paper |
|---|---|---|
| μ | [−0.9, 0.9] | [−0.6, 0.6] |
| ε | [0, 0.5] | [0, 0.30] |
| (a, b) | a ∈ [0, 0.4], b ∈ [0.01, 0.2] | two pairs only: (0.01, 0.05) and (0.33, 0.10) |
| k | 1 … min(10, N/2 − 1) | 1 |

Outside the paper's region nothing here has been compared with the paper. In 150 random points of the full slider box (3000 steps each) the 10⁶ re-seed never triggered.

## Diagnostics

Definitions follow the paper.

| Quantity | Definition |
|---|---|
| E | Variance of the x_i about their mean (not normalised): (1/N) Σ (x_i − x̄)² |
| N_c | Sort the x_i; N_c = 1 + number of adjacent gaps larger than η = 0.05 |
| λ | Largest Lyapunov exponent, two-trajectory method: perturbation 10⁻⁸, renormalised every step, averaged after 1500 settling steps. Finite-time estimate. |

State label (paper Table IV; λ_tol = 10⁻³, E_tol = 10⁻⁸, N_c* = 3):

| Condition | State |
|---|---|
| N_c = 1, E ≤ E_tol | synchronized (periodic / neutral / chaotic by λ; fixed points count as period-1, as in the paper) |
| 2 ≤ N_c ≤ 3, E > E_tol | periodic / neutral / chaotic cluster |
| N_c > 3 | incoherent (chaotic if λ > λ_tol) |
| N_c = 1, E > E_tol | labelled "one group, E above tolerance (not yet synchronized)". Table IV has no row for this case and says N_c = 1 cannot be a cluster. The authors' notebook nevertheless labels it a cluster. |

The label is "settling …" in the GUI until λ is available (at least 200 samples after 1500 settling steps, i.e. 1700 steps after the last reset, kick or slider move).

### Protocols compared

The paper's Sec. III describes one protocol, but the authors' notebook uses two. The parameter scans (Figs. 3–4) use the first; the multi-initial-condition study and the representative states (Table II, Table V, Figs. 5–6) use the second, which the paper does not describe.

| | Paper text (Sec. III) | Authors' scan | Authors' verification (Tables II, V) | `--check` | GUI |
|---|---|---|---|---|---|
| Grid | 200 × 200 | **500 × 500** | single points | – | – |
| Transient | 1500 | 1500 | **5000** | 1500 | 1500 (for λ) |
| E | mean over 2000 | mean over 2000 | mean over 3000 | mean over 2000 | mean, last 200 |
| N_c | 20 samples, rounded **median** | 20 samples, rounded **mean** | 30 samples, rounded median | median of all 2000 steps | median, last 200 |
| λ window | 3000 | 3000 | 5000 | **2000** | running, from 200 samples |
| N_c = 1 and E > E_tol | not a cluster | labelled cluster | labelled cluster | separate label | separate label |
| Divergence | "undefined" | undefined (bound 10⁸) | undefined (bound 10⁸) | re-seeded (10⁶) | re-seeded (10⁶) |
| Complete spectrum (QR) | 5000 + 20 000 | – | – (separate cell: 5000 + 20 000) | not implemented | not implemented |

The grid size is established by the authors' representative points: for example μ = 0.575952 sits at exactly index 489 of a 500-point grid and at index 195.012 of a 200-point grid.

### How far λ can be trusted

λ is one finite-time number, so it cannot separate chaos from hyperchaos (the paper does that with the full spectrum). It also has limited resolution. In chaotic regimes the exponent fluctuates by roughly ±0.02 between 10 000-step blocks (state 2), so λ_tol = 10⁻³ is only a meaningful boundary for regular states, and the GUI's 200-sample estimate is coarser still. Near-zero values can also be long transients (state 6 below): the running mean then decays as 1/T instead of converging.

## Presets

States 0–7 are the paper's representative states (Figs. 5–6). Script values come from `--check --trials 4` (N = 50, 1500 settling + 2000 measured steps): median N_c over runs, and λ range over runs. The presets use the paper's 4-decimal parameters; the authors' grid values have full precision (for example μ = 0.535070140…, ε = 0.247695390…). For regular states this makes no difference. For chaotic states, details such as exponent counts change measurably (state 6 below), though statistics do not.

| # | State | a, b | μ | ε | N_c (script) | N_c at ε = 0 | N_c (paper) |
|---|---|---|---|---|---|---|---|
| 0 | A: synchronized fixed point | 0.01, 0.05 | 0.5760 | 0.2940 | 1 | 12 | 1 |
| 1 | A: periodic cluster (multistable†) | 0.01, 0.05 | 0.4918 | 0.0174 | 1† | 6 | 1† |
| 2 | A: chaotic cluster (metastable‡) | 0.01, 0.05 | −0.5760 | 0.2928 | 2 | 37 | 2 |
| 3 | A: chaotic incoherent | 0.01, 0.05 | −0.4942 | 0.0992 | 41 | 42 | 41 |
| 4 | B: synchronized fixed point | 0.33, 0.10 | 0.4100 | 0.2940 | 1 | 27 | 1 |
| 5 | B: periodic cluster | 0.33, 0.10 | −0.1046 | 0.0060 | 3 | 3 | 3 (median of 50 starts); 2 for the displayed realization |
| 6 | B: chaotic cluster (long transient§) | 0.33, 0.10 | 0.5351 | 0.2477 | 2 | 10 | 2 |
| 7 | B: chaotic incoherent | 0.33, 0.10 | −0.5735 | 0.1756 | 35 | 3 | 36 |

Largest Lyapunov exponent, same states, in three windows:

| # | λ, `--check` window (1500 + 2000) | λ, paper's spectrum window (5000 + 20 000) | λ₁ paper (complete QR spectrum, same window) |
|---|---|---|---|
| 0 | −0.169 | −0.1691 | −0.1691 |
| 1 | −0.004 | −0.0038 | −0.0038 |
| 2 | +0.11 … +0.20 | +0.142, +0.149 in 2 of 4 runs; the other 2 had synchronized part-way through, giving −0.09, −0.10 | +0.1592 |
| 3 | +0.36 … +0.37 | +0.374 … +0.379 | +0.3761 |
| 4 | −0.031 | −0.0315 | −0.0315 |
| 5 | −0.44 | −0.4402 … −0.4404 | −0.4405 |
| 6 | +0.014 … +0.015 | +0.0022 … +0.0030 | +0.0026 |
| 7 | +0.40 … +0.41 | +0.4055 … +0.4089 | +0.4071 |

Compare like with like. The paper's λ₁ is a 20 000-step quantity and the `--check` column is a 2000-step one. The paper also reports finite-time exponents for the two displayed chaotic-cluster realizations, +0.132 (state 2) and +0.0061 (state 6). These come from the authors' verification protocol (5000-step transient, 5000-step λ window), and the authors' saved output gives +0.132286 and +0.006120 for the seeds they display.

† State 1 is multistable. Over 100 random starts and 20 000 steps, 89 synchronized (E → 10⁻⁶⁷) and 11 stayed in 2–4 clusters (five with N_c = 2, five with 3, one with 4). The paper's 50-start study reports 90 % / 10 %, and the authors' saved output has 45 synchronized and 5 cluster outcomes.

‡ State 2 is a long chaotic transient. See below.

§ State 6's positive λ, and its hyperchaos in the paper, are finite-window results. See below.

## Long-time behaviour of three presets

The paper's classification is explicitly finite-time. Three presets behave differently over longer runs, and the paper's own Sec. VII.D reports window sensitivity for state 6.

**State 1 (A: periodic cluster).** E of a synchronizing run falls through 10⁻⁸ at 2350–2410 steps (52 of 60 starts; the timing is almost deterministic). The median E is 9×10⁻⁶ at step 1500 and 2×10⁻¹² at step 3500. With the Sec. III protocol (1500-step transient) the mean E over the window is therefore about 10⁻⁶, above E_tol, so this script labels these runs "one group, E above tolerance". With the Sec. III protocol and 50 starts it gives 9 periodic cluster, 40 one-group-above-tolerance and 1 incoherent (regular). Table II and Table V, however, come from the authors' verification code with a **5000-step transient**, and there the median E is 8.6×10⁻¹⁹ in the authors' saved output (8.625×10⁻¹⁹), which this script reproduces to the digit on identical seeds (see "Validation"). With a 5000-step transient and a 2000-step window, 50 starts give a median E of 1.5×10⁻¹⁸. In the GUI the "synchronized (periodic)" label first appears at about 2460–2520 steps after the last reset (17 of 20 starts within 6000 steps; the other three stay in clusters).

**State 2 (A: chaotic cluster).** The chaotic cluster is a long transient, not a permanent attractor, for part of the initial conditions. Of 30 random starts, the fraction that reach complete synchronization (E ≤ 10⁻⁸, λ ≈ −0.168) is 0/30 by 3500 steps, 4/30 by 20 000, 9/30 by 50 000 and 12/30 by 10⁵. Collapse from ~37 groups to N_c ≤ 3 is fast: median 400 steps, interquartile range 350–512, slowest of 40 starts 1850. Under the Sec. III protocol, a first sample of 50 starts gave 41 chaotic cluster, 5 labelled chaotic incoherent (median N_c > 3), 3 one-group-above-tolerance and 1 synchronized periodic. A further 300 starts (N_c and E only, no λ) gave 89 % cluster, 7 % one group and 4 % with N_c > 3. The paper's Table II gives 92 % chaotic cluster and 8 % synchronized periodic (the authors' saved output: 46 and 4 of 50 with the 5000-step transient). The two are compatible within sampling error: at a 4 % incoherent rate, 0 of 50 occurs about 13 % of the time. This is the default GUI preset, so a long run may collapse to synchronization.

**State 6 (B: chaotic cluster).** The running λ keeps falling as the window grows: +0.014 at 2000 steps, +0.010 at 5000, +0.0042 at 20 000, +0.0017 at 50 000, +0.0008 at 10⁵ (start 0; other starts agree to within about 0.0002 at 10⁵). In 10 000-step blocks λ is +0.006 to +0.009 for steps 1500–11 500, +0.001 to +0.002 for the next block, and indistinguishable from 0 afterwards (6 of 6 starts). E stays near 1.7×10⁻², and the median N_c is 1 or 2 depending on the start and window; that is a continuous spread of x values with every gap below η, not synchronization. At the paper's 5000 + 20 000 window the script reproduces the paper's λ₁ = +0.0026.

The paper's complete-spectrum result for this state, 21 exponents above 10⁻³, depends on the window as well. For the authors' displayed realization (seed 30960938, exact grid parameters), the authors' own `calculate_full_spectrum` and an independent QR implementation agree to all printed digits and reproduce Table V (λ₁ = 2.604×10⁻³, n₊ = 21 at T = 20 000). The exponent count falls steadily as the accumulation window grows:

| T (post-transient steps) | 2000 | 5000 | 10 000 | 15 000 | 20 000 | 30 000 | 40 000 | 50 000 | 100 000 |
|---|---|---|---|---|---|---|---|---|---|
| λ₁ (×10⁻³) | 7.39 | 6.32 | 4.62 | 3.43 | 2.60 | 1.68 | 1.25 | 1.00 | 0.50 |
| n₊ (λᵢ > 10⁻³) | 40 | 38 | 34 | 26 | 21 | 9 | 3 | 1 | 0 |

The product λ₁·T stays near 50 for T ≥ 5×10⁴, so the cumulative stretching saturates and λ₁ → 0: the positive exponents come from a long chaotic transient. Other starts at the preset parameters give the same picture (n₊ = 14–19 at T = 20 000, and 0 at T ≥ 5×10⁴). Rounding μ and ε to six decimals changes n₊ at T = 20 000 from 21 to 16, so this state is sensitive to parameters at the 10⁻⁷ level. The paper monitored only up to T = 20 000, where the count was still falling (40, 38, 34, 26, 21).

The other hyperchaos counts hold up. For state 2, the starts that stay chaotic give n₊ = 18–19 from T = 5000 to 5×10⁴ (one start synchronizes at once and gives n₊ = 0, λ₁ = −0.168). For both incoherent states n₊ = 50 at T = 5000 and 20 000.

## Reading the results

- **Clusters are not automatically a coupling effect.** Compare with ε = 0 (drag ε to 0, or read the `--check` column). State 5 has N_c = 3 with or without coupling. All 200 uncoupled starts settle on the single map's period-4 cycle, so its groups are that cycle seen at different phases. Two of the four x-values on the cycle lie 0.036 apart, below η = 0.05, so a state with all four phases populated reads N_c = 3 (η = 0.025 would give 4). With coupling the count is realization-dependent: in the authors' 50 starts N_c is 2 or 3 (median 3), and the realization shown in Fig. 6 has N_c = 2. That is why the paper's text says 2 and its Table V says 3. State 2 goes from about 37 groups uncoupled to 2 coupled, so there the organisation is produced by the coupling.
- **Coupling can also disorder.** State 7 is a regular 3-group state at ε = 0 (all 200 uncoupled starts are period-3 with well-separated x-values) and chaotic incoherent at ε = 0.1756.
- **N_c is an amplitude-gap measure on x at one instant.** It does not establish synchronization: N_c = 1 can come with E ≫ E_tol (state 6 at long times), and in chaotic states its instantaneous value fluctuates around the median.
- **"Chaotic cluster" is a statement about the observation window.** States 2 and 6 are chaotic clusters over the paper's 3500-step window, but state 2 can synchronize later and state 6's exponents decay toward zero.
- **Multistability.** Outcomes depend on initial conditions (states 1 and 2). For protocol-faithful results use **Reset ICs** after changing parameters.

## Validation and limits

**Checked against independent implementations** (throwaway scripts, not part of this repo):
- the vectorised map against a per-node scalar loop, for k = 1, 2, 3, 5, 7 and N from 7 to 50, agreeing to rounding error;
- the map against the authors' batched step (`coupled_step_batch`): bit-identical over 8000 steps at four parameter points, including chaotic ones;
- the two-trajectory λ against a tangent-vector calculation with the analytic Jacobian, on all eight presets (agreement within about 0.002);
- the script against the authors' per-realization verification function on identical seeds (same x, y draws and parameters, 5000/3000/5000/30 protocol): for regular states (A periodic cluster, five realizations; A chaotic cluster, one synchronizing realization; B periodic cluster) λ agrees to 6 digits and E to 4, with identical N_c. For chaotic states the numbers agree statistically but not digit for digit, because the authors' single-trajectory function writes `b*Y**2` where their batched function writes `b*Y*Y`, which differs in the last bit and is amplified by chaos;
- the authors' batched scan code, rerun on a 50 × 50 grid, against their saved 500 × 500 phase fractions (Case A: 52.4 / 2.5 / 44.8 % synchronized periodic / periodic cluster / incoherent against 53.1 / 2.5 / 43.9 %; Case B: 6.3 / 1.3 / 91.9 % against 5.8 / 1.2 / 92.4 %);
- a QR Lyapunov spectrum (Σλᵢ = ⟨log|det J|⟩ to 10⁻¹⁶) against the authors' own spectrum function: identical to all printed digits at every checkpoint;
- model equations, thresholds, preset parameters and quoted values against the paper's text and tables, and the Table V values against the authors' saved output;
- `--check --trials 4` output against the table above (exact);
- GUI semantics (slider keeps state, preset re-initialises, Kick statistics) headlessly under the Agg backend with simulated widget callbacks.

**Agreement.** At the paper's windows the script reproduces λ₁ for all eight states. N_c agrees for states 0, 2, 3, 4, 5, 6 and 7 (state 7: 35 in the four-trial table, 36 with 50 starts, 36 in the paper). Median E over 50 starts matches Table V for states 0, 5, 6 and 7 under the paper-text protocol, and for state 1 with the 5000-step transient that the authors' code actually uses. State 2's chaotic-cluster / synchronized split agrees with Table II within sampling error.

### Paper versus authors' notebook

These are differences between the paper's text and the code that produced its results. They are not caused by this script, which follows the paper's text where the two differ.

- **Grid.** Text and Fig. 3–4 captions say 200 × 200; the notebook runs 500 × 500.
- **Protocol for Tables II and V.** Sec. III describes a 1500-step transient; the verification code uses 5000 (observation 3000, λ 5000, 30 cluster samples).
- **Cluster number in the scan.** Text and the Fig. 3c / 4c captions say "rounded median"; the scan stores a rounded mean. On the 50 × 50 rerun the two differ at 18 % (Case A) and 37 % (Case B) of grid points, but the phase label changes at only 0.3 % and 0.1 %.
- **N_c = 1 with E > E_tol.** Table IV and the text say this is not a cluster; the notebook labels it one. On the 50 × 50 rerun, 17 % (Case A) and 39 % (Case B) of the cells labelled "cluster" are of this kind. Under the Table IV rule the cluster area is 2.4 % (A) and 1.1 % (B) of the plane instead of 2.8 % and 1.8 %.
- **Cluster prevalence.** The text calls periodic clusters "substantial portions" of the plane in both cases. The notebook's saved 500 × 500 summary gives 2.5 % (A) and 1.2 % (B); synchronized periodic is 53.1 % (A) and 5.8 % (B), incoherent 43.9 % and 92.4 %.
- **Table V, state 4.** The paper prints E = 4.85×10⁻¹⁴; the authors' saved output is 4.854×10⁻¹⁴⁰ (exponent typo). This script gives 6×10⁻¹⁴⁰ with a 5000-step transient.
- **Hyperchaos of state 6.** n₊ = 21 is a T = 20 000 result that falls to 0 by T = 5×10⁴ (above).
- **Missing from the repository.** The observation-window and threshold sweeps (Sec. VII.D) and the N = 25 / 100 study (Sec. VII.E) are not in the two notebooks.

**Not implemented or not tested:**
- complete Lyapunov spectra in this script (the spectra above were computed with separate code);
- the 500 × 500 scans (only a 50 × 50 rerun of the authors' code);
- N ≠ 50, including the paper's N = 25 and 100 results;
- the dynamics for k > 1 (only the map's implementation was checked);
- a desktop matplotlib backend (only Agg was used). With N = 4 or 5 the k slider has a single value and matplotlib warns.

## Reference

H. O. Fatoyinbo and I. Ghosh, *Collective Phase Reorganization and Cluster Synchronization in Networks of Coupled Gumowski–Mira Maps*, arXiv:2607.03686.
