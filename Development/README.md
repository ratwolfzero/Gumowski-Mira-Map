# Coupled Gumowski–Mira ring

Interactive simulation of a ring of diffusively coupled Gumowski–Mira (GM) maps, following the model of Fatoyinbo & Ghosh ([arXiv:2607.03686](https://arxiv.org/abs/2607.03686)). The GM map itself (definition, history, parameters, attractors) is covered in the [root README](../README.md). This file covers only the coupled system.

## Model

N identical nodes (default N = 50) on a ring with periodic boundaries, coupled through x only:

```
F(x)  = μx + 2(1 − μ)x² / (1 + x²)
u_i   = y_i + a·y_i(1 − b·y_i²) + F(x_i)
x_i'  = (1 − ε)·u_i + ε/(2k) · Σ_{d=1..k} (x_{i−d} + x_{i+d})
y_i'  = −x_i + F(x_i')
```

- Neighbours enter through their current x, not through their updated u.
- k = 1 is the paper's nearest-neighbour ring. k > 1 is an extension added in this script.
- ε = 0 gives N independent GM maps, used below as a control.
- Initial conditions: x_i, y_i drawn independently from U[−1, 1].
- If |x| or |y| exceeds 10⁶, the network is re-seeded.

## Run

Requires `numpy` and `matplotlib`.

```
python coupled_gm_ring.py                      # interactive window
python coupled_gm_ring.py --preset 5           # start from paper state 0–7 (default 2)
python coupled_gm_ring.py --n 100 --seed 3
python coupled_gm_ring.py --check --trials 5   # headless: classify every preset, with ε = 0 control
```

GUI controls: sliders for ε, μ, a, b, k and steps per frame; **Reset ICs** (new random start); **Kick** (Gaussian noise, σ = 0.2, added to every x_i); space bar pauses. Moving a slider keeps the current state. Only **Reset ICs** and selecting a preset re-initialise.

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
| N_c = 1, E ≤ E_tol | synchronized (periodic / neutral / chaotic by λ) |
| 2 ≤ N_c ≤ 3, E > E_tol | periodic / neutral / chaotic cluster |
| N_c > 3 | incoherent (chaotic if λ > λ_tol) |

Deviations from the paper's protocol: the GUI reports E (mean) and N_c (median) over the last 200 steps, and `--check` uses the 2000 steps after settling. The paper samples N_c at 20 times over 2000 steps. N_c = 1 with E > E_tol is outside the paper's table and is labelled separately.

## Presets

States 0–7 are the paper's representative states (Figs. 5–6). Script values come from `--check --trials 4` (N = 50, 1500 settling + 2000 measured steps): median N_c, and λ range over runs. "Paper λ₁" is the leading exponent of the paper's complete spectrum (20 000 steps).

| # | State | a, b | μ | ε | N_c | N_c at ε = 0 | λ (script) | λ₁ (paper) |
|---|---|---|---|---|---|---|---|---|
| 0 | A: synchronized fixed point | 0.01, 0.05 | 0.5760 | 0.2940 | 1 | 12 | −0.169 | −0.169 |
| 1 | A: periodic cluster (multistable†) | 0.01, 0.05 | 0.4918 | 0.0174 | 1† | 6 | −0.004 | −0.004 |
| 2 | A: chaotic cluster | 0.01, 0.05 | −0.5760 | 0.2928 | 2 | 37 | +0.11 … +0.20 | +0.159 |
| 3 | A: chaotic incoherent | 0.01, 0.05 | −0.4942 | 0.0992 | 41 | 42 | +0.36 … +0.37 | +0.376 |
| 4 | B: synchronized fixed point | 0.33, 0.10 | 0.4100 | 0.2940 | 1 | 27 | −0.031 | −0.031 |
| 5 | B: periodic cluster | 0.33, 0.10 | −0.1046 | 0.0060 | 3 | 3 | −0.44 | −0.441 |
| 6 | B: chaotic cluster | 0.33, 0.10 | 0.5351 | 0.2477 | 2 | 10 | +0.014 … +0.015 | +0.0026 |
| 7 | B: chaotic incoherent | 0.33, 0.10 | −0.5735 | 0.1756 | 35 | 3 | +0.40 … +0.41 | +0.407 |

† State 1 over 10 random starts and 20 000 steps: 7 synchronized (E → 10⁻⁶⁷), 3 stayed in 2–4 clusters. The paper reports 90 % / 10 %.

## Reading the results

- **Clusters are not automatically a coupling effect.** Compare with ε = 0 (drag ε to 0, or read the `--check` column). State 5 has N_c = 3 with or without coupling: its groups are the single map's own period-4 cycle seen at different phases. State 2 goes from about 37 groups uncoupled to 2 coupled, so there the organisation is produced by the coupling.
- **Coupling can also disorder.** State 7 is a regular 3-group state at ε = 0 and chaotic incoherent at ε = 0.1756.
- **N_c is an amplitude-gap measure on x at one instant.** It does not establish synchronization, and in chaotic states its instantaneous value fluctuates around the median.
- **λ is a single finite-time exponent.** The script cannot distinguish chaos from hyperchaos. The paper does this with a complete QR spectrum, which is not implemented here.
- **Multistability.** Outcomes depend on initial conditions (state 1). For protocol-faithful results use **Reset ICs** after changing parameters.

## Validation and limits

- N_c and λ agree with the paper to within finite-time scatter for states 0, 2, 3, 4, 5 and 7. State 1 agrees qualitatively (multistable). State 6 agrees in N_c and in the sign of λ only; the magnitude differs from the paper's, and the paper reports this state is sensitive to observation window and N.
- Not implemented or tested: complete Lyapunov spectra, the 200 × 200 (μ, ε) parameter scans, N ≠ 50, and k > 1.
- The GUI was tested headlessly (Agg backend, simulated widget callbacks), not on a desktop backend.

## Reference

H. O. Fatoyinbo and I. Ghosh, *Collective Phase Reorganization and Cluster Synchronization in Networks of Coupled Gumowski–Mira Maps*, arXiv:2607.03686.
