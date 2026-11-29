# D8 — Matched-Calibration Model Comparison

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d8_matched_calibration.py` (read-only; frozen files untouched; all fitting via an
independent wrapper). Neutral investigation — **no superiority/inferiority/novelty assumed**.
Agreement with HH = agreement with **this reference generator**, not biological truth.

## 1. Research questions

Under **matched calibration** and **held-out** dynamical tests, does U(1) offer predictive or
explanatory value that established models (FHN, Morris–Lecar, AdEx) do not? Final question is
answered only by the evidence and left partly open.

## 2. Model equations and parameter definitions

| model | state (dim) | free params (Track B) | fixed / notes |
|---|---|---|---|
| **U(1)** (frozen) | `(r,φ)` (2) | `A, p1, p2, Vmid` | published `s(I), ω, c_n` **held fixed** (frozen-evidence constraint) — documented limitation; `V=Vmid+r cosφ` |
| **HH** (frozen) | `(V,m,h,n)` (4) | — (reference generator) | standard squid-axon |
| **FHN** | `(v,w)` (2) | `I, ε, α, β` (affine `V=αv+β`) | `a=0.7,b=0.8` fixed |
| **Morris–Lecar** | `(V,w)` (2) | `I, φ, g_Ca, g_K, β` | Rinzel standard `C,g_L,E_·,V1..4` |
| **AdEx** | `(V,w)` (2) | `I, a, V_T, β` | Naud/Brette standard `C,g_L,E_L,Δ_T,τ_w` |

Parameter counts and state dimensions are **not** forced equal (per instructions).

## 3. Reference dataset provenance

Frozen classical HH (`hh_reference.simulate_hh`), `DT=0.05 ms`, `DUR=200 ms`, transient 100 ms
(≥100 ms needed for HH to settle into repetitive firing). Observables per current: post-transient
voltage, firing rate, peak-to-trough (ptp). **Limitation:** HH is a reference *model*, not ground
truth; agreement establishes reference-agreement only.

## 4. Training / validation / test partitioning (fixed BEFORE calibration)

| split | currents | role |
|---|---|---|
| **train** | 26.28, 35 (firing) | calibration |
| **validation** | 20 (transition), 40 | diagnostics |
| **held-out test** | 30 (intermediate) | interpolation + full-trajectory prediction |

No leakage: held-out current 30 is never used in fitting. Held-out IC/perturbation tests (B,C) are
**not run** — the models have non-equivalent state spaces, so a matched IC cannot be imposed
identically (documented limitation, not hidden). Primary predictive test = held-out current (A) +
full post-transient trajectory nRMSE (D).

## 5. Frozen-baseline comparison (Track A, no refit)

| model | I=26.28 rate (HH 94.9) | ptp (HH 94.2) | I=35 rate (HH 104.4) | ptp (HH 87.9) |
|---|---|---|---|---|
| U(1) frozen | 278.9 | 93.6 | 270.7 | 87.0 |

U(1) frozen matches HH **amplitude (ptp)** closely but **rate ~2.9× high** — the documented
published-Eq. 20 phase convention gap (D5), not a dynamical failure.

## 6. Matched-calibration methodology (Track B)

Common observable-space objective (equal weights `W_V=W_rate=W_ptp=1`, fixed **a priori**):
`r = [ (Ṽ_m−Ṽ_h)/ptp_h ; (rate_m−rate_h)/max(rate_h,1) ; (ptp_m−ptp_h)/max(ptp_h,1) ]`, where `Ṽ`
is the **mean-centered** voltage (shape, not model-specific baseline offset). Fit by bounded
multi-start `least_squares` (TRF), 2 starts, `max_nfev=15`, LSODA/RK45 model sims at `rtol=1e-6`.
Residual downsampled (stride 20) for fitting; full resolution for held-out metrics. Weights chosen
before seeing held-out results. Per-model bounds documented in `MODELS`. Failed fits retained.

## 7. Calibration results (training)

| model | k | rank/k | cond | nfev | ok | RSS | AIC | BIC |
|---|---:|---:|---:|---:|:--:|---:|---:|---:|
| U(1) | 4 | 3/4 | ∞ | 15 | False | 35.8 | −352 | −339 |
| FHN | 4 | 3/4 | ∞ | 13 | True | 21.8 | −455 | −441 |
| Morris–Lecar | 5 | 5/5 | 9.2e10 | 15 | False | 13.4 | **−553** | **−537** |
| AdEx | 4 | 0/4 | ∞ | 1 | True | 4.0e9 | 55353 | 55378 |

- **AdEx fit failed** (rank 0, stuck at x0, RSS 4e9) — retained negative result.
- U(1)/FHN have one degenerate parameter direction (rank 3/4); ML is full-rank but **practically
  ill-conditioned** (cond 9e10). ML achieves the best training RSS/AIC/BIC.

## 8. Held-out predictive performance (frozen fitted params)

| model | I=30 (TEST) nRMSE / rate_err / ptp_err | I=20 (val) | I=40 (val) |
|---|---|---|---|
| U(1) | 0.370 / 1.838 / 0.137 (rate 281 vs 99) | 8.95 / 2.22 / 24.8 | 0.378 / 1.475 / 0.159 |
| FHN | 0.236 / 2.190 / 0.791 (rate 316 vs 99) | 1.97 / 2.50 / 4.63 | 0.260 / 1.903 / 0.772 |
| Morris–Lecar | 0.228 / 1.000 / 0.887 (rate 0 vs 99) | 0.91 / 1.00 / 2.03 | 0.250 / 1.00 / 0.878 |
| AdEx | INVALID / fit-fail | — | — |

- **No model predicts held-out rate well.** U(1)/FHN overpredict ~2.8–3.2×; ML **fails to fire**
  at the held-out current (rate 0); AdEx failed to calibrate.
- **Shape (nRMSE)** is moderate for all (0.23–0.37 at test); **ptp** is best for U(1) (0.14).
- Interpolation only (held-out 30 lies within the firing regime); no extrapolation claim.

## 9. Parameter identifiability and robustness

- U(1)/FHN: rank 3/4 (one structurally degenerate direction). ML: rank 5/5 but cond 9e10 →
  **practically non-identifiable** despite full rank. AdEx: rank 0 (failed).
- Multi-start (2) used; best-of selected. A successful termination is **not** taken as global
  optimality. Structural vs practical identifiability distinguished (D5.1 qualification applies:
  local, noise-free).

## 10. Complexity-aware comparison

| model | k | state dim | AIC | BIC |
|---|---:|---:|---:|---:|
| Morris–Lecar | 5 | 2 | **−553** | **−537** |
| FHN | 4 | 2 | −455 | −441 |
| U(1) | 4 | 2 | −352 | −339 |
| AdEx | 4 | 2 | (failed) | (failed) |

ML has the best complexity-adjusted training fit, but **does not generalise rate** (fails to fire
at held-out). Fewer parameters ≠ better (ML has most, fits best). AIC/BIC assumptions (Gaussian,
large-n) are only roughly met; used comparatively, not absolutely.

## 11. Numerical convergence evidence

Model sims use LSODA/RK45 `rtol=1e-6`; held-out metrics at full resolution. HH reference at
`DT=0.05`. (A formal dt-refinement study is a documented next step; results here are at a single
resolution and should be read as such.)

## 12. Limitations and unresolved questions

- **U(1) phase held fixed** (frozen published `ω,c_n`) — its rate cannot be recalibrated; this is
  a real constraint, not a hidden handicap. A phase-refit variant is out of scope.
- **Cross-model state-space mismatch** prevents matched IC/perturbation tests (B,C).
- Reduced models calibrated with standard structure, not to U(1)'s operating point; comparison is
  within a shared observable objective but not parameter-count-matched.
- Single integration resolution; synthetic only; no biological noise.
- All conclusions local/model-conditional/noise-free (D5.1).

## 13. Evidence-separated conclusions

- **Established:** U(1) frozen matches HH ptp but not rate; under matched calibration **no model
  predicts held-out rate well**; U(1) has the best held-out ptp (0.14); ML fits training best
  (AIC −553) but fails held-out firing; AdEx calibration failed; U(1)/FHN have a degenerate
  direction, ML is ill-conditioned.
- **Exploratory/limited:** all cross-model numerics (single resolution, standard reduced params).
- **Hypothesis (open):** whether a U(1) *phase-refit* or a calibration-matched reduced model would
  change the ranking; whether matched IC/perturbation tests would separate the models.

## Final interpretation (separate assessments)

- **Predictive utility:** U(1) does **not** demonstrate a held-out predictive advantage; its rate
  is ~2.8× high (frozen phase) though its ptp/shape are competitive.
- **Mathematical explanatory value:** U(1)'s radial structure describes amplitude and a
  non-exponential transient (D6) — descriptive, not uniquely predictive.
- **Computational utility:** U(1) is 2-D and cheap; no head-to-head cost benchmark here.
- **Biological adequacy:** HH-agreement = reference-agreement only; no biological claim.

**Final research question (left open):** under matched calibration in this firing regime, U(1) is
**not** shown to provide a predictive/explanatory advantage over established models; its observed
behaviour (amplitude, non-exponential transient) is **adequately captured** in the tested
observables, while its rate is limited by the frozen published phase. A distinctness claim in a
calibrated regime remains **unresolved** pending phase-refit and matched-IC studies.

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d8_matched_calibration.py
```

Frozen-file SHA256 checksums and mtimes unchanged by this audit (verified before/after).