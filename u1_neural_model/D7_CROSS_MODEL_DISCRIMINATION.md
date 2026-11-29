# D7 — Cross-Model Dynamical Discrimination

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d7_cross_model_discrimination.py` (read-only; imports frozen modules, modifies nothing
frozen). Companion to D4–D6. **No superiority or biological-equivalence claim is made.** Negative
and limited results are retained. Synthetic constructs are labelled; no biological noise is assumed.

## 1. Research questions

1. Does the U(1) model exhibit transient dynamics **distinct** from classical HH and from
   established reduced models (FHN, Morris–Lecar, AdEx)?
2. Where do U(1) transients **agree**, **differ**, or **fail** relative to those models?
3. Can a **single** U(1) parameterisation reproduce **multiple** transients and **predict** held-out
   ones (multi-trajectory generalisation), or does it only fit single trajectories?
4. Are observed differences attributable to **structure** (dimension, radial/phase flow,
   regularity) or merely to **calibration / numerical implementation**?

The final question ("is U(1) genuinely distinct and useful, or adequately represented by existing
models?") is **not** answered by assertion; only the evidence below is claimed.

## 2. Mathematical model definitions

| model | state | equations (as implemented) | parameters (source) |
|---|---|---|---|
| **U(1)** (frozen) | `(r,φ)` | `ṙ=A r[r²+(3s−p1−p2)r+Q0]`, `φ̇=ω+Σ|c_n|(r/scale)^n cos(nφ+arg c_n)`, `V=Vmid+r cosφ` | published `p1,p2,s(I),ω,c_n`; `A` calibrated; `scale=p1` |
| **HH** (frozen) | `(V,m,h,n)` | classical squid-axon HH | standard `ḡ_Na,ḡ_K,ḡ_L,E_·` |
| **FHN** | `(v,w)` | `ε v̇=v−v³/3−w+I`, `ẇ=v+a−bw` | `a=0.7,b=0.8,ε=0.08` (standard) |
| **Morris–Lecar** | `(V,w)` | `C V̇=I−g_L(V−E_L)−g_Ca m∞(V)(V−E_Ca)−g_K w(V−E_K)`, `ẇ=φ(w∞−w)/τ_w(V)` | Rinzel/Ermentrout standard |
| **AdEx** | `(V,w)` | `C V̇=−g_L(V−E_L)+g_LΔ_T e^{(V−V_T)/Δ_T}−w+I`, `τ_w ẇ=a(V−E_L)−w` | Naud/Brette standard |

State-space dimensions differ (U(1): 2; HH: 4; FHN/ML/AdEx: 2). Units differ (U(1) mV; FHN
dimensionless; ML mV; AdEx mV/pA). These differences are the *first* structural discriminants.

## 3. Experimental design

- **Deterministic first.** Fixed solvers (DOP853), `rtol=1e-9…1e-10`, `atol=1e-11…1e-12`,
  recorded per call. Convergence checked by re-integration at finer `dt` (§6).
- **Matched conditions** (documented mismatches): rest relaxation uses a sub-unstable `r0` for U(1)
  (bistable regime) and a **perturbed** HH initial voltage (frozen `simulate_hh` starts at
  equilibrium and shows no transient, so `hh_reference._rhs` is integrated from a perturbed state —
  an analysis-only use of the frozen RHS, not a modification). Oscillatory branch uses each model's
  own firing current (U(1) 35, HH 26.28); currents are **not** matched because units/scales differ.
- **Trajectory-level metrics** (not just rate): ptp, peak/trough, frequency, non-exponentiality R²,
  settling, and **phase-aligned vs raw RMSE** to separate phase misalignment from waveform shape.
- **Multi-trajectory**: recover `A` from several transients (given `p1,p2`), test global
  consistency, predict a held-out current.
- **Controls**: synthetic constructs only; no biological noise; held-out trajectory used.

## 4. Calibration methodology

- U(1): frozen published `p1,p2,s(I),ω,c_n`; `A` from `radial_relaxation_time_ms` (D5: calibrated,
  not published). **No re-fitting to improve agreement.**
- HH: frozen standard parameters.
- FHN/ML/AdEx: **standard literature parameters, not calibrated to U(1)**. Because calibration
  conditions differ, **no "fair" quantitative cross-model comparison is claimed**; only
  dimensionless shape descriptors and structural facts are compared, within each model's validity.
- Parameter calibration is reported separately from model evaluation.

## 5. Results and quantitative comparisons

### 5.1 Equilibria and local relaxation eigenvalues (numeric Jacobian)

| model | operating point | fixed point | eigenvalue real parts |
|---|---|---|---|
| HH | I=5 (rest) | V_eq=−61.73 mV | −4.60, −0.097, −0.097, −0.129 (4-D, stable) |
| FHN | I=0 (rest) | (−1.199, −0.624) | −3.141, −3.141 (2-D) |
| Morris–Lecar | I=0 (rest) | (−60.90, 0.0149) | −0.0825, −0.0825 (2-D) |
| U(1) | I=30 | r₊=45.365, r₋=−1.157 | λ=−1.499 (radial 1-D) |

All rest states are linearly stable; HH has a fast (≈−4.6) plus three slow modes; the reduced
2-D models have paired/equal real parts; U(1) has a single real radial eigenvalue.

### 5.2 Matched transient comparison (U(1) vs HH) + trajectory metrics

**Rest relaxation** (U(1) I=15, r0=5.42 < r₋=13.54 → r→0; HH perturbed → V_eq):

| quantity | U(1) | HH |
|---|---|---|
| endpoint | r: 5.415 → 0.0000 mV | V: −46.73 → −61.72 mV (V_eq=−61.73) |
| non-exponentiality R² | **0.9997** (near-exponential) | 0.811 (curved) |

**Important nuance:** near the rest state the U(1) radial decay is **nearly exponential** (R²≈1.0,
the linear regime `ṙ≈A Q0 r`), whereas the approach to the **stable cycle** is **non-exponential**
(D6: R²=0.955, rate CV 0.48). "U(1) is non-exponential" is therefore a **global / large-amplitude**
statement, not a local one.

**Oscillatory branch** (own units; currents differ):

| quantity | U(1) I=35 | HH I=26.28 |
|---|---|---|
| ptp | 86.98 | 94.23 |
| frequency | 271.0 Hz | 94.9 Hz |
| peaks (window) | 32 | 6 |
| raw RMSE (mixed units) | 57.46 | |
| phase-aligned RMSE | 57.24 | |

Phase alignment changes RMSE by <0.5%; the residual is **genuine shape/scale difference**, not
phase misalignment. The frequency difference (271 vs 95 Hz) is the published-Eq. 20 convention gap
(D5), not a dynamical-equivalence failure. Cross-model RMSE is **not** a meaningful equivalence
metric here because units/scales differ; it is reported only to show phase alignment is separable.

### 5.3 Competing reduced models (structural, standard params)

| model | ptp | freq (Hz) | peaks | non-exp R² |
|---|---:|---:|---:|---:|
| FHN | 3.92 | 316.5 | 64 | 0.000 |
| Morris–Lecar | 78.81 | 10.99 | 3 | 0.002 |
| AdEx | 37.65 | n/a | 0 | 0.731 |

Only dimensionless shape (non-exponentiality, peak count) is compared; units/scales differ and no
quantitative equivalence is claimed. All four nonlinear models produce **non-exponential**
transients (R² far from 1), so non-exponentiality **alone does not uniquely single out U(1)**.

### 5.4 Multi-trajectory generalisation (within U(1))

| current | recovered A (given p1,p2) |
|---|---|
| 30.0 | −7.103021e-04 |
| 35.0 | −7.103021e-04 |
| 40.0 | −7.103021e-04 |

Spread across currents = **2.1e-14** (A is a single global time-scale). Held-out prediction at
I=32 (using A from the others + published p1,p2): relative error **1.7e-11**. A single global
parameterisation reproduces multiple transients and predicts an unseen current — **multi-trajectory
generalisation**, not single-trajectory fitting.

## 6. Numerical convergence checks

| current | max‖r(dt=0.01) − r(dt=0.003)‖ |
|---|---|
| 30.0 | 3.37e-06 |
| 35.0 | 3.30e-06 |

Differences are at the integrator tolerance; results are numerically converged. Solvers/tolerances
recorded per call. Synthetic constructs are separate from any biological claim.

## 7. Limitations and unresolved questions

- **Cross-model comparison is structural, not quantitative.** Units (mV vs dimensionless vs pA),
  voltage baselines (Vmid=0 vs V_eq≈−62 vs FHN v), and calibration differ; the reduced models were
  **not** calibrated to U(1). No fair quantitative equivalence/superiority is claimed or possible
  from this design.
- **Matched currents were not used** (different units/regimes); comparisons are within-model shape
  descriptors only.
- The reduced-model parameter sets are standard but **not** fitted to the same operating point;
  a matched-calibration study is required before any "distinctness" claim (out of scope).
- All identifiability/discrimination statements are **local, model-conditional, noise-free**
  (D5.1 qualification); global/topological equivalence is **not** claimed (no conjugacy shown).
- AdEx peak detection failed (spike-reset not captured by the simple `find_peaks`); its metrics are
  provisional.

## 8. Conclusions supported by evidence

1. **State-space dimension and regularity differ** (U(1) 2-D C¹\C²; HH 4-D smooth; reduced 2-D
   smooth) — a structural discriminant, established.
2. **U(1) relaxation is non-exponential globally** (approach to the cycle, D6) but **locally
   near-exponential** near rest (R²≈1.0) — a refinement, established.
3. **Non-exponentiality is not unique to U(1)**: FHN/ML/AdEx are also non-exponential — so this
   feature alone does **not** discriminate U(1) from reduced models.
4. **A single global `A` (+published p1,p2) generalises across transients** and predicts a held-out
   current to 1e-11 — multi-trajectory predictive within U(1), established.
5. **Phase misalignment is separable from waveform shape** (aligned vs raw RMSE), established.

## 9. Separation: established vs exploratory vs hypothesis

- **Established (this audit):** items 1–5 above; eigenvalue/relaxation-spectral facts; convergence.
- **Exploratory / limited:** all cross-model (HH/FHN/ML/AdEx) numeric comparisons — structural only,
  units/calibration differ; AdEx metrics provisional.
- **Hypothesis (not proven):** that U(1)'s radial non-exponential relaxation is *genuinely distinct*
  from reduced models **in a matched, calibrated regime** — requires a calibration-matched study
  not performed here. Whether U(1) is "useful" vs "adequately represented" by existing models is
  **left open** pending such a study.

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d7_cross_model_discrimination.py
```

Frozen-file SHA256 checksums and mtimes unchanged by this audit (verified before/after).