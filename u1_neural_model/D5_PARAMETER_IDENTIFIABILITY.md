# D5 — Parameter Identifiability, Sensitivity & Robustness Audit

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d5_parameter_identifiability.py` (read-only; imports frozen modules, never modifies them).
Frozen files, equations, coefficients, calibration values, and historical results are unchanged.
No model change; no invented uncertainty distributions; no validation/perfection claim.

This audit determines **what the model's mathematics and calibration allow us to claim**, not
how to make the model look stronger. Negative findings are preserved.

## 0. Documentation correction (narrow, separately recorded)

D3.1 §§3 and 5 previously labelled the radial field "C⁰ but not C¹ at the origin." That label
was superseded by D4 §2, which proves `g(z)=|z|z` is Fréchet-differentiable at 0 (`Dg(0)=0`,
first partials continuous ⇒ C¹) with direction-dependent second partials (∉C²), so the field is
**C¹ but not C²**. D3.1 §§3 and 5 were corrected in place to "C¹ but not C²," referencing D4;
the D3.1 normal-form classification (formal Hopf crossing, hard/soft onset) is unchanged. No
frozen mathematical implementation or historical numerical evidence was modified.

## 1. Parameter provenance register

| parameter | mathematical role | source / derivation | class | units | valid domain | depends on | observables influenced |
|---|---|---|---|---|---|---|---|
| `A` | radial relaxation prefactor (time scale) | calibrated from `radial_relaxation_time_ms=1.0` at `s=0`; **not in paper text** | **internally calibrated** | 1/(mV²·ms) | `A<0` | `p1,p2,τ_r` | **transient only** (not steady amplitude/rate) |
| `p1` | radial polynomial param (stable scale) | printed Eq. (13) fit | published | mV | `p1>p2>0` | `p2` | `r±`, boundaries |
| `p2` | radial polynomial param | printed Eq. (13) fit | published | mV | `0<p2<p1` | `p1` | `r±`, boundaries |
| `s(I)` | current→radial map | printed Eq. (19) `a,b,c` | published | mV | `I>0` | `I` | `r±`, boundaries |
| `ω(I)` | baseline angular velocity | printed Eq. (20) | published | rad/ms | fit range | `I` | rate, `ω_min`, waveform |
| `c1(I)` | 1st phase harmonic | printed Eq. (20) | published | rad/ms | fit range | `I` | rate, `ω_min`, waveform |
| `c2(I)` | 2nd phase harmonic | printed Eq. (20) | published | rad/ms | fit range | `I` | rate, `ω_min`, waveform |
| `a_n,b_n` (n=3..7) | higher phase harmonics | independently HH-fitted (`hh_phase_fit_table.json`) | **calibrated (HH-derived)** | rad/ms | `I∈[15,46.3]` | HH trace | waveform, rate (calibrated) |
| `Vmid` | voltage reconstruction offset | HH cycle midpoint (table) | **calibrated (HH-derived)** | mV | per current | HH trace | voltage offset |
| `phase_amplitude_scale_mv` | radial normalization for phase | implementation convention (`=p1`) | **numerically selected** | mV | `>0` | `p1` | rate, `ω_min` |
| `radial_relaxation_time_ms` | sets `A` | provisional (`=1.0`) | **assumed** | ms | `>0` | — | transient only |
| PCHIP interp | current interpolation of fits | monotone cubic (scipy) | **numerically selected** | — | within table range | table nodes | interpolated observables |

**Provenance highlights.** `A` is internally calibrated, **not** a published parameter. The
7th-order coefficients and `Vmid` are HH-derived calibrations, **not** author data. Only
`p1,p2,s(I),ω,c1,c2` are published. `phase_amplitude_scale_mv` and the PCHIP scheme are
numerical conventions.

## 2. Local sensitivity analysis

### 2.1 Proven analytic derivatives

Non-zero fixed points `r± = ½[(p1+p2−3s) ± √D]`, `D=(p1−p2)²+2(p1+p2)s−3s²` (Eq. 14). Hence

- `∂r±/∂A = 0` (steady state is `A`-independent — **proven**),
- `∂r+/∂s = −3/2 + (p1+p2−3s)/(2√D)`,
- `∂r+/∂p1 = ½[1 + (p1−p2+s)/√D]`,
- `∂r+/∂p2 = ½[1 + (s−(p1−p2))/√D]`.

### 2.2 Numerical values (analytic) and finite-difference cross-check

| I (µA/cm²) | s (mV) | r+ (mV) | ∂r+/∂s | ∂r+/∂p1 | ∂r+/∂p2 | ∂r+/∂A |
|---:|---:|---:|---:|---:|---:|---:|
| 15.00 | 4.9513 | 51.2024 | −0.64055 | 0.91794 | 0.21352 | 0 |
| 20.00 | 7.6125 | 49.2467 | −0.82005 | 0.90905 | 0.27335 | 0 |
| 26.28 | 10.3633 | 46.7884 | −0.96191 | 0.90929 | 0.32064 | 0 |
| 30.00 | 11.7957 | 45.3646 | −1.02487 | 0.91193 | 0.34162 | 0 |
| 35.00 | 13.5616 | 43.4917 | −1.09530 | 0.91700 | 0.36510 | 0 |
| 40.00 | 15.1892 | 41.6599 | −1.15484 | 0.92320 | 0.38495 | 0 |
| 46.30 | 17.0925 | 39.3996 | −1.21953 | 0.93208 | 0.40651 | 0 |

Central finite differences agree with the analytic derivatives to **≤6e-9** (max abs error over
all currents/params), independently confirming the derivations.

**Normalized (logarithmic) sensitivities at I0=26.28** `(p/x)(dx/dp)`:

| perturbation | value |
|---|---:|
| r+ wrt p1 | **+1.031** |
| r+ wrt p2 | +0.182 |
| r+ wrt s | −0.213 |
| r+ wrt A | 0.000 |

Interpretation: `r+` is ~1:1 sensitive to `p1` (a 1% change in `p1` ⇒ ~1% change in `r+`), weakly
sensitive to `p2`, and **completely insensitive to `A`**.

### 2.3 Singular / poorly-conditioned regions

- `∂r+/∂s → −∞` as `D→0⁺` (discriminant boundary `s=−4.1045, 57.1677`): the amplitude branch has
  a square-root (vertical-tangent) singularity at cycle birth/death — sensitivity diverges there.
- `ω_min` and the firing rate are finite but the rate diverges as `ω_min→0⁺` (phase bottleneck,
  `firing_period_ms` raises); this is a genuine model singularity, not a numerical artifact.
- The steady state is perfectly conditioned in `A` (zero sensitivity) — `A` is invisible to it.

## 3. Identifiability (structural vs practical)

### 3.1 Proven structural results

1. **`A` is structurally non-identifiable from steady-state data.** `∂r±/∂A=0` and the rate /
   `ω_min` observables never reference `A` (verified: `r+` default = frozen stable = 46.788357).
   `A` enters **only** the transient relaxation time. No amplitude/rate/`ω_min` dataset can
   recover `A`; only a transient (time-domain) measurement can.
2. **`(p1,p2)` enter the RADIAL observables only through `σ1=p1+p2` and `δ²=(p1−p2)²`.** Because
   `D=δ²+2σ1 s−3s²` and `u=σ1−3s`, the radial fixed points `r±` (and the boundary `Q0=0`, since
   `p1p2=(σ1²−δ²)/4`) are functions of `(σ1,δ²)` alone. Verified numerically:
   `|r+_direct − r+_from(σ1,δ²)| = 0`. The map `(p1,p2)↔(σ1,δ²)` is a bijection on `p1>p2>0`, so
   the identifiable **radial** parameter combinations are `σ1` and `δ²` (equivalently `p1,p2`).
   **Scope correction (D5.1):** this reduction is established for the **radial subsystem only**.
   Phase observables depend on `p1` through a *separate* channel — the normalization
   `phase_amplitude_scale_mv = p1` (so `ρ = r/p1`) — in addition to the radial `r±(σ1,δ²)`. The
   normalization is an explicit implementation convention and is **not** removed or altered here;
   it is an independent (numerically selected) quantity, distinct from the published radial `p1`.
3. **Phase coefficients are structurally underdetermined from firing rate alone.** At I0 the rate
   gradient `∂(rate)/∂(ω,|c1|,arg c1,|c2|,arg c2) = [170.9, −41.0, −9.05, −26.8, 4.52]` has
   **rank 1**: one scalar rate gives one constraint on five phase parameters. The full phase-speed
   `Ω(φ)` and the reconstructed voltage waveform `V(t)=Vmid+r cos φ(t)` supply many additional
   constraints; their identifiability is established in D5.1 (phase-speed Jacobian is full rank;
   waveform Jacobian is full rank), not merely asserted here.

### 3.2 Practical identifiability of `(p1,p2)`

Jacobian `J = ∂(obs)/∂(p1,p2)` (obs = `r+` at 7 currents + rate at I0, 8×2):

- singular values `σ = [2.8665, 0.1514]`, **condition number ≈ 18.9**.

`J` has full column rank ⇒ `(p1,p2)` are **locally structurally identifiable** from amplitude-vs-
current data. But the condition number ≈19 means one parameter direction is ~19× less constrained:
a **practical near-degeneracy**. Moving `0.5 mV` along the least-observed direction
(`(p1,p2)→(52.894, 27.002)`, i.e. `σ1:79.59→79.90`, `δ²:703.9→670.4`) changes the observable vector
by only **2.5e-4 relative**. This is weak practical identifiability, **not** structural
non-identifiability — the optimizer-independent Jacobian is full rank.

### 3.3 `s(I)` ↔ `(p1,p2)` confounding

If `s(I)` were also free, holding `r+` fixed gives `ds/dp1 = −(∂r+/∂p1)/(∂r+/∂s) = +0.945` and
`ds/dp2 = +0.333` (both nonzero). Thus radial parameters and the current map are **confounded**:
a change in `p1,p2` can be absorbed by a compensating change in `s(I)`. In this audit `s(I)` is
published/fixed, so this confounding is a *structural caveat* on any future joint refit, not an
active degree of freedom here.

## 4. Calibration robustness

Exploratory `±1%` perturbations of `p1,p2` (**not** an estimated uncertainty law):

| case | s_lo* | s_hi* | r+(I0) | Δs_lo | Δs_hi | Δr+ |
|---|---:|---:|---:|---:|---:|---:|
| nominal | 11.2136 | 41.8496 | 46.7884 | 0 | 0 | 0 |
| p1 +1% | 11.2370 | 42.1799 | 47.2714 | +0.023 | +0.330 | +0.483 |
| p1 −1% | 11.1896 | 41.5198 | 46.3064 | −0.024 | −0.330 | −0.482 |
| p2 +1% | 11.3018 | 41.9383 | 46.8738 | +0.088 | +0.089 | +0.085 |
| p2 −1% | 11.1249 | 41.7614 | 46.7036 | −0.089 | −0.088 | −0.085 |
| both +1% | 11.3257 | 42.2681 | 47.3557 | +0.112 | +0.419 | +0.567 |
| both −1% | 11.1014 | 41.4311 | 46.2205 | −0.112 | −0.419 | −0.568 |

**Boundary current sensitivity** `dI*/dp` (analytic, via `Q0` + `s(I)` chain rule):

| s* | I* (µA/cm²) | dI*/dp1 | dI*/dp2 |
|---:|---:|---:|---:|
| 11.2136 (lower) | 28.4514 | +0.117 | +0.872 |
| 41.8496 (upper) | 158.8951 | +3.297 | +1.767 |

Robustness findings:

- The **lower** boundary `s_lo*=11.2136` is **insensitive** to `p1,p2` at the ±1% level
  (|Δs_lo|≤0.11) — the D3 conclusion that the lower-boundary mismatch is structural (owned by the
  polynomial root, not `s(I)` or `A`) is **robust** to small calibration error.
- The **upper** boundary `s_hi*` and `r+` are more sensitive to `p1` (Δs_hi≈0.33 per 1% p1), but
  the upper boundary is already a coincidental near-alignment (D3), so this sensitivity does not
  create a new agreement.
- The **stable amplitude branch** `r+` moves ~1:1 with `p1` (Δr+≈0.48 per 1% p1), consistent with
  the normalized sensitivity +1.03. The amplitude reconstruction is therefore **robust in form**
  but **calibration-limited in magnitude** at the ~0.5 mV level per 1% `p1` error.
- The **firing-rate interpolation** (PCHIP over the HH table) is unaffected by `p1,p2`
  perturbations here because it is anchored to the frozen table; its own uncertainty is the HH
  calibration spread, not `(p1,p2)`.

## 5. Independent mathematical analysis (proven vs numerical)

**Proven analytically:**
- `r±` closed form and the four partial derivatives in §2.1; `∂r±/∂A=0`.
- `(p1,p2)` enter only via `(σ1,δ²)`; `(σ1,δ²)` are the identifiable combinations.
- Boundary `s*` solves `Q0(s*)=0` (independent of `A`); `I*=s^{-1}(s*)`.
- `ds/dp1, ds/dp2` confounding slopes (nonzero ⇒ radial↔`s` confounding).
- Rate-gradient rank 1 from a single rate value (phase underdetermination).

**Numerical observations (independently checked against analytics):**
- FD cross-check of all `r+` partials (≤6e-9).
- Jacobian singular values / condition number (≈18.9) and the shallow near-degenerate direction.
- Robustness table and `dI*/dp` values.

**Identifiable combinations more meaningful than individual parameters:** `(σ1, δ²)` for the radial
subsystem; `(ω,|c1|,arg c1,|c2|,arg c2)` jointly (not from rate alone) for the phase subsystem;
`A` only from transient data. No single scalar observable identifies more than one parameter group.

## 6. Limitations and unresolved questions

- `A` is unidentifiable from steady state; its default `τ_r=1 ms` is a provisional assumption.
- `(p1,p2)` are only **practically weakly** identified (cond≈19) from amplitude data; a richer
  observable set (full waveform) would tighten this but is not quantified here.
- If `s(I)` is ever refit jointly with `(p1,p2)`, the two are confounded (§3.3); this audit keeps
  `s(I)` fixed as published.
- The published 2nd-order phase rate at I0 is ~279 Hz, far above the HH-calibrated ~94 Hz (the
  documented Eq. 20 normalization/convention gap, README item 2). Rate-based phase identifiability
  is therefore convention-dependent.
- No uncertainty distributions were assumed; `±1%` is exploratory only.
- Biological validity is **not** claimed from HH agreement.

## 7. Research verdict

1. **Structural identifiability:** `A` is **not** identifiable from any steady-state observable
   (proven, `∂r±/∂A=0`); it is a pure time-scale parameter. The radial parameters are identifiable
   only through the combinations `(σ1=p1+p2, δ²=(p1−p2)²)`. Phase coefficients are **not**
   identifiable from firing rate alone (rank-1 constraint) and require the waveform.
2. **Practical identifiability:** `(p1,p2)` are locally identifiable from amplitude-vs-current data
   (Jacobian full rank) but **weakly** so (condition number ≈19; a 0.5 mV move changes observables
   by ~2.5e-4). This is weak practical identifiability, not non-identifiability.
3. **Confounding:** radial parameters and `s(I)` are structurally confounded if `s` is freed
   (`ds/dp1≈0.95`); fixed `s(I)` removes this in the present audit.
4. **Robustness:** the lower-boundary mismatch (D3) is robust to ±1% `p1,p2`; the amplitude branch
   is robust in form but calibration-limited at ~0.5 mV per 1% `p1`; the upper boundary is a
   coincidental alignment and remains so.
5. **What the model lets us claim:** the radial *structure* (existence, stability, hard/soft onset,
   the `(σ1,δ²)` dependence) is well determined; the *numerical values* of `A`, the individual
   `p1,p2` split, and the phase coefficients are only weakly or conditionally recoverable from the
   available observables. Over-claiming unique parameter recovery from amplitude or rate data is
   **not** supported.

**Qualification (local vs global).** All identifiability statements here and in D5.1 are **local,
model-conditional, and noise-free**: full Jacobian rank and finite condition numbers establish local
identifiability under the chosen observation model and parameterization, **not** global uniqueness or
identifiability under noisy biological measurements. See D5.1 §"Qualification (local vs global)".

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d5_parameter_identifiability.py
```

Frozen-file SHA256 checksums and mtimes unchanged by this audit (verified before/after).