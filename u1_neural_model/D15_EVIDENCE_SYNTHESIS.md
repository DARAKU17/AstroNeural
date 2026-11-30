# D15 — Evidence Synthesis (D1–D14)

**Status:** complete (read-only synthesis). No frozen file touched. This report
consolidates the audit; it makes **no** biological-validation or correctness
claim beyond what each stage established.

## 1. What is established

### Model core (D1–D4)
* U(1) neuron is a 2D complex vector field `ż = F(z)`, `F = smooth + A·b·|z|z`.
* Regularity: `F ∈ C¹\C²` at `z=0` (continuous first partials, direction-dependent
  second partials). Classical Hopf theorem does not strictly apply.
* Normal form: cubic coefficient `A = −7.103021e-4` (both boundaries);
  lower boundary hard onset (`r₊≈+45.95`), upper soft onset (`r₊≈−45.95`).
* C¹ transformation `z=w+c|w|w`, `c=Ab/Re(L)`, removes the `|z|z` term; the
  transformed field is still non-C². Obstruction invariant only under C².

### Identifiability & observability (D5, D5.1, D6)
* `(A,p1,p2)` locally structurally identifiable (Jacobian rank 3) but
  **practically near-non-identifiable** jointly (cond ≈690; correlations ≈0.99).
  `A` recoverable only conditionally on `p1,p2`.
* This is **local, model-conditional, noise-free** identifiability — not global
  uniqueness, not identifiability under noisy biological data.
* Transient is non-exponential (R²=0.955 vs ln|r−r₊|); `A` exactly recoverable
  from the transient given `p1,p2` (rel err ~1e-11).

### Cross-model discrimination & calibration (D7, D8)
* Non-exponentiality is **not unique** to U(1) (HH, FHN, Morris–Lecar, AdEx all
  can show it). U(1) rest non-exponential R²=0.9997; global approach-to-cycle
  R²=0.955.
* Matched calibration: frozen U(1) fires ~2.9× too fast vs HH; Morris–Lecar best
  track-B fit but **fails held-out rate**; no model predicts held-out rate.
* **D7 and D8 final discrimination questions remain OPEN.**

### Phase recalibration & generalisation (D9, D10)
* Radial dynamics are **bit-for-bit independent** of phase (triangular system).
* H7 (HH 7th-order) phase candidate matches HH rate on held-out currents
  (median rel-err 0.0021); published P ~3× too fast; H2 ~2× slow.
* Phase generalisation: sufficient order N≈6–7; PCHIP-Cartesian best; radial
  bitwise preserved for all N.

### Dendritic computation (D12, D13, D14)
* Passive cable derived & validated vs analytical (λ=500 µm, τ=10 ms).
* Branch: NMDA supralinear (N=+0.13) vs AMPA sublinear (N=−0.11); coincidence
  window ~50 ms; threshold with saturation; distal attenuation.
* Multi-branch: local-to-global **additive under weak coupling** (C/Y≤0.03);
  interaction grows with coupling; single-compartment reduction valid only for
  `L≪λ` (err 0.001→0.40 for L=0.2λ→2λ).

## 2. What remains open (carried forward)

| Open question | Origin | Why open |
|---|---|---|
| Global / noisy identifiability of `(A,p1,p2)` | D5/D6 | only local, noise-free shown |
| U(1) vs HH vs reduced discrimination | D7/D8 | non-exponentiality not unique; held-out rate unpredicted |
| Correct phase model | D9/D10 | H7 best but not validated against data |
| Biological validity of any assembly | all | no biological data used |
| Strong-coupling independence failure | D14 | only weak coupling tested |
| Plasticity | — | not modelled |

## 3. Bottom line

The audit establishes a **mathematically coherent, internally consistent** U(1)
model with a well-defined (if practically fragile) parameterisation, a phase
layer that can be recalibrated to HH timing without altering radial amplitude,
and a tested passive+synaptic dendritic layer supporting nonlinear branch
computation. It does **not** establish biological validity, global
identifiability, or unique model selection. Any candidate framework must inherit
these qualifications (see `D15_FRAMEWORK_REQUIREMENTS.md`).