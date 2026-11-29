# D5.1 — Identifiability Consistency & Waveform Observability

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d5_1_waveform_observability.py` (read-only; imports frozen modules and the D5 module,
modifies nothing frozen). Companion to `D5_PARAMETER_IDENTIFIABILITY.md`; **all D5 results are
preserved**. Only statements whose scope was mathematically too broad are corrected ( §1).
No model change; no invented uncertainty; no validation/perfection claim.

## 1. Corrected radial identifiability scope

D5 §3.1(2) proved `(p1,p2) → (σ1=p1+p2, δ²=(p1−p2)²)` for the **radial** fixed points
(`D=δ²+2σ1 s−3s²`, `u=σ1−3s`; identity `|r+_direct − r+_from(σ1,δ²)| = 0`). D5.1 makes the
scope explicit and records four distinct dependence channels:

| channel | depends on | status |
|---|---|---|
| **radial parameter dependence** | `r±` and boundary `Q0=0` via `(σ1, δ²)` only | proven (radial subsystem) |
| **phase parameter dependence** | `Ω(φ)` via `θ_φ=(ω,|c1|,arg c1,|c2|,arg c2)` | this report §2 |
| **numerical normalization convention** | `phase_amplitude_scale_mv = p1` (so `ρ=r/p1`) — an **independent, numerically selected** quantity that happens to equal `p1` | **preserved, not removed** |
| **independently calibrated quantities** | `a_n,b_n (n≥3)`, `Vmid` (HH-derived) | calibrated, not published |

**Correction:** the `(σ1,δ²)` reduction is a *radial-subsystem* statement. Phase observables
depend on `p1` through a **separate** channel — the normalization `scale=p1` (`ρ=r/p1`) — in
addition to the radial `r±(σ1,δ²)`. The normalization is an explicit implementation convention
and is **not** silently removed or altered; it is catalogued as a numerically selected quantity
distinct from the published radial `p1`.

## 2. Phase waveform identifiability

Observation Jacobians wrt `θ_φ=(ω,|c1|,arg c1,|c2|,arg c2)` at `I0=26.28`
(`θ0=[1.8977, 0.7315, −0.3574, 0.5713, −1.3994]`, `r+=46.7884 mV`):

| observation | shape | rank | condition | singular values |
|---|---|:--:|---:|---|
| firing-rate only | 1×5 | **1** | 1.0 | [178.09] |
| full phase-speed `Ω(φ)` (48 pts) | 48×5 | **5** | **3.16** | [6.93, 4.35, 3.77, 3.13, 2.19] |
| reconstructed `V(t)` (120 pts) | 120×5 | **5** | **2.17e6** | [172.9, 129.3, 58.9, 30.6, 7.98e-5] |

- **Rate only:** rank 1 — a single scalar constrains one direction in `θ`; **not identifiable**.
- **Full phase-speed:** full column rank, **well-conditioned** (cond ≈3.2), parameter
  correlations all `|corr| ≤ 0.04` (near-orthogonal columns of `J`). The five phase parameters
  are **locally structurally identifiable and practically well-identified from `Ω(φ)`**.
- **Reconstructed `V(t)`:** full rank (structurally identifiable) but **ill-conditioned**
  (cond ≈2.2e6; smallest singular value 8e-5). One phase direction is weakly expressed in the
  time-sampled waveform. **Practical identifiability from `V(t)` alone is not claimed** — the
  phase-speed observable is the well-conditioned one.

## 3. Scaling-aware radial identifiability

| Jacobian | singular values | condition | rank |
|---|---|---|:--:|
| raw dimensional `∂(obs)/∂(p1,p2)` | [2.8665, 0.1514] | 18.93 | 2 |
| normalized (relative) `(p_j/obs_i)·∂obs_i/∂p_j` | [2.9345, 0.0893] | 32.86 | 2 |

Condition number under column rescalings `diag(s1,s2)` of `(p1,p2)`:

| (s1,s2) | condition |
|---|---:|
| (1, 1) | 18.93 |
| (p1, p2) = (53.06, 26.53) | 34.62 |
| (1, 10) | 23.74 |
| (10, 1) | 167.9 |
| (1e-3, 1e3) | 2.21e6 |

**Invariant under rescaling:** the **rank** (full column rank = 2) and the **existence of one
shallow direction** (`σ_max/σ_min ≠ 1`). **Not invariant:** the numeric condition number and the
raw singular values (they change by orders of magnitude under column scaling). Thus D5's
*qualitative* conclusion — `(p1,p2)` locally identifiable but with one weakly-constrained
direction — is **scale-invariant**, while the specific number "cond ≈19" is **scale-dependent**
(≈19 raw, ≈33 normalized). The normalized (relative) condition number ≈33 is the dimensionless
summary; conclusions should be stated in scale-free terms.

## 4. Observational distinguishability

Three notions are kept strictly separate:

- **Structural equivalence** (exact, all data): the full phase-speed map `θ→Ω(·)` is **linear and
  injective** (rank 5, min σ=2.19) ⇒ distinct `θ` give distinct `Ω`; no structural equivalence.
  The radial map `(p1,p2)→(r+(s))` has full-rank Jacobian ⇒ locally structurally identifiable.
- **Practical indistinguishability** (finite-precision data): from **rate alone**, a `θ` change
  that moves the phase-speed by **1.0e-2 rad/ms RMS** changes the firing rate by only
  **2.0e-5 relative** — i.e. rate data cannot distinguish those `θ`, while phase-speed can. This
  is *practical indistinguishability from rate-only data*, **not** structural non-identifiability.
  For the radial block, a 0.5 mV move along the shallow direction changes the observable vector
  by only **2.5e-4 relative** (D5) — weak practical identifiability, not exact degeneracy.
- **Numerical fitting difficulty**: the ill-conditioned waveform Jacobian (cond ≈2e6) means a
  least-squares fit to `V(t)` will be numerically sensitive even though the parameters are
  structurally identifiable; this is a conditioning/fitting issue, not non-identifiability.

## 5. Limitations and unresolved questions

- `A` remains structurally non-identifiable from steady state (D5); unchanged here.
- Phase practical identifiability is established for `Ω(φ)` (well-conditioned); `V(t)`-only
  recovery is ill-conditioned and not claimed.
- The `scale=p1` convention is preserved; if it were changed, the phase `p1`-dependence would
  change, but the radial `(σ1,δ²)` result would not.
- No uncertainty distributions assumed; no biological-validity claim.

## 6. Research verdict

1. **Radial scope corrected:** `(p1,p2)→(σ1,δ²)` holds for the **radial** subsystem; phase
   observables carry an additional, preserved `p1`-dependence through `scale=p1`.
2. **Phase identifiability:** the five phase parameters `θ_φ` are **structurally and practically
   identifiable from full phase-speed `Ω(φ)`** (rank 5, cond ≈3.2, near-orthogonal). They are
   **not identifiable from firing rate alone** (rank 1), and only **structurally** (not
   practically) identifiable from the time waveform (cond ≈2e6).
3. **Scaling:** the radial weak-identifiability conclusion is scale-invariant (rank + shallow
   direction); the numeric condition number is not (raw ≈19, normalized ≈33).
4. **Distinguishability:** no structural equivalence in `Ω(φ)`; practical indistinguishability
   exists only for rate-only data; waveform ill-conditioning is a fitting/conditioning issue.

### Qualification (local vs global) — review-mandated, preserved

Full column rank and a low condition number establish **local identifiability under the chosen
observation model and parameterization only**. They do **not** establish:

- **global uniqueness** — there may be distant parameter sets (outside the local neighbourhood,
  or on a different branch of the fixed-point/discriminant structure) that produce similar
  observables; the Jacobian is a local, first-order object and says nothing about them;
- **identifiability under noisy biological measurements** — the reported singular values and
  condition numbers are noise-free, exact-derivative quantities. Real measurements add noise and
  model mismatch, which degrade effective rank and inflate the *practical* uncertainty well beyond
  the noise-free condition number suggests.

Accordingly, every "identifiable" statement in D5/D5.1 is to be read as **local, model-conditional,
noise-free identifiability**. Global and noisy-data claims are explicitly out of scope and are not
made anywhere in the research record.

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d5_1_waveform_observability.py
```

Frozen-file SHA256 checksums and mtimes unchanged by this audit (verified before/after).