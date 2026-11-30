# D15 — Plasticity & Validation Strategy

**Status:** complete (read-only). Requirements for plasticity and a validation
strategy that respects the D1–D14 limits. No frozen file touched.

## 1. Plasticity requirements (not implemented — specification only)

Any future plasticity layer must:
1. **Preserve the frozen core.** Plasticity acts on parameters/interfaces, never
   edits `u1_neuron.py` etc.
2. **Respect triangularity.** Phase (timing) plasticity must not alter radial
   amplitude predictions unless explicitly modelled (D9).
3. **Tag provenance.** Plasticity-derived parameters are `calibrated`/`learned`,
   distinct from `published`/`illustrative`.
4. **Respect reduction validity.** Plasticity on a lumped compartment is valid
   only in the `L≪λ` regime (D14); otherwise branch-resolved.
5. **Declare the coupling regime.** Branch-specific plasticity under strong
   coupling is an open gap (D14 C6), not assumed.
6. **No validation claim.** Plasticity rules are mechanisms, not evidence of
   biological match.
7. **Measurable targets.** Any plasticity rule must define an observable it
   changes (rate, timing, amplitude, branch interaction) and a test.

Candidate mechanisms to consider (future, not now): BCM-style sliding threshold
on branch output; NMDA-dependent branch LTP/LTD (using the D13 supralinearity);
homeostatic scaling of `g_bar`. All require the above safeguards.

## 2. Validation strategy

The audit used **internal consistency** (vs analytical cable theory, vs frozen
references) — **not** biological validation. A credible validation programme,
in order of increasing strength:

| Tier | What | Status now | Needs |
|---|---|---|---|
| V0 Internal consistency | vs analytical / frozen refs | **done (D1–D14)** | — |
| V1 Numerical convergence | dt, dx, order, density sweeps | partial (D10) | extend to D13/D14 |
| V2 Cross-model behaviour | qualitative response classes | done (D7/D8) | held-out success (open) |
| V3 Parameter recovery | synthetic data with noise | local only (D5/D6) | noisy/global identifiability |
| V4 Biological data | fit to real recordings | **not done** | electrophysiology datasets |
| V5 Predictive | held-out biological prediction | **not done** | V4 + preregistration |

**Rule:** the framework may claim at most V0–V2. V3 requires a noisy
identifiability study; V4–V5 require biological data and must not be implied by
any current result. D8 already shows V2 held-out prediction **fails** for all
tested models — this must be reported, not concealed.

## 3. Open decisions blocking stronger claims

* D7/D8 model discrimination (which soma?).
* D9/D10 phase choice (H7 provisional).
* D5/D6 global/noisy identifiability of `(A,p1,p2)`.
* Strong-coupling independence (D14).
* Plasticity mechanism + target (this report).

Until these are resolved, the candidate framework is **provisional** (V0–V2
only).