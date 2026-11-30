# D14 — Spatial Reduction Audit

**Status:** complete (read-only). Companion to `D14_BRANCH_COUPLING.md`; same
model/units/frozen dependencies. Audits when a multi-compartment branch can be
replaced by a single lumped compartment without significant error.

## Method

Full model: `n=20` compartments, sealed ends, NMDA input at mid-branch,
coupling `g_c=1e-9 S` to a soma node. Reduced model: each branch collapsed to
**one** lumped compartment (`g_m_tot=n·g_m`, `c_tot=n·c`) with the same `g_c`
and soma. Compare somatic EPSP amplitude `Y_full` vs `Y_red`; relative error
`|Y_full−Y_red|/|Y_full|`, as a function of electrotonic length `L/λ`.

## Result (1 branch, NMDA)

| L/λ | Y_full (mV) | Y_red (mV) | rel_err |
|---|---|---|---|
| 0.20 | 14.271 | 14.286 | 1.0e-3 |
| 0.50 | 3.843 | 3.939 | 2.5e-2 |
| 1.00 | 1.356 | 1.504 | 1.1e-1 |
| 2.00 | 0.378 | 0.530 | 4.0e-1 |

## Interpretation

* **`L ≪ λ` (compact branch):** single-compartment reduction is accurate
  (`rel_err ~1e-3` at `L=0.2λ`). Spatial structure is negligible.
* **`L ≳ λ` (electrotically extended):** reduction error grows rapidly
  (`11%` at `L=λ`, `40%` at `L=2λ`). The voltage is **not** isopotential;
  location-dependent attenuation and filtering require the multi-compartment
  description.
* Practical rule from this model: the lumped reduction is acceptable only for
  branches shorter than ~`0.3–0.5 λ`; beyond that, retain compartments.

## Qualification

Passive + synaptic (no active channels). With regenerative (NMDA/Na⁺) channels
the effective length constant is voltage-dependent, so the reduction threshold
would shift; this audit is for the passive-dominated regime only. No biological
validation; error is against the full compartmental reference of the same model.