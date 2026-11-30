# D14 — Coupling Gap Register

**Status:** complete (read-only). What the D14 multi-branch model does **not**
capture; carried to D15 synthesis. No frozen file touched.

| # | Gap | D14 treatment | Consequence / needed for |
|---|---|---|---|
| C1 | Active soma | passive lumped soma node (leak + cap) | no somatic spike initiation / active back-propagation |
| C2 | Active dendrites | passive branches + synaptic NMDA only | no dendritic Na⁺/Ca²⁺ spikes; regenerative coupling limited to NMDA |
| C3 | Coupling mechanism | electrotonic via shared soma, `G_eff=g_c g_c/g_soma` | no gap junctions, no ephaptic, no biochemical coupling |
| C4 | Cross-branch signalling | none (Ca²⁺, cAMP, diffusion) | biochemical branch–branch interaction absent |
| C5 | Morphology | identical uniform cylinders, single branch point | real trees taper/asymmetrically branch; `G_eff` structure differs |
| C6 | Coupling regime | weak only (`C/Y_global ≤ 0.03`) | strong-coupling independence failure untested |
| C7 | Synapse constants | D13 illustrative, not fitted | magnitudes qualitative; no biological match |
| C8 | Plasticity | none | branch-specific LTP/LTD, coupling plasticity absent (D15) |
| C9 | Reduction validity | passive regime, `L/λ≤2` | active-regime reduction threshold unknown |
| C10 | Validation | internal consistency vs compartmental reference | no biological data (D15 validation strategy) |
| C11 | Timescale / noise | deterministic, `t≤120 ms` | no stochastic channels, slow homeostasis |

## Disposition

* C1–C6, C9, C11 → out of scope for D14 (documented).
* C7, C10 → D15 (evidence synthesis + validation strategy).
* C8 → D15 (plasticity requirements).
* C5 → partially D15 (architecture comparison must note morphology dependence).