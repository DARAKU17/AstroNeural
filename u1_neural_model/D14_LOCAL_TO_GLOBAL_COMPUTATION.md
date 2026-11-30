# D14 — Local-to-Global Computation

**Status:** complete (read-only). Companion to `D14_BRANCH_COUPLING.md`; same
model/units/frozen dependencies (D12 `c2533c32`; no frozen file touched).
Focuses on how local branch computations combine into the global (somatic)
response.

## Measure

For `M` branches each with one active input:
* `Y_global` — somatic EPSP amplitude, all inputs active.
* `Y_i` — somatic EPSP amplitude, only branch `i` active.
* Interaction `C = Y_global − Σ_i Y_i` (all measured at the soma).

`C ≈ 0` ⇒ branches compute **independently** and the global response is the
**sum** of local computations. `C ≠ 0` ⇒ non-additive (coupled) computation.

## Result (M=3, NMDA, one input per branch)

| g_c (S) | Y_global (mV) | Σ Y_i (mV) | C (mV) | C/Y_global |
|---|---|---|---|---|
| 1e-11 | 0.1123 | 0.1123 | +0.0000 | +0.000 |
| 1e-10 | 0.8349 | 0.8346 | +0.0003 | +0.000 |
| 1e-9 | 2.2759 | 2.2580 | +0.0178 | +0.008 |
| 1e-8 | 2.7142 | 2.6454 | +0.0687 | +0.025 |
| 1e-7 | 2.7664 | 2.6829 | +0.0835 | +0.030 |

## Interpretation

* **Weak coupling (`g_c ≲ 1e-10 S`):** `C ≈ 0` — the neuron is well
  approximated as a **sum of independent branch computations**. This is the
  regime in which a "local computation → global sum" reduction is valid.
* **Stronger coupling:** `C` grows monotonically (to ~3% of `Y_global` at
  `g_c=1e-7 S`). The global response is no longer exactly the sum; cross-branch
  interaction becomes non-negligible.
* `Y_global` itself grows with `g_c` (tighter electrical connection to the soma
  delivers more of each branch's local signal).

## Qualification

Electrotonic (passive + synaptic) coupling only. Does not include active-soma
regenerative coupling, Ca²⁺/biochemical cross-branch signalling, or
dendritic-dendritic synapses (see gap register). The near-additivity is a
**property of this weak-coupling regime**, not a general claim about real
neurons.