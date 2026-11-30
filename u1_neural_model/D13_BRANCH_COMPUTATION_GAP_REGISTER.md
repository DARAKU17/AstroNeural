# D13 — Branch Computation Gap Register

**Status:** complete (read-only). Enumerates what the D13 branch model does
**not** capture, so downstream stages (D14 coupling, D15 synthesis) do not
over-claim. No frozen file touched.

| # | Gap | D13 treatment | Consequence / needed for |
|---|---|---|---|
| G1 | Active spike channels (Na⁺/K⁺) | absent — passive cable + synaptic conductances only | no action potentials, no active back-propagation; needed for regenerative branch spikes |
| G2 | Morphology | single uniform cylinder, sealed ends, `L=1 λ` | real branches taper, branch, and vary in `λ`; needed for location-dependent computation |
| G3 | Synapse constants | illustrative (AMPA/NMDA standard forms), **not fitted** | magnitudes are qualitative; no claim of biological match |
| G4 | NMDA Mg block | Jahr–Stevens `B(V)`, fixed `[Mg]=1 mM` | no voltage-dependence beyond Mg block; no Ca²⁺ signalling |
| G5 | Plasticity | none | no LTP/LTD, no branch-specific learning; D15 must address |
| G6 | Cross-branch coupling | single lumped soma node, electrotonic only | no biochemical/active coupling; D14 generalises the coupling matrix |
| G7 | Independence regime | weak-coupling only (`C_ij ≤ 2%`) | strong-coupling independence failure untested |
| G8 | Temperature / noise | none (deterministic) | no stochastic channel noise, no `Q10` scaling |
| G9 | Validation | internal consistency vs compartmental theory only | no biological data; D15 validation strategy must state this |
| G10 | Timescale range | `t≤120 ms` | slow (s–min) plasticity and homeostasis out of scope |

## Disposition

* G1, G2, G4, G8 → out of scope for D13/D14 (documented, not implemented).
* G3, G9 → carried to D15 (evidence synthesis + validation strategy).
* G5 → D15 (plasticity requirements).
* G6, G7 → D14 (multi-branch coupling matrix, reduction audit).