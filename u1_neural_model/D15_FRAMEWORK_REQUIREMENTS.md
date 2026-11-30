# D15 — Candidate Framework Requirements

**Status:** complete (read-only). Requirements any candidate framework must
satisfy, derived from the D1–D14 evidence and the frozen-file restrictions. No
frozen file touched.

## A. Hard constraints (non-negotiable)

1. **Read-only core.** The frozen U(1) files (`u1_neuron.py`, `hh_reference.py`,
   `hh_phase_fit.py`, `hh_phase_fit_table.json`, D3–D14 modules) must not be
   modified. A framework may import and call them, never edit.
2. **No invented coefficients.** No new biophysical constants presented as
   fitted. Any illustrative constant must be labelled as such.
3. **No validation claim.** The framework must not assert biological validity;
   it must expose its qualification explicitly.
4. **Distinguish published vs calibrated vs illustrative** parameters.
5. **Report contradictions, don't hide them** (e.g. U(1) firing-rate mismatch).

## B. Structural requirements

6. **Layered architecture:** soma (2D U(1) or pluggable) + dendritic layer
   (multi-branch, D13/D14) + phase layer (D9/D10 H7) with explicit interfaces.
7. **Triangularity preserved:** radial (amplitude) dynamics must remain
   independent of phase (D9 bit-for-bit property); the framework must not couple
   phase back into radius.
8. **Reduction validity flag:** the framework must record when a single-
   compartment reduction is used and that it is valid only for `L≪λ` (D14).
9. **Coupling matrix explicit:** branch–branch coupling via `G_eff=g_c g_c/g_soma`
   (D14), with the weak-coupling additivity regime documented.

## C. Identifiability & honesty requirements

10. **Qualification object:** framework returns local/model-conditional/
    noise-free identifiability status; never "globally identifiable".
11. **Open-decision register:** D7/D8 discrimination and D9/D10 phase choice
    remain open; the framework must surface them, not resolve them silently.
12. **Provenance tags:** every numeric constant tagged
    {published | calibrated | illustrative}.

## D. Validation-strategy hooks

13. **Testability:** structure/assembly validated by unit tests; frozen hashes
    asserted unchanged.
14. **No over-fitting:** framework must not claim held-out prediction success
    (D8 showed none).
15. **Extensibility:** active channels, plasticity, strong coupling are declared
    gaps (D13/D14 registers), not silently assumed absent.

## E. Acceptance

A candidate framework is acceptable iff it satisfies A–D and its test suite
passes with frozen hashes unchanged. It is **provisional** by construction
(requirement 3, 10, 11).