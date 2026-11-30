# D15 — Architecture Comparison

**Status:** complete (read-only). Compares candidate architectures against the
D1–D14 evidence. No frozen file touched. No architecture is declared "best";
the table records trade-offs and open questions.

## 1. Soma layer

| Architecture | State dim | Regularity | Identifiability (D5/D6) | Firing vs HH (D8) | Held-out rate (D8) | Notes |
|---|---|---|---|---|---|---|
| U(1) (frozen) | 2 (C¹\C²) | non-C² at 0 | local, near-non-id. (cond≈690) | ~2.9× too fast | not predicted | A=−7.103e-4; triangular |
| HH (frozen) | 4 | smooth | (reference) | reference | reference | biophysical reference |
| Morris–Lecar | 2 | smooth | rank 5, cond 9e10 | best track-B fit | **fails (rate→0)** | over-flexible |
| FHN | 2 | smooth | rank 3/4 | intermediate | intermediate | reduced |
| AdEx | 2 | smooth | fit failed (rank 0) | invalid | invalid | not identifiable here |

**Takeaway:** no soma architecture both fits and predicts held-out rate; U(1) is
mathematically distinctive (C¹\C²) but practically fragile and fast; ML fits best
but does not generalise. Choice remains **open** (D7/D8).

## 2. Phase layer (given radial U(1))

| Candidate | Source | Held-out rate rel-err (D10) | Verdict |
|---|---|---|---|
| P (published Eq20 2nd) | published | ~3× high | rejected |
| H2 (HH 2nd) | calibrated | ~2× slow | rejected |
| **H7 (HH 7th)** | calibrated | **0.0021 (median)** | best available, not validated |

Sufficient order N≈6–7; PCHIP-Cartesian interpolation best; radial bitwise
preserved for all N (D9/D10).

## 3. Dendritic layer

| Architecture | Scope | Strengths (D13/D14) | Limits |
|---|---|---|---|
| Point (1 compartment) | somatic only | simple | no branch nonlinearity; reduction invalid for L≳0.5λ |
| Multi-branch (D13/D14) | passive + NMDA | supralinear/coincidence/threshold; additive under weak coupling | no active channels; weak-coupling only; illustrative constants |

## 4. Combined candidate (provisional)

A defensible **provisional** assembly = {U(1) soma (frozen) + H7 phase (D9/D10) +
multi-branch dendritic layer (D13/D14)}, with:
* radial/phase triangularity preserved (req. 7),
* weak-coupling additivity documented (req. 9),
* single-compartment reduction flagged (req. 8),
* all constants provenance-tagged (req. 12),
* qualification + open-decision register exposed (req. 3,10,11).

This is an **architecture specification**, not a validated neuron. See
`d15_candidate_framework.py`.