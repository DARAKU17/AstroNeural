# D13 — Branch Independence (Y-morphology interaction)

**Status:** complete (read-only). Companion to `D13_BRANCH_NONLINEARITY.md`;
same model, units, and frozen dependencies (D12 `c2533c32`; no frozen file
touched). Focuses on whether two branches compute **independently**.

## Setup

Two identical sealed-end branches (`n=20`, `L=500 µm`) meet at a single lumped
soma (parent) node. The proximal compartment (index 0) of each branch couples
to the parent through axial conductance `g_parent`; the parent has leak
`g_soma = 10·g_m` and capacitance `c_soma = 10·c`. NMDA synapses (`g_bar=1 nS`)
sit at the mid-compartment of each branch, simultaneous.

Somatic readout `Y` = EPSP amplitude above rest at the parent node. Interaction:
`C_ij = Y_ij − Y_i − Y_j` (combined minus the sum of the two single-branch
responses). `Y_i = Y_j` by symmetry.

## Result

| g_parent (S) | Y_ij (mV) | Y_i=Y_j (mV) | C_ij (mV) | C_ij/Y_ij |
|---|---|---|---|---|
| 1e-12 | 0.0078 | 0.0039 | −0.0000 | 0.000 |
| 1e-11 | 0.0756 | 0.0378 | +0.0000 | 0.000 |
| 1e-10 | 0.6032 | 0.3016 | +0.0001 | 0.000 |
| 1e-9 | 1.9476 | 0.9691 | +0.0095 | 0.005 |
| 1e-8 | 2.4630 | 1.2103 | +0.0423 | 0.017 |
| 1e-7 | 2.5281 | 1.2378 | +0.0524 | 0.021 |

## Interpretation

* `C_ij` increases **monotonically** with `g_parent` (electrical coupling).
* For weak coupling (`g_parent ≲ 1e-10 S`, i.e. ≪ intra-branch `g_ax=3.14e-8 S`)
  the branches are **electrotonically isolated**: `C_ij ≈ 0`, `Y_ij ≈ Y_i+Y_j`.
  Independence is an excellent approximation.
* As `g_parent` approaches and exceeds the soma leak, the two proximal ends are
  partially shorted and `C_ij` grows — independence **fails gradually**.
* In the tested range `C_ij` remains ≤2% of `Y_ij`; the model does **not**
  exhibit strong cross-branch interaction because coupling is weak relative to
  intra-branch axial conductance. Stronger coupling (or active soma) would be
  needed for large `C_ij`.

## Qualification

This establishes **electrotonic** independence only. It does not address
biochemical (e.g. Ca²⁺) cross-branch signalling, active-soma coupling, or
dendritic-dendritic synapses — all listed in the gap register.