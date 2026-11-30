# D13 — Branch-Level Nonlinear Computation

**Status:** complete (read-only). Reuses D12 passive-cable parameters and
compartmental conductances (`d12_cable_foundations.CableParams`,
`compartment_conductances`) **without modifying them**. No frozen U(1) file
touched. No biological-validation claim: results are internal consistency
checks of a compartmental branch model with standard illustrative synapse
constants.

Code: `d13_branch_nonlinearity.py`. Frozen dependency D12 hash (first 8):
`c2533c32`.

## 1. Model

A branch is a sealed-end compartmental cable (`n=20`, `L=500 µm ≈ 1 λ`,
`dx=25 µm`) using D12 units (V, A, s, Ω, F). `V_rest=-65 mV`, excitatory
`E_syn=0 mV`. Conductance-based synapses, current injected as
`I = g(t)·B(V)·(E−V)` (inward-positive):

* **AMPA** — linear conductance (`B≡1`), `τ_rise=0.5 ms`, `τ_decay=3 ms`.
* **NMDA** — nonlinear Mg block `B(V)=1/(1+κ·[Mg]·exp(−V/η))`, `κ=0.28`,
  `η=18.9 mV`, `τ_rise=2 ms`, `τ_decay=50 ms` (Jahr–Stevens form).

`g_bar = 1 nS` for both (chosen so single-EPSP amplitude is tens of mV and the
NMDA Mg-block engages; documented, not fitted). Branch output `Y` = EPSP
**amplitude above rest** at the proximal compartment (toward soma).

**Linearity measure.** `Y_linear = Y1 + Y2` (sum of individual EPSP amplitudes),
`Y_combined` = both together, normalised interaction
`N = (Y_combined − Y_linear)/|Y_linear|` (fractional deviation from linear
summation). Voltages are never summed — amplitudes are.

## 2. Linear vs nonlinear integration (2 inputs, same compartment)

| channel | Y_lin (mV) | Y_comb (mV) | N | regime |
|---|---|---|---|---|
| AMPA (linear) | 17.46 | 15.48 | **−0.1135** | sublinear (shunting) |
| NMDA (nonlinear) | 6.82 | 7.68 | **+0.1265** | supralinear |

The active/nonlinear (NMDA) channel **reverses the sign** of the interaction
relative to the passive (AMPA) reference: passive conductance summation is
sublinear (shunting), NMDA is supralinear (regenerative). This is the core
D13 result — a single branch can compute a nonlinear function of its inputs.

## 3. Coincidence window (NMDA, onset separation Δt)

| Δt (ms) | 0 | 5 | 10 | 20 | 50 | 100 |
|---|---|---|---|---|---|---|
| N | +0.127 | +0.118 | +0.094 | +0.019 | −0.217 | −0.406 |

N falls monotonically with Δt and crosses zero near 20 ms, tracking the NMDA
decay time (~50 ms): the branch acts as a **coincidence detector** on the NMDA
timescale.

## 4. Synaptic location (NMDA, proximal vs distal)

| site | Y_lin (mV) | Y_comb (mV) | N |
|---|---|---|---|
| proximal (comp 2) | 8.81 | 10.16 | +0.1525 |
| distal (comp 17) | 6.27 | 7.22 | +0.1525 |

The **fractional** supralinearity `N` is location-invariant (same local
computation), but the **absolute** amplitude is attenuated for distal inputs
(6.3 vs 8.8 mV) — distal synapses are electrotonically filtered on the way to
the soma.

## 5. Threshold / amplification (NMDA, varying strength `g_scale`)

| g_scale | 0.5 | 1.0 | 2.0 | 4.0 |
|---|---|---|---|---|
| N | +0.055 | +0.127 | +0.300 | +0.018 |

Supralinearity grows with input strength (regenerative threshold) up to
`g_scale≈2`, then **falls** at `g_scale=4` due to driving-force saturation as
`V→E`. A threshold with a ceiling, not unbounded gain.

## 6. Two-branch independence (Y morphology)

Two identical branches joined at a shared lumped soma node through axial
coupling `g_parent`; interaction `C_ij = Y_ij − Y_i − Y_j` at the somatic
readout (NMDA, simultaneous):

| g_parent (S) | 1e-12 | 1e-11 | 1e-10 | 1e-9 | 1e-8 | 1e-7 |
|---|---|---|---|---|---|---|
| C_ij (mV) | 0 | 0 | +0.0001 | +0.0095 | +0.042 | +0.052 |
| C/Y_ij | 0 | 0 | 0 | 0.005 | 0.017 | 0.021 |

`C_ij` grows **monotonically** with electrical coupling: branches are
**approximately independent** when electrotonically isolated (weak `g_parent`)
and the approximation degrades as coupling rises. In this weak-coupling regime
`C_ij` stays ≤2% of `Y_ij`; independence is a good approximation, not exact.

## 7. Limitations / gap register

See `D13_BRANCH_COMPUTATION_GAP_REGISTER.md`. Key gaps: no active Na⁺/K⁺
spike-generating channels (only passive + synaptic), no realistic morphology,
no plasticity, single-branch (D14 adds coupling), illustrative (not fitted)
synapse constants, no biological validation.