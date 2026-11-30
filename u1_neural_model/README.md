# U(1) Neural Model: executable reconstruction and calibration

Reference paper:

Lin, C.-Y., Chen, P.-H., Lin, H.-H., & Huang, W.-M. (2022). *U(1) dynamics in neuronal activities*. Scientific Reports 12, 17629. https://doi.org/10.1038/s41598-022-22526-0

This project separates the published model from the numerical work needed to make it executable and testable.

## Model implemented

The complex state is represented in polar coordinates:

\[
z(t)=r(t)e^{i\phi(t)},\qquad V(t)=V_{mid}+r(t)\cos\phi(t).
\]

The published radial flow used here is Eq. (13):

\[
\dot r=A r\left[p_1p_2-2(p_1+p_2)s+3s^2+(3s-p_1-p_2)r+r^2\right].
\]

The article's fitted current map is:

\[
s(I)=-15.4037+0.146443I+6.70533\ln I.
\]

The published second-order phase coefficients are implemented in `u1_neuron.py` exactly as printed in Eq. (20). That path is available for examining the paper's reduced fit, but it is not presented as a complete seventh-order reproduction.

## What the project adds

The article says that a seventh-order phase expansion closely reproduces the HH waveform and gain curve, but its main text lists only the coefficients through second order. To complete the model computationally, this project independently extracts phase-speed data from a classical Hodgkin-Huxley reference simulation and fits

\[
\Omega(\phi,r)=\omega+\sum_{n=1}^{7}\left(\frac{r}{r_{HH}}\right)^n
\left[a_n\cos(n\phi)+b_n\sin(n\phi)\right].
\]

The generated values are stored in `hh_phase_fit_table.json` at currents 15, 20, 26.28, 30, 35, 40 and 46.3 µA/cm². `hh_phase_fit.py` can interpolate between those values within the calibrated range.

All current interpolation (in `hh_phase_fit.interpolate_phase_fit`, `validate_unseen_currents.py` and `test_phase_generalisation.py`) uses the same monotone piecewise-cubic (PCHIP) scheme, so unseen-current predictions do not depend on which script is run.

These are **our own HH-derived coefficients**, not the authors' missing coefficients. The phase convention is explicit: phase is zero at the voltage maximum, pi at the voltage minimum, and increases by 2pi each firing cycle. The midpoint voltage is also retained so the original waveform can be reconstructed.

## Numerical check at 26.28 µA/cm²

| Quantity | Result |
|---|---:|
| HH firing rate | 94.545 Hz |
| U(1), seventh-harmonic fitted rate | 94.251 Hz |
| HH half peak-to-trough amplitude | 47.115 mV |
| U(1) stable radial amplitude | 46.788 mV |
| Phase-speed Fourier RMSE | 0.01125 rad/ms |
| Phase-aligned voltage trace RMSE | 2.326 mV |

The HH-derived seventh-order phase fit is calibrated from the HH trajectory, so this is a reconstruction/calibration result, not an independent prediction. The amplitude comparison is separate: the published radial amplitude fit tracks the HH amplitudes closely over the tested current range.

`validate_waveforms.py` now windows each comparison on a full trough-to-trough cycle (so the rising limb is present) and simulates at least two U(1) cycles, so every reported metric (full RMSE, peak error, half-width, rise/fall, period error, interspike RMSE) is finite; a non-finite metric raises rather than being silently averaged away. Across the tested currents 17.5–43.0 µA/cm² the mean absolute errors are approximately: full-trace RMSE 1.21 mV, peak error 0.32 mV, half-width error 0.0013 ms, period error 0.035 ms, interspike RMSE 0.80 mV. These are calibration comparisons against HH, not independent biological validation.

## Important unresolved issues

1. **Radial coefficient A:** The article says A is negative but does not provide its numerical value in the main text. The implementation therefore exposes `radial_relaxation_time_ms` and derives A so the radial relaxation time at the `s=0` reference point has the selected value. The default 1 ms is a provisional calibration choice, not a paper-reported value. Replace it when a transient-based estimate is available.
2. **Phase coefficient convention:** At 26.28 µA/cm², a direct HH Fourier extraction gives first and second harmonic amplitudes of about 1.465 and 1.135 rad/ms, with phase angles about +0.353 and +1.374 rad. Eq. (20), interpreted literally in Eq. (11), gives amplitudes about 0.732 and 0.571 and phase angles about -0.357 and -1.399 rad. The near factor-of-two and phase-sign difference points to a normalization/convention ambiguity between the printed fit and the explicit Fourier equation. The project keeps the literal published path separate from the independently fitted path rather than silently changing the paper's formula.
3. **Voltage centering:** The U(1) waveform is centered on the cycle midpoint `Vmid`; it is not simply `Vrest + r*cos(phi)`. The HH-derived calibration stores `Vmid` for reconstruction.
4. **Radial-flow sign consistency:** The article writes `F(r)=f[s]-f[r+s]` immediately before Eq. (13). Expanding that expression using its Eq. (12) gives the negative of the printed Eq. (13). Eq. (13), together with A<0, is the expression that yields the stable/unstable radial branches described in the following text, so this implementation follows Eq. (13). This sign discrepancy should be resolved against author code or an erratum before claiming exact reproduction.
5. **Bifurcation alignment:** The fitted `s(I)` and radial polynomial reproduce the HH amplitude branch well, but the rest-state stability boundary implied by those printed parameters does not align with the paper's reported lower HH Hopf current. Using the printed Eq. (13), the lower rest-state stability boundary is approximately 28.45 µA/cm², while the paper reports a lower HH Hopf transition at 9.780 µA/cm². The upper boundary is approximately 158.90 µA/cm², relatively close to the reported 154.527 µA/cm². `radial_audit.py` calculates these values explicitly.
6. **Complex-gradient notation:** Eq. (7) is typeset with a derivative with respect to `z`, while the subsequent amplitude/phase equations are presented as decoupled radial and angular flows. The article does not explain the complex-derivative convention. This implementation treats the explicit radial and phase equations as operative rather than claiming to derive them from Eq. (7).
7. **Scope:** The current implementation is a single neuron with constant current. Synaptic coupling and time-varying input are not included yet.

## Files

- `u1_neuron.py`: published radial equation and literal published second-order phase fit.
- `hh_reference.py`: independent classical HH reference neuron.
- `hh_phase_fit.py`: extract/interpolate Fourier phase-speed fits and run the HH-calibrated U(1) model.
- `hh_phase_fit_table.json`: generated seven-harmonic calibration table.
- `build_phase_fit_table.py`: regenerate the calibration table.
- `calibrated_demo.py`: generate a waveform overlay at 26.28 µA/cm².
- `compare_u1_hh.py`: compare the article's second-order fit and HH reference.
- `radial_audit.py`: inspect fixed points and implied radial bifurcation currents.
- `validate_waveforms.py`: trough-aligned, finite-metric waveform comparison.
- `validate_unseen_currents.py`: PCHIP-interpolated unseen-current validation.
- `tests/`: pytest regression suite (T1–T9).

## Tests

A `pytest` suite under `tests/` covers the audit regression items T1–T9:

- `tests/test_radial.py` — fixed-point invariants, `A` calibration identity, `s(I)` domain/monotonicity, and the Eq. (13) sign convention (T1, T2, T9).
- `tests/test_phase.py` — phase-coefficient/velocity finiteness and `firing_period_ms` vs simulated period (T3, T4).
- `tests/test_hh_reference.py` — HH equilibrium residual and steady-gate consistency (T5).
- `tests/test_reproducibility.py` — reproducibility-guard comparison logic (T6).
- `tests/test_interpolation.py` — PCHIP/linear agreement, node reproduction, range guard (T7).
- `tests/test_waveform_validation.py` — all waveform metrics finite; period error bounded (T8).

Run with:

```bash
python -m pytest -q
```

The calibration table can be checked for reproducibility without rewriting it:

```bash
python build_phase_fit_table.py --check
```

## Research stages (audit D3–D11)

Read-only investigations; each has its own script, report, and tests. Frozen
model files, the calibration table, and historical results are never modified.

- `d3_radial_bifurcation_structure.py` / `D3_RADIAL_BIFURCATION_STRUCTURE.md` — radial fixed-point/bifurcation structure.
- `d3_1_complex_bifurcation_classification.py` / `D3_1_COMPLEX_BIFURCATION_CLASSIFICATION.md` — complex (Hopf) classification.
- `d4_regularity_normal_form.py` / `D4_REGULARITY_NORMAL_FORM.md` — regularity (C¹\C²) and normal form.
- `d5_parameter_identifiability.py` / `D5_PARAMETER_IDENTIFIABILITY.md` — local parameter identifiability.
- `d5_1_waveform_observability.py` / `D5_1_WAVEFORM_OBSERVABILITY.md` — waveform observability (local vs global qualification).
- `d6_transient_dynamics.py` / `D6_TRANSIENT_DYNAMICS.md` — transient / dynamical identifiability.
- `d7_cross_model_discrimination.py` / `D7_CROSS_MODEL_DISCRIMINATION.md` — cross-model structural discrimination.
- `d8_matched_calibration.py` / `D8_MATCHED_CALIBRATION.md` — matched-calibration comparison.
- `d9_phase_recalibration.py` / `D9_PHASE_RECALIBRATION.md` — phase-only recalibration (H7).
- `d10_phase_generalisation.py` / `D10_PHASE_GENERALISATION.md` — generalisation, harmonic order, interpolation robustness.
- `d11_low_current_boundary.py` / `D11_LOW_CURRENT_BOUNDARY.md` — low-current false-firing decomposition (radial bistability + branch selection).
- `D11_DENDRITIC_COMPUTATION_RESEARCH_MAP.md` — research map for a future spatially distributed (dendritic) framework; no dendritic model implemented.
- `d12_cable_foundations.py` / `D12_CABLE_FOUNDATIONS.md` — passive cable equation derivation + compartmental approximation + analytical/convergence validation.
- `D12_DENDRITIC_COMPUTATION_FOUNDATIONS.md` — active dendritic dynamics, NMDA/Ca/Na spikes, nonlinear integration, synaptic input, synaptic vs intrinsic plasticity.
- `D12_DENDRITIC_EQUATION_CATALOGUE.md` — structured equation identity cards (assumptions, units, limitations).
- `D12_MATHEMATICAL_GAP_REGISTER.md` — evidence-backed open mathematical questions and the explicit relationship to U(1).
- `d13_branch_nonlinearity.py` / `D13_BRANCH_NONLINEARITY.md` — branch-level nonlinear computation (passive+AMPA vs active NMDA; supralinear, coincidence, threshold, location).
- `D13_BRANCH_INDEPENDENCE.md` — two-branch interaction `C_ij` vs coupling.
- `D13_BRANCH_COMPUTATION_GAP_REGISTER.md` — D13 gaps (no active Na/K, morphology, plasticity, validation).
- `d14_branch_coupling.py` / `D14_BRANCH_COUPLING.md` — multi-branch coupling matrix `G_eff`, local-to-global.
- `D14_LOCAL_TO_GLOBAL_COMPUTATION.md` — additivity under weak coupling; interaction grows with coupling.
- `D14_SPATIAL_REDUCTION_AUDIT.md` — single-compartment reduction valid only for `L≪λ`.
- `D14_COUPLING_GAP_REGISTER.md` — D14 gaps (active soma, biochemical coupling, strong-coupling regime).
- `d15_candidate_framework.py` / `D15_EVIDENCE_SYNTHESIS.md` — D1–D14 synthesis; provisional architecture specification (not a simulator; `is_validated()=False`).
- `D15_FRAMEWORK_REQUIREMENTS.md` — hard constraints + structural/identifiability/validation requirements.
- `D15_ARCHITECTURE_COMPARISON.md` — soma/phase/dendritic trade-offs (no architecture declared best).
- `D15_PLASTICITY_AND_VALIDATION_STRATEGY.md` — plasticity requirements + V0–V5 validation tiers.

## Run

Python 3.10+ is recommended.

```bash
python -m pip install -r requirements.txt
python u1_neuron.py
python compare_u1_hh.py
python radial_audit.py
python calibrated_demo.py
```

To regenerate the HH-derived seventh-order fit table:

```bash
python build_phase_fit_table.py
```

Do not label the calibrated version an exact reproduction of the authors' unpublished seventh-order parameterization. It is a transparent, independently fitted implementation of the U(1) phase-amplitude framework.
