# D9 — Phase-Only Recalibration of the U(1) Neuron

**Status:** read-only investigation. No frozen file modified; no production/C++
wiring changed. `A`, `p1`, `p2` and the radial amplitude scale are the frozen
`U1Parameters()` defaults and are **never refit**. Only the *phase law* varies.

**Hypothesis (falsifiable):** can *independently* calibrated phase dynamics repair
U(1) timing **while preserving** the radial (amplitude) prediction?

---

## 1. Structural basis (why this is well posed)

The model is triangular / decoupled (`u1_neuron.py`):

| field | depends on | line |
|---|---|---|
| `radial_rhs(r; A,p1,p2,s)` | `r` only | 121–135 |
| `angular_velocity(phi,r; omega,c_n)` | `(phi, r)` | 159–182 |

There is **no phase → radial feedback**. Consequently the radial trajectory
`r(t)` is integrated **once**, independently of the phase law, and **reused
verbatim** for every phase candidate. This makes radial identity *bit-for-bit*
by construction — it is **not** a property of a coupled adaptive solve (which
would let phase stiffness perturb the step sequence and hence the sampled
`r(t)`).

Frozen parameters: `A = -7.103021e-04`, `p1 = 53.0632`, `p2 = 26.5316`,
phase scale `= p1 = 53.0632` (published `rho = r/p1`; HH table uses
`rho = r/r_reference` — each candidate keeps its own documented convention).

---

## 2. Candidates and held-out protocol

| id | phase law | radial norm | role |
|---|---|---|---|
| **P** | published Eq. (20), 2nd order | `rho=r/p1` | frozen baseline |
| **H2** | HH-calibrated, 2nd order | `rho=r/r_ref` | order control |
| **H7** | HH-calibrated, 7th order | `rho=r/r_ref` | candidate |

* **Calibration set (train):** the 7 frozen table currents
  (`hh_phase_fit_table.json`, 15–46.3 µA/cm²), PCHIP-interpolated.
* **Held-out (fresh, not in table):** `I = 25.0` and `I = 37.5` µA/cm²
  (strictly inside range). HH reference regenerated on the *same* grid
  (`DT=0.01`, `DUR=200`, `transient=100`).
* `H2` vs `H7` isolates the effect of **Fourier order** at matched calibration
  source; `P` vs `H2/H7` isolates the effect of **calibration source**.

---

## 3. Conditioning (measured, not assumed)

The forward Fourier **design matrix is orthogonal** on a uniform phase grid:

| order | design cond |
|---|---|
| 2 | 1.41481 |
| 7 | 1.41481 |

Order does **not** degrade the forward fit (cond unchanged, ~√2). The severe
ill-conditioning reported in **D5.1** (cond ≈ 2.2×10⁶) lives in the **inverse**
map (parameters → waveform). D9 does **not** re-estimate phase parameters from
data, so that ill-conditioning does not enter here and **no regularization is
required** for the forward fit. This is reported explicitly rather than assumed
away; regularization would matter only for a future inverse/estimation study.

---

## 4. Bit-for-bit radial identity

`r(t)` is the same object for all candidates; verified for **steady** (`r0=r₊`)
and **off-cycle** (`r0=0.4 r₊`) initial data:

| I | init | bitwise identical | r_end (mV) |
|---|---|---|---|
| 25.0 | steady | True | 47.284354 |
| 25.0 | off-cycle | True | 47.284354 |
| 37.5 | steady | True | 42.571068 |
| 37.5 | off-cycle | True | 42.571068 |

The amplitude envelope `ptp(V) = 2 r₊` is fixed purely by the frozen radial
fixed point and is therefore identical across candidates (up to ~1e-3 sampling
error at finite `dt`); it is **not** altered by the phase recalibration.

---

## 5. Held-out results (frozen radial; phase candidate varies)

**I = 25.0 µA/cm²** (HH rate 93.46 Hz, HH ptp 95.15 mV)

| cand | rate_emp (Hz) | rate_ana (Hz) | ptp (mV) | nRMSE | radial bit-for-bit |
|---|---|---|---|---|---|
| P  | 280.05 | 280.05 | 94.57 | 0.354 | True |
| H2 | 47.99  | 47.99  | 94.57 | 0.298 | True |
| **H7** | **92.73** | **92.73** | 94.57 | 0.339 | True |
| oracle fresh-H7 | 92.70 | — | — | — | interpolation check |

**I = 37.5 µA/cm²** (HH rate 107.05 Hz, HH ptp 86.06 mV)

| cand | rate_emp (Hz) | rate_ana (Hz) | ptp (mV) | nRMSE | radial bit-for-bit |
|---|---|---|---|---|---|
| P  | 267.99 | 267.98 | 85.14 | 0.423 | True |
| H2 | 100.13 | 100.12 | 85.14 | 0.402 | True |
| **H7** | **106.17** | **106.16** | 85.14 | 0.418 | True |
| oracle fresh-H7 | 106.17 | — | — | — | interpolation check |

The oracle (a fresh 7th-order fit *at* the held-out current, using held-out data
— diagnostic only) matches the interpolated H7 to ≤0.03 Hz, so PCHIP
interpolation contributes negligible error; the H7 result is not an
interpolation artifact.

---

## 6. Findings

1. **Timing repaired.** H7 reproduces the held-out HH rate to **<1%**
   (92.73 vs 93.46; 106.17 vs 107.05), whereas the frozen published phase P is
   **~3× too fast** (280 / 268 Hz) — the known U(1) timing failure.
2. **Order is decisive (measured, not assumed).** At matched HH calibration,
   2nd order (H2) is *insufficient*: 47.99 Hz at I=25 (≈2× too **slow**) and
   100.13 Hz at I=37.5. The 7th-order harmonic content is what repairs timing.
   This is a measured ordering effect, not a presumption that "higher wins".
3. **Waveform tradeoff (honest).** H7 has the best *rate* but its waveform
   nRMSE (0.339 / 0.418) is slightly **worse** than H2 (0.298 / 0.402), though
   still **better than frozen P** (0.354 / 0.423). H2 has the best *waveform*
   but the wrong rate. The residual nRMSE floor (~0.3–0.42) reflects the
   structural mismatch between the U(1) sinusoidal phase waveform `r·cosφ` and
   the asymmetric HH spike; the 7th-order phase reduces (not eliminates) it.
4. **Amplitude preserved bit-for-bit.** `r(t)` is identical across candidates by
   construction; `ptp = 2 r₊` is unchanged (94.57 / 85.14 mV) and already close
   to HH (95.15 / 86.06 mV).

---

## 7. Success-criteria verdict

| criterion | result |
|---|---|
| (1) held-out **rate + waveform** improvement over frozen P | **met** (rate 280→92.7, 268→106.2; nRMSE 0.354→0.339, 0.423→0.418) |
| (2) radial preserved **bit-for-bit** | **met** (`r(t)` array-equal; `ptp=2r₊` unchanged) |
| (3) stability (no rejection trigger) | **met** (Ω>0, continuous winding, finite rate) |

**H7 ACCEPTED.** An independently calibrated 7th-order phase law repairs U(1)
timing on held-out currents while leaving the radial amplitude prediction
bit-for-bit unchanged.

---

## 8. Scope and limitations

* Agreement is with the **frozen HH reference**, not biological ground truth.
* The comparison holds the radial law fixed; it does **not** claim the published
  phase is "wrong" in its own regime — only that, against this HH reference, a
  higher-order recalibration is needed for timing.
* Waveform agreement remains bounded by the sinusoidal-vs-spike shape mismatch;
  phase recalibration improves timing and alignment but does not remove that
  structural floor.
* A future inverse study (estimating phase parameters from noisy data) would
  reintroduce the D5.1 ill-conditioning and require regularization; that is out
  of D9 scope.

---

## 9. Reproducibility

* Frozen files untouched (SHA256 + mtimes verified unchanged before/after).
* Run: `/home/astro/Documents/AstroNeural/.u1/bin/python3 d9_phase_recalibration.py`
* Tests: `tests/test_d9_phase_recalibration.py` (11 tests, fast; no heavy HH/oracle sims).
* Synthetic only; no biological-noise distribution assumed; no model change to
  force a result; the failed-rate candidate (H2) is retained and reported.