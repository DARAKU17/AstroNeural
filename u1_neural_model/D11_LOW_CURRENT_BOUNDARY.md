# D11 — Low-Current Boundary, Quiescence Recovery, and the Research Boundary

**Status:** read-only investigation. No frozen file modified; `A, p1, p2` and the
radial amplitude scale are the frozen `U1Parameters()` defaults and are **never
refit**. The H7 baseline and all D1–D10 results are treated as frozen evidence.
No parameters are adopted. No biological-validity claim is made.

**Motivation.** D10 established that the HH-calibrated 7th-order phase model (H7)
generalises across the firing domain (median rate error 0.21%, max 1.94%, min Ω
> 0, N=6–7 necessary, PCHIP-Cartesian essential, radial bit-for-bit invariant),
but **false-fires at I=15–16 µA/cm²** where the frozen HH reference is quiescent.
D11 decomposes that discrepancy into its mathematical causes **without** modifying
or invalidating H7.

---

## 1. Research questions

1. Does the false-firing originate in the radial dynamics, the phase dynamics,
   their interaction, the current→radial mapping, or the polar representation of
   quiescence?
2. Can the radial subsystem independently predict the HH quiescence onset?
3. Can the phase remain rotational while HH is quiescent?
4. Does the combined model possess a mathematically meaningful quiescent state?
5. Is the current mapping responsible for the disagreement?
6. Can the existing structure represent both firing onset and cessation without
   changing its mathematical form?
7. What mathematically justified extensions could address it (derived, not
   adopted)?

---

## 2. Mathematical decomposition (derived + verified)

### 2.1 The radial flow is bistable at low current

The radial ODE is
\[
\dot r = F(r;I)=A\,r\big[r^2+(3s-p_1-p_2)\,r+Q_0(s)\big],\qquad
Q_0=p_1p_2-2(p_1+p_2)s+3s^2 .
\]
Its fixed points are \(r=0\) (rest) and the roots of the bracket. Linearising,
\(F'(0)=A\,Q_0\) and \(F'(r_\pm)=A\,(2r_\pm^2+(3s-p_1-p_2)r_\pm+Q_0)\).

**Numerical structure (frozen parameters, `A=-7.103e-4`):**

| I | r₋ (unstable) | r₊ (stable) | F′(0) | F′(r₊) | rest stable | cycle stable | bistable |
|---|---|---|---|---|---|---|---|
| 10 | 22.25 | 52.84 | −0.835 | −1.148 | True | True | **True** |
| 15 | 13.54 | 51.20 | −0.492 | −1.370 | True | True | **True** |
| 16 | 12.18 | 50.82 | −0.440 | −1.395 | True | True | **True** |
| 20 | 7.51 | 49.25 | −0.263 | −1.460 | True | True | **True** |
| 25 | 2.79 | 47.28 | −0.094 | −1.495 | True | True | **True** |
| 30 | — (r₋<0) | 45.36 | +0.037 | −1.499 | False | True | False |
| 46.3 | — | 39.40 | +0.310 | −1.413 | False | True | False |

At low current **both \(r=0\) and \(r=r_+\) are linearly stable**, separated by the
unstable separatrix \(r_-\). The separatrix \(r_-\) crosses 0 (leaves the physical
\(r\ge0\) domain) at **I ≈ 28.5** (transcritical-type). **There is no current in
the modelled domain where \(r_+\) is born or destroyed** — the firing cycle exists
and is stable for all I. Hence the radial subsystem alone has **no rest→firing
bifurcation**.

### 2.2 The phase is rotational at both r=0 and r=r₊

| I | Ω(r=0) | rotational at 0 | Ω(r₊) | rotational at r₊ | V amplitude at r₊ |
|---|---|---|---|---|---|
| 15 | 2.016 (const) | True | [1.092, 3.381] | True | 102.4 mV |
| 16 | 2.005 | True | [1.097, 3.342] | True | 101.6 mV |
| 20 | 1.964 | True | [1.117, 3.188] | True | 98.5 mV |

At \(r=0\), \(\Omega=\omega\) (constant, ≈2 rad/ms) — the phase **still rotates**,
but \(V=r\cos\phi=0\). **Quiescence in the polar model is zero amplitude
(\(r=0\)), not phase arrest.** Therefore a positive phase velocity does **not**
imply physiological firing; the two notions must be kept distinct.

### 2.3 The false-firing is branch selection, not a broken equation

| I | U(1) quiescent branch (r₀<r₋) | U(1) firing branch (r₀=r₊) | HH rate | HH ptp |
|---|---|---|---|---|
| 15 | r_end=0, ptp=0 | r_end=51.2, ptp=102.4 | 0 (quiescent) | 0.058 |
| 16 | r_end=0, ptp=0 | r_end=50.8, ptp=101.6 | (slow transient) | 90.5 |
| 17 | r_end=0, ptp=0 | r_end=50.4, ptp=100.9 | 82.8 | 100.8 |
| 20 | r_end=0, ptp=0 | r_end=49.2, ptp=98.5 | 86.6 | 98.7 |

Starting **below the separatrix**, U(1) decays to \(r=0\) with \(V\equiv0\) —
**quiescent, matching HH at I=15**. The frozen `simulate` initialises on
\(r_0=r_+\) (the firing branch), so H7 fires. The disagreement is therefore an
**initial-condition / branch-selection effect** enabled by radial bistability, not
a numerical instability or a wrong equation.

### 2.4 What the radial mapping does and does not do

The current→radial map \(s(I)=-15.4037+0.146443\,I+6.70533\ln I\) is smooth and
monotone for I>0; it moves \(r_\pm\) continuously but **never creates an onset
bifurcation** in the modelled window. HH, by contrast, has a **single** attractor
that switches from rest to repetitive firing at ≈17 µA/cm² (a genuine bifurcation
of the 4-D HH system). The U(1) radial's **bistability is structurally different**
from HH's monostable→oscillatory transition.

---

## 3. Firing–quiescence transition: what each subsystem predicts

| question | radial only | phase only | combined (frozen) |
|---|---|---|---|
| predicts HH quiescence onset? | **No** (r₊ stable ∀I; no bifurcation) | n/a (Ω>0 ∀r) | **No** (inherits radial) |
| can be quiescent? | **Yes** (r=0 stable) | n/a (V=0 at r=0) | **Yes** (r₀<r₋ → V=0) |
| can be firing? | **Yes** (r₊ stable) | Yes (Ω>0) | **Yes** (r₀=r₊) |
| represents onset *timing*? | **No** | No | **No** (no bifurcation) |

The combined model **can represent both quiescence and firing** (bistable), and
**can reproduce HH quiescence at I=15** on the rest branch. It **cannot predict
the onset current** because the structure has no bifurcation there.

---

## 4. Candidate mathematical remedies (DERIVED, NOT ADOPTED)

Each is stated with motivation, assumptions, biological referent, parameter cost,
identifiability, and complexity. **None is adopted**; R2/R3 would modify frozen
structure (forbidden here) and R1/R3 add confounded parameters.

| id | name | motivation | params | identifiability | complexity | adopted? |
|---|---|---|---|---|---|---|
| **R1** | phase gating \(\Omega=g(r)\hat\Omega,\ g(0)=0\) | make r=0 a phase fixed point (true rest) | +1–2 (r_half) | r_half confounds with r₊ and HH onset; weak | low, breaks frozen Ω | No |
| **R2** | radial bifurcation via s(I) | r₊→0 at onset I* (saddle-node) | +1–2 (I*) | I* confounds with HH onset | high, alters published s(I) | No |
| **R3** | coupled radial–phase | φ→r feedback suppresses r at low drive | +1–2 (gain) | gain confounds with A, scale; D5.1 worse | high, destroys radial invariance | No |
| **R4** | branch selection (no new params) | recognise bistability; pick rest branch when HH quiescent | **0** | n/a | none | No (uses frozen model; no onset) |

**Assessment.** R4 is the only zero-parameter option and is fully consistent with
the frozen model, but it **does not create an onset bifurcation** — it cannot
predict *when* HH starts firing. R1–R3 each add parameters that are **not
separately identifiable** from the existing data (they confound with r₊, A, the
phase scale, or the HH onset current) and would worsen the D5.1 ill-conditioning.
Adopting any of them to "improve the fit" is **not justified** by the evidence.
The frozen H7 baseline is preserved unchanged.

---

## 5. Regression guard

Frozen H7 evaluated on the 13 D10 firing-domain held-out currents: min Ω = 0.0714
(all > 0), reproducing D10 exactly. No refit; D10 firing-domain behaviour
unchanged.

---

## 6. Limitations and unresolved questions

* Agreement is with the **frozen HH reference**, not biological ground truth.
* The radial bistability is a **structural** property of the published radial
  equation with the frozen s(I); it is not a defect introduced by calibration.
* The model **cannot predict firing onset** without a bifurcation (R2) or coupled
  feedback (R3), both of which require independent data and new, confounded
  parameters.
* Whether the biological rest→firing transition is better modelled as a
  bifurcation (R2) or as branch selection in a bistable system (R4) is **left
  open**; the present evidence does not decide it.
* Noisy-data / dynamical-noise selection between branches is out of scope.

---

## 7. Evidence-separated conclusions

* **Established:** the false-firing decomposes into (i) **radial bistability**
  (r=0 and r₊ both stable at low I; separatrix r₋ exits at I≈28.5; r₊ never
  born/destroyed in-domain), (ii) **rotational phase at r=0** (Ω=ω, V=0 —
  quiescence is zero amplitude, not phase arrest), and (iii) **branch selection**
  (frozen `simulate` starts on r₊). The model **can** be quiescent (r₀<r₋ →
  V=0), matching HH at I=15.
* **Established (negative):** the radial subsystem has **no rest→firing
  bifurcation** and cannot predict HH's onset current; positive Ω does not imply
  firing.
* **Exploratory:** remedies R1–R3 (derived, not adopted; confounded parameters).
* **Unresolved:** whether onset is a bifurcation (R2) or branch selection (R4);
  noisy branch selection.
* **Final answer:** the low-current false-firing is **not** a numerical failure
  nor a broken equation; it is a **branch-selection consequence of radial
  bistability** plus a **missing onset bifurcation** in the current mapping. The
  frozen model can represent quiescence but cannot predict its onset.

---

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d11_low_current_boundary.py
```

Frozen-file SHA256 checksums and mtimes unchanged (verified before/after). Tests:
`tests/test_d11_boundary.py`. Companion: `D11_DENDRITIC_COMPUTATION_RESEARCH_MAP.md`.