# D3.1 — Full Complex-System Bifurcation Classification

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d3_1_complex_bifurcation_classification.py` (read-only). Frozen files were not modified.
This supersedes the over-strong "1-D ⇒ no Hopf" statement in D3.

## 1. Setup

State `z = r e^{iφ}`; `ż = (ṙ + i r φ̇)e^{iφ}` with
`ṙ = A·r·[r² + b·r + Q0(s)]`, `b = 3s − p1 − p2`, `Q0(s)=p1p2 − 2(p1+p2)s + 3s²`
(`u1_neuron.py:121-135`), and `φ̇ = ω + Σ|c_n|(r/scale)^n cos(nφ+arg c_n)`
(`u1_neuron.py:159-182`), so `φ̇|_{r=0} = ω`.

In polar form a 2-D Hopf is `ṙ=r·G(r,μ)`, `φ̇=Ω(r,μ)`; the radial exchange of stability at
`r=0` is exactly how a Hopf appears. The rest state `z=0` has complex linearization
`λ(s) = A·Q0(s) + i·ω(s)`.

## 2. Formal Hopf conditions (Re λ = 0 ⇔ Q0 = 0)

| s* | I* = s⁻¹(s*) | ω(s*) (rad/ms) | dReλ/ds | Re λ(s*) |
|---:|---:|---:|---:|---:|
| 11.2136 | 28.4514 | 1.87498 | +0.065283 | ~1e-16 |
| 41.8496 | 158.8951 | 0.50844 | −0.065283 | ~6e-16 |

Paper HH currents: lower 9.780, upper 154.527.

- **ω ≠ 0** at both crossings (phase velocity does not vanish) — condition (i) holds.
- **Transversality** `dReλ/ds = A·Q0'(s*) ≠ 0` at both — condition (ii) holds.
- So a **formal complex-eigenvalue crossing** exists at `I*≈28.45` and `I*≈158.90`.

## 3. Smoothness at the origin (decisive caveat)

In Cartesian form `ṙ = A(|z|³ + b|z|² + Q0|z|)` contributes `A·b·|z|·z` to `ż`:

| s* | b = 3s*−p1−p2 | A·b (`|z|z` coeff) | C² at 0 |
|---:|---:|---:|:--:|
| 11.2136 | −45.9541 | +3.2641e-02 | **False** |
| 41.8496 | +45.9541 | −3.2641e-02 | **False** |

`|z|·z` is homogeneous degree 2 and **Fréchet-differentiable at `z=0`** with `Dg(0)=0`
(first partials continuous ⇒ C¹), but its **second partials are direction-dependent** (∉C²),
when `b≠0`. The phase harmonics `r^n cos(nφ+·) = Re(· z^n)` are smooth polynomials, so the
non-smoothness comes from the radial flow. **The vector field is C¹ but not C² at the origin.**
(Derivation: D4 §2; this corrects the earlier "C⁰ but not C¹" label — the obstruction is loss
of C², not of C¹.)

## 4. Leading radial normal form

`ṙ = A·Q0·r + A·b·r² + A·r³ + …`; cubic coefficient `A = −7.10e-4 < 0`.

| s* | cubic | r_+(s*) = −b | onset type |
|---:|---:|---:|:--|
| 11.2136 (lower) | −7.10e-4 | +45.9541 | **hard** (r_+>0, finite-amplitude cycle born) |
| 41.8496 (upper) | −7.10e-4 | −45.9541 | **soft** (r_+≤0, amplitude → 0) |

The two boundaries are **not the same type**: the lower onset is hard (finite-amplitude,
subcritical-like, with an unstable cycle at 0), the upper onset is soft (amplitude grows from 0).

## 5. Classification

Evidence: formal Hopf crossing **yes**; `ω≠0` **yes**; transversal **yes**; field **not C²**;
lower onset **hard**, upper onset **soft**.

- **Possibility 1 (same local Hopf as HH, wrong current):** *partially supported.* A formal
  complex-eigenvalue crossing exists at `I*≈28.45/158.90`, and the lower onset is qualitatively
  subcritical-like (finite-amplitude, hard) as in classical HH. But the crossing is displaced from
  HH's 9.780/154.527.
- **Possibility 2 (different structure):** *supported.* The non-smooth `|z|z` term and the
  hard/soft asymmetry differ from a smooth Hopf normal form.
- **Possibility 3 (insufficient to establish equivalence):** *the honest verdict.* Because the
  field is **not C² at `z=0`** (C¹ but not C²; D4 §2), the classical (smooth) Hopf theorem does
  not strictly apply, so rigorous equivalence to HH's smooth Hopf is **not established**.

**Bottom line:** the transition is a *formal, non-classical Hopf-like crossing* (complex eigenvalue
`A·Q0 + iω` crossing the imaginary axis transversally with `ω≠0`), but the non-smooth radial term
and the hard/soft asymmetry mean it cannot be certified as the same smooth Hopf mechanism as HH.
This **does not invalidate** the D3 polynomial mismatch; it refines its interpretation: the
displacement is real, and the model's transition is not a textbook smooth Hopf.

## 6. Not established / not claimed

- No rigorous first-Lyapunov-coefficient computation (optional stretch); type inferred at leading order.
- HH referenced qualitatively; no new HH bifurcation numerics.
- No model change; counterfactual not adopted; no validation/perfection claim.

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d3_1_complex_bifurcation_classification.py
```

Frozen-file checksums unchanged by this analysis (verified before/after).