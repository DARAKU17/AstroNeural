# D3 — Structural Analysis of the Radial Bifurcation Mismatch

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d3_radial_bifurcation_structure.py` (read-only). Frozen files were not modified.
The counterfactual `(p1,p2)` below is a **diagnostic only** and is **not** adopted.

## Research question

Does the U(1) radial model capture the stable oscillatory amplitude branch while
misrepresenting the resting↔oscillatory transition — and is the displacement owned by the
radial polynomial, by `s(I)`, by the model class, or a combination?

## 1. Polynomial structure (s-space, independent of `s(I)` and `A`)

From `F(r;s)=A·r·[r² + (3s−p1−p2)r + Q0(s)]` with `Q0(s)=p1p2−2(p1+p2)s+3s²`
(`u1_neuron.py:121-135`):

- `Q0(s)=0` roots (rest stability changes): **s = 11.2136, 41.8496**.
- `D(s)=0` roots (non-zero cycle existence), `D(s)=(p1−p2)²+2(p1+p2)s−3s²`
  (`u1_neuron.py:146`): **s = −4.1045, 57.1677**.
- Rest stable for `s<11.2136` or `s>41.8496`; unstable between.
- Non-zero cycles exist for `−4.1045 < s < 57.1677`.

`F'(0)=A·Q0(s)` (`radial_audit.py:10-12`): since `A<0`, rest stability is set by the sign of
`Q0`, and **`A` cancels from the transition location** (verified: Q0 roots unchanged for any `A`).

## 2. Attribution: s-space vs current-space

| boundary | s* (polynomial) | s(HH current) | gap in s | I* = s⁻¹(s*) | paper I | gap in I |
|---|---:|---:|---:|---:|---:|---:|
| lower | 11.2136 | 1.3189 (at 9.780) | **9.8946** | 28.4514 | 9.780 | **18.6714** |
| upper | 41.8496 | 41.0230 (at 154.527) | **0.8266** | 158.8951 | 154.527 | **4.3681** |

The `s(I)` reconstruction residual is ≤0.42 mV (Eq. 19 audit), which is **negligible** against
the lower s-space gap of 9.89. Therefore the current-space displacement (18.67 µA/cm² at the
lower boundary) is **owned by the polynomial root location `s_lo*=11.2136`**, not by `s(I)`.
The upper boundary is close (gap in s only 0.83) because `s_hi*=41.8496` happens to lie near
`s(154.527)=41.0230` — a coincidence of the printed `(p1,p2)`, not a validated alignment.

## 3. Diagnostic counterfactual (NOT adopted)

The `(p1,p2)` that would place the `Q0` roots exactly at the HH-transition s-values
(`s(9.780)=1.3189`, `s(154.527)=41.0230`) is:

- **Required `p1 = 60.8452`, `p2 = 2.6678`** (printed `p1 = 53.0632`, `p2 = 26.5316`).

Amplitude side-effect at I = 26.28: stable `r*` printed = **46.788 mV**, counterfactual = **49.298 mV**.

Implication: `p1,p2` simultaneously set the transition location **and** the stable-amplitude
scale. The transition therefore **cannot be corrected independently of the amplitude branch** —
adopting the counterfactual would break the amplitude reconstruction. This is a structural
coupling, not a free tuning knob.

## 4. Transition scan (frozen `radial_rhs`, integrated)

Across `I_onset = s⁻¹(s_lo*) = 28.4514`:

| I | r(200 ms) |
|---:|---:|
| 25.6063 | 0.000000 |
| 28.4514 | 45.954079 |
| 31.2965 | 44.874621 |

Below onset `r→0` (rest stable); at/above onset `r` grows to the stable cycle. This confirms the
onset is an **exchange of stability at r=0** (the unstable cycle collides with the rest state when
`Q0=0`), i.e. a saddle-node/transcritical-type transition in the 1-D radial flow.

## 5. Dimensional / class argument

The radial model is **1-D in r**. Its transition is an exchange of stability at `r=0`, **not a
Hopf** — a 1-D flow cannot undergo a Hopf. HH onset is a **2-D Hopf** in `(V,m,h,n)`. The two
"transition currents" are therefore **not like-for-like observables**; the radial model's
`Q0`-root onset and HH's Hopf onset are different bifurcation types.

## Conclusion (what is established vs not)

- **Established:** the lower-boundary mismatch is a structural property of the radial polynomial
  (`s_lo*=11.2136` fixed by `p1,p2`), not of `s(I)` (residual ≤0.42 mV) and not of `A` (cancels).
  The upper boundary is coincidentally close. `p1,p2` couple transition and amplitude, so the
  transition cannot be fixed independently. The model class (1-D, no Hopf) is a further
  structural reason the transitions differ.
- **Not established:** whether the authors' original HH/fit would shift these structures; the
  counterfactual is diagnostic and not adopted; no biological validity is claimed.

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d3_radial_bifurcation_structure.py
```

Frozen-file checksums are unchanged by this analysis (verified before/after).