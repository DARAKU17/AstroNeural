# D4 — Regularity, Normal-Form Structure, and Local Equivalence

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d4_regularity_normal_form.py` (read-only; imports frozen modules, never modifies them).
No model change; no validation/perfection claim.

## 1. Setup and exact decomposition

Complex field `z = r e^{iφ}`, `ż = (ṙ + i r φ̇)e^{iφ}` with
`ṙ = A·r·[r² + b·r + Q0]`, `b = 3s − p1 − p2`, `Q0 = p1p2 − 2(p1+p2)s + 3s²`,
`φ̇ = ω + Σ|c_n|(r/scale)^n cos(nφ+arg c_n)`. At `I0 = 26.28`:

| quantity | value |
|---|---:|
| s0 | 10.363260 |
| b0 = 3s0−p1−p2 | −48.505021 |
| Q0(s0) | 80.319887 |
| A | −7.103021e-04 |
| ω0 | 1.897728 |
| L = A·Q0 + iω0 | −0.057051 + 1.897728 i |
| A·b0 (non-smooth coeff) | +3.445322e-02 |

Exact algebraic split (all terms polynomial in `z, z̄` except one):

`F(z) = L z + A z²z̄ + A b |z| z + Σ_n i|c_n|/(2·scaleⁿ)(e^{i arg_n} z^{n+1} + e^{−i arg_n} z̄ⁿ z)`.

Numerical check: `max |F − smooth − A b |z|z| = 2.473e-16` over 40 sample directions ⇒ the
decomposition is exact to machine precision. **The only non-smooth term is `A b |z| z`.**

## 2. Regularity: F ∈ C¹ but F ∉ C²

`g(z) = |z|z` is homogeneous degree 2 with `g(0)=0` and `|g(z)|/|z| = |z| → 0`, so `g` is
Fréchet-differentiable at 0 with `Dg(0)=0`. Its first partials
(`r + x²/r`, `xy/r`, `r + y²/r`) are continuous and →0 at the origin ⇒ `g ∈ C¹`.
Second partials are direction-dependent ⇒ `g ∉ C²`. Hence `F ∈ C¹`, `F ∉ C²`.

Numeric corroboration:

| check | value | meaning |
|---|---:|---|
| Jacobian → L, max deviation | 6.890e-05 | first order continuous (C¹) |
| 2nd-derivative x-vs-y max diff | 8.182e-02 | second order direction-dependent (∉C²) |

**Correction to D3.1:** D3.1 §3 states the field is "C⁰ but not C¹ at the origin." That is
incorrect. `g=|z|z` is Fréchet-differentiable at 0 (`Dg(0)=0`), so the field is **C¹ but not C²**.
The non-smoothness obstructs C², not C¹. (See §6.)

## 3. A polynomial T2 cannot remove |z|z

Least-squares fit of `|z|z` (real and imaginary parts) by homogeneous quadratics
`{x², xy, y²}` over a [−1,1]² grid gives relative residual **1.0000** — the quadratic
polynomials are orthogonal to `|z|z`, so no smooth (polynomial) change of coordinates cancels it.

## 4. C¹ pushforward removes the |w|w term

C¹ change `z = T(w) = w + c|w|w`, pushforward `ẇ = [DT(w)]⁻¹ F(T(w))`.
Because `Dg` is **anisotropic** (`Dg(t·d) = t·M`, `M=[[1+dx², dx dy],[dx dy, 1+dy²]]`, not
complex-linear), the `|w|w` coefficient of `ẇ` is `(Lc + A b)d − c·M(Ld)`, and solving it to
zero gives the **real** cancelling choice `c = A b / Re(L)` (well-defined, `Re(L)≠0`), **not**
`A b / L`. Residual `|w|w` coefficient α by choice of c:

| c | α (residual) |
|---|---:|
| 0 | +3.445251e-02 |
| −A b / L | +3.448366e-02 |
| +A b / L | +3.442140e-02 |
| **A b / Re(L) = −0.603898** | **−4.236008e-05** |

α vanishes (≈ −4.2e-5, ~1000× smaller, residual is finite-difference error) **only** for
`c = A b / Re(L)`. The transformed field is still C¹ but **not C²** (the C¹ map cannot create
C² regularity). This corrects the earlier plan's `c = ±A b / L`.

## 5. Invariants and local equivalence (restricted to C² equivalences)

- The 1-jet `L` and eigenvalues `A·Q0 ± iω` are **C²-invariants**.
- The non-C² obstruction (loss of C²) is invariant **under C² changes only**.
- `A·b` is **coordinate-dependent and NOT invariant**: a C¹ map removes the term (§4).
- HH is C^∞ with a smooth Hopf normal form (no quadratic term); the U(1) field is not C².
  They are therefore **not equivalent in the C²/smooth category**; comparison is only valid
  in the C¹ category.

## 6. Not established / not claimed

- No rigorous first-Lyapunov-coefficient computation; type inferred at leading order.
- Invariance of the non-C² obstruction is claimed only within C² changes, not C¹.
- **Correction flagged:** D3.1's "C⁰ not C¹" smoothness statement is superseded by the C¹\C²
  result here; the D3.1 normal-form classification (hard/soft) is unaffected, only the
  regularity label changes.
- No model change; counterfactual not adopted; no validation/perfection claim.

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d4_regularity_normal_form.py
```

Frozen-file checksums unchanged by this analysis (verified before/after via mtime and SHA256).