# D6 — Transient Dynamics & Dynamical Identifiability

Reference: Lin et al. (2022), *U(1) dynamics in neuronal activities*, Sci. Rep. 12, 17629.
Script: `d6_transient_dynamics.py` (read-only; imports frozen modules and the D5 module, modifies
nothing frozen). Companion to D5/D5.1. No model change; synthetic noise is explicitly labelled
exploratory (no biological noise distribution assumed); no validation/perfection claim.

**Motivation.** D5 proved `A` is **not** recoverable from steady-state observables (`∂r±/∂A=0`).
D6 asks what **transient** measurements recover the radial dynamics, and whether the transient
distinguishes the U(1) radial flow from competing relaxation models.

## 1. Analytic transient solution and recovery of `A`

At fixed current the radial flow is `rdot = A·r·B(r)`, `B(r)=r²+βr+Q0`,
`β=3s−p1−p2`, `Q0=p1p2−2(p1+p2)s+3s²`. `A` is a **pure time scale**:
`r(t;A,p1,p2)=R(A t; p1,p2)`. The ODE separates, and partial fractions give the implicit solution

`A·t = H(r) − H(r0)`,  `H(r) = (1/Q0)ln|r| + (1/(r₊(r₊−r₋)))ln|r−r₊| − (1/(r₋(r₊−r₋)))ln|r−r₋|`.

Hence **`A` is the slope of `H(r(t))` vs `t`** (given `p1,p2`). Numerically (noise-free, I0=26.28):

| quantity | value |
|---|---|
| `A` recovered from `H(r(t))` slope | −7.10302138e-04 |
| true `A` | −7.10302138e-04 |
| relative error | **6.5e-12** |

`A` is recovered **exactly** from a transient — but only *given* `p1,p2` (which fix `H`).

## 2. Relaxation time vs operating point

Local relaxation rate `λ = A·r₊(r₊−r₋)` (eigenvalue at the stable cycle; `A<0 ⇒ λ<0`),
`τ_rel = 1/|λ|`:

| I (µA/cm²) | r₊ (mV) | r₋ (mV) | λ (1/ms) | τ_rel (ms) |
|---:|---:|---:|---:|---:|
| 15.00 | 51.2024 | 13.5384 | −1.36981 | 0.73003 |
| 20.00 | 49.2467 | 7.5105 | −1.45993 | 0.68496 |
| 26.28 | 46.7884 | 1.7167 | −1.49791 | 0.66760 |
| 30.00 | 45.3646 | −1.1571 | −1.49905 | 0.66709 |
| 35.00 | 43.4917 | −4.5816 | −1.48509 | 0.67336 |
| 40.00 | 41.6599 | −7.6326 | −1.45862 | 0.68558 |
| 46.30 | 39.3996 | −11.0823 | −1.41276 | 0.70783 |

`τ_rel` is **U-shaped** in current (minimum ≈0.667 ms near I≈30), varying ~6% over the range
through `r±(s)`. The relaxation time is therefore an operating-point-dependent observable.

## 3. Identifiability of `(A,p1,p2)` from a transient

Jacobian of the sampled trajectory `r(t)` (80 samples) wrt `(A,p1,p2)`:

| Jacobian | singular values | condition | rank |
|---|---|---|:--:|
| raw dimensional | [1.15e5, 0.335, 9.26e-3] | 1.24e7 | **3** |
| normalized (relative, scale-free) | [7.46, 0.446, 0.0108] | **690** | **3** |

Parameter correlation `|corr|` (from `JᵀJ`, scale-invariant):

```
        A      p1     p2
A  [ 1.000  0.998  0.997 ]
p1 [ 0.998  1.000  0.990 ]
p2 [ 0.997  0.990  1.000 ]
```

**Findings.**
- The trajectory Jacobian is **full column rank (3)** ⇒ `(A,p1,p2)` are **locally structurally
  identifiable** from a transient (in the noise-free, local sense of D5.1).
- But it is **severely ill-conditioned** (normalized cond ≈690; raw ≈1.2e7) with **correlations
  >0.99** between `A` and `p1,p2`. A 0.5-step move along the least-observed direction changes the
  trajectory by only **6.7e-5 relative**. This is **practical near-non-identifiability**, a
  scale-invariant, optimizer-independent conclusion (the correlation matrix and rank do not depend
  on units or on any optimizer).
- Mechanistically, `A` enters only as the time scale, while the local rate `λ=A r₊(r₊−r₋)` couples
  `A` with `(p1,p2)`. **`A` is identifiable from the transient only conditionally on `p1,p2`** —
  exactly the qualification D5 anticipated.

## 4. Model discrimination: U(1) vs pure exponential

For a pure exponential relaxation, `ln|r−r₊|` is linear in `t` (R²=1) with a constant rate. For
the U(1) flow the approach is **non-exponential**:

| metric | value | meaning |
|---|---:|---|
| linear-fit R² of `ln|r−r₊|` vs `t` | 0.9553 | < 1 ⇒ curved (non-exponential) |
| instantaneous-rate coefficient of variation | 0.483 | rate varies ~48% along the trajectory |
| instantaneous rate range (sampled) | [−0.30, −0.059] /ms | varies; asymptotic limit `λ=−1.498` |
| asymptotic `λ` (r→r₊) | −1.4979 /ms | the r→r₊ limit |

The U(1) transient is **distinguishable from a single exponential** by its curved `ln|δ|` and its
strongly varying instantaneous rate (the trajectory over 4τ does not fully converge, so the sampled
rate has not yet reached the asymptotic `λ`). This is a genuine shape-based discriminant, though
modest (R² 0.955) over a single 4τ window.

## 5. Noise and temporal sampling (synthetic, exploratory)

`A`-only recovery (given `p1,p2`), relative error of `A`:

| σ (mV) \ dt (ms) | 0.010 | 0.050 | 0.100 |
|---|---:|---:|---:|
| 0.1 | 1.8e-3 | 5.4e-3 | 1.8e-3 |
| 0.5 | 6.8e-3 | 2.9e-2 | 7.9e-3 |
| 1.0 | 7.7e-3 | 6.2e-2 | 1.3e-2 |

Joint `(A,p1,p2)` fit (illustrative, optimizer-based — **not** the identifiability evidence):

| σ (mV) | A_rel | p1_rel | p2_rel |
|---:|---:|---:|---:|
| 0.1 | 0.172 | 0.081 | 0.061 |
| 0.5 | 0.629 | 0.316 | 0.367 |

- `A`-only recovery (given `p1,p2`) is robust: **0.2%–6%** error across the synthetic noise/sampling
  grid.
- The **joint** fit is poor (A error 17%–63%) — but this is an *illustration* of the strong
  `A`–`(p1,p2)` coupling already proven by the Jacobian (corr>0.99, cond≫1), **not** the basis of
  the claim. Per the review's caution, non-identifiability is **not** inferred from optimizer
  behaviour; it rests on the optimizer-independent Jacobian rank/conditioning.
- Noise is synthetic and labelled exploratory; no biological noise distribution is assumed.

## 6. Limitations and unresolved questions

- `A` is recoverable from a transient **only given `p1,p2`** (or with a well-conditioned joint
  observable); the transient alone makes `A` and `(p1,p2)` practically near-degenerate.
- Discrimination from exponential is demonstrated for one operating point and window; a
  multi-current / longer-window study would sharpen it (not done here).
- Synthetic noise is illustrative; real biological noise and model mismatch are out of scope.
- All identifiability statements are **local, model-conditional, noise-free** (D5.1 qualification);
  global uniqueness and noisy-data identifiability are not claimed.

## 7. Research verdict

1. **`A` is exactly recoverable from a transient** as the time-scale slope of `H(r(t))` (rel err
   6.5e-12) — **given `p1,p2`**.
2. **`(A,p1,p2)` are locally structurally identifiable from a transient** (Jacobian rank 3) but
   **practically near-non-identifiable jointly** (normalized cond ≈690, correlations >0.99): `A`'s
   transient identifiability is **conditional on `p1,p2`**, confirming D5.
3. **Relaxation time is operating-point dependent** (U-shaped, ≈0.667–0.730 ms over 15–46.3).
4. **The U(1) transient is non-exponential** (R² 0.955, rate CV 0.48) and thus **distinguishable
   from a pure exponential** relaxation by transient shape.
5. **Noise/sampling:** `A` is recoverable to ~0.2–6% from a transient given `p1,p2`; joint recovery
   is ill-conditioned (illustrated, not assumed).

## Reproduce

```bash
/home/astro/Documents/AstroNeural/.u1/bin/python3 d6_transient_dynamics.py
```

Frozen-file SHA256 checksums and mtimes unchanged by this audit (verified before/after).