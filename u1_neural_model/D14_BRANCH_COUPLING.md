# D14 — Multi-Branch Coupling & Local-to-Global Computation

**Status:** complete (read-only). Reuses D12 cable parameters/conductances and
D13 synapse/branch definitions **without modifying them**. Generalises D13's
two-branch Y to `M` branches joined at a shared lumped soma (parent) node.
No frozen file touched. No biological-validation claim.

Code: `d14_branch_coupling.py`. Frozen dependencies: D12 `c2533c32`, D13 (own).

## 1. Model & coupling matrix

`M` identical sealed-end branches (`n=20`, `L=500 µm ≈ 1 λ`) meet at one lumped
soma node (leak `g_soma=10·g_m`, capacitance `c_soma=10·c`). The proximal
compartment of branch `i` couples to the soma through `g_c[i]`. NMDA synapses
(D13 illustrative, `g_bar=1 nS`) sit mid-branch. Units D12 (V, A, s, Ω, F);
`V_rest=-65 mV`, `E_syn=0 mV`.

The **effective branch-to-branch coupling matrix** (transfer mediated by the
soma) is
`G_eff[i,j] = g_c[i]·g_c[j]/g_soma` (off-diagonal), `G_eff[i,i]=g_c[i]`.
It is symmetric with rank-1 off-diagonal structure and scales as `g_c²/g_soma`:

| g_c (S) | G_eff off-diag (S) | G_eff diag (S) |
|---|---|---|
| 1e-10 | 1.27e-11 | 1.00e-10 |
| 1e-9 | 1.27e-9 | 1.00e-9 |
| 1e-8 | 1.27e-7 | 1.00e-8 |

Stronger coupling → quadratically larger cross-branch transfer.

## 2. Local-to-global (M=3, one NMDA input per branch)

`Y_global` = somatic EPSP amplitude with all inputs active; `Y_i` = somatic
amplitude with only branch `i` active; interaction `C = Y_global − Σ Y_i`
(all at the soma — proper local-to-global measure).

| g_c (S) | Y_global (mV) | Σ Y_i (mV) | C (mV) | C/Y_global |
|---|---|---|---|---|
| 1e-10 | 0.835 | 0.835 | +0.0003 | 0.000 |
| 1e-9 | 2.276 | 2.258 | +0.018 | 0.008 |
| 1e-8 | 2.714 | 2.645 | +0.069 | 0.025 |

**The global (somatic) response is approximately the sum of the single-branch
somatic responses** — local computations combine near-additively under weak
electrotonic coupling. The interaction `C` is small and **grows with `g_c`**
(independence degrades as coupling rises), reaching ~3% at `g_c=1e-7 S`.

## 3. Coupling dependence

`Y_global` and `C` both increase monotonically with `g_c`
(`C/Y_global`: 0 → 0.030 over `g_c=1e-11…1e-7 S`). See
`D14_LOCAL_TO_GLOBAL_COMPUTATION.md` for the full table.

## 4. Reduction audit

See `D14_SPATIAL_REDUCTION_AUDIT.md`. A single-compartment (lumped) reduction
matches the full multi-compartment branch only for compact `L≪λ`; relative
error grows from `1.0e-3` (L=0.2λ) to `4.0e-1` (L=2λ).

## 5. Gaps

See `D14_COUPLING_GAP_REGISTER.md` (no active soma, no biochemical coupling,
electrotonic-only, illustrative constants, no plasticity/validation).