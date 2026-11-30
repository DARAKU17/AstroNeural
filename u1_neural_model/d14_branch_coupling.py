"""D14: multi-branch coupling, local-to-global computation, reduction audit.

Read-only; self-contained. Reuses D12 cable parameters/conductances and D13
synapse/branch definitions WITHOUT modifying them. Generalises D13's two-branch
Y to M branches joined at a shared lumped soma (parent) node, with a per-branch
coupling conductance g_c[i] (the coupling "matrix" is mediated by the soma).

Units follow D12 (V, A, s, Ohm, F); V_rest=-65 mV, E_syn=0 mV.

Sections:
  1. Model + coupling matrix G_eff[i,j] = g_c[i] g_c[j] / g_soma (transfer via soma).
  2. Local-to-global: global (somatic) Y vs sum of local branch amplitudes; interaction.
  3. Coupling-matrix dependence on g_c (stronger coupling -> larger G_eff, larger interaction).
  4. Reduction audit: full multi-compartment branch vs single-compartment (lumped)
     reduction; error grows with electrotonic length L/lambda.
  5. Gaps (see D14_COUPLING_GAP_REGISTER.md).

Synapse constants are D13's illustrative values (not fitted). No biological claim.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

from d12_cable_foundations import CableParams, compartment_conductances
from d13_branch_nonlinearity import AMPA, NMDA, Synapse, V_REST

FloatArray = NDArray[np.float64]


@dataclass
class MultiBranch:
    m: int = 2                 # number of branches
    n: int = 20                # compartments per branch
    L_um: float = 500.0
    cable: CableParams = None

    def __post_init__(self):
        if self.cable is None:
            self.cable = CableParams()
        self.L_cm = self.L_um * 1e-4

    def conductances(self):
        return compartment_conductances(self.n, self.L_cm, self.cable)


def coupling_matrix(g_c, g_soma):
    """Effective branch-to-branch coupling via the shared soma node.

    G_eff[i,j] = g_c[i] g_c[j] / g_soma  (i != j); diagonal = g_c[i] (to ground
    through soma leak). Units S. Symmetric, rank-1 off-diagonal structure.
    """
    g_c = np.asarray(g_c, float)
    G = np.outer(g_c, g_c) / g_soma
    np.fill_diagonal(G, g_c)
    return G


def simulate_multi(mb: MultiBranch, syn_list, t_eval, g_c, V0_parent=None):
    """Integrate M branches + shared soma node.

    syn_list: list of (branch_idx, comp, Synapse, onset_s).
    g_c: length-M coupling conductances (branch proximal end <-> soma), S.
    State: [V_b0(n), ..., V_b(M-1)(n), V_parent(1)].
    """
    _dx, _x, g_ax, g_m, c = mb.conductances()
    n, m = mb.n, mb.m
    N = m * n + 1
    V0 = np.full(N, V_REST, float)
    g_soma = g_m * 10.0
    c_soma = c * 10.0
    g_c = np.asarray(g_c, float)

    # pre-bucket synapses by branch for speed
    by_branch = [[] for _ in range(m)]
    for (bi, comp, syn, t0) in syn_list:
        by_branch[bi].append((comp, syn, t0))

    def rhs(_t, y):
        Vp = y[m * n]
        d = np.empty(N, float)
        for b in range(m):
            Vb = y[b * n:(b + 1) * n]
            off = b * n
            for i in range(n):
                ax = 0.0
                if i > 0:
                    ax += g_ax * (Vb[i - 1] - Vb[i])
                if i < n - 1:
                    ax += g_ax * (Vb[i + 1] - Vb[i])
                if i == 0:
                    ax += g_c[b] * (Vp - Vb[i])
                I = 0.0
                for (comp, syn, t0) in by_branch[b]:
                    if comp == i:
                        I += syn.g_t(_t - t0) * syn.B(Vb[i]) * (syn.E - Vb[i])
                d[off + i] = (ax - g_m * (Vb[i] - V_REST) + I) / c
        # soma node
        Is = 0.0
        for b in range(m):
            Is += g_c[b] * (y[b * n] - Vp)
        d[m * n] = (Is - g_soma * (Vp - V_REST)) / c_soma
        return d

    sol = solve_ivp(rhs, (0.0, float(t_eval[-1])), V0, t_eval=t_eval,
                    method="BDF", rtol=1e-8, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y


def somatic_amp(y, mb: MultiBranch):
    return float(np.max(y[mb.m * mb.n]) - V_REST)


def local_amp(y, mb: MultiBranch, b: int):
    """Peak EPSP amplitude at the proximal compartment of branch b."""
    return float(np.max(y[b * mb.n]) - V_REST)


def local_to_global(mb: MultiBranch, syn_list, t_eval, g_c):
    """Proper local-to-global interaction at the SOMA.

    Y_global = somatic amplitude with all inputs active.
    Y_i      = somatic amplitude with ONLY branch i's input active.
    C        = Y_global - sum_i Y_i  (interaction; ~0 if branches independent).
    Returns (Y_global, [Y_i...], C). All amplitudes measured at the soma.
    """
    m = mb.m
    Yg = somatic_amp(simulate_multi(mb, syn_list, t_eval, g_c), mb)
    Yi = []
    for b in range(m):
        only = [s for s in syn_list if s[0] == b]
        Yi.append(somatic_amp(simulate_multi(mb, only, t_eval, g_c), mb))
    C = Yg - sum(Yi)
    return Yg, Yi, C


def reduction_single_compartment(mb: MultiBranch, syn_list, t_eval, g_c):
    """Lumped reduction: each branch -> 1 compartment (total g_m, c), same soma.

    Collapses the n compartments of each branch into a single lumped compartment
    with g_m_tot = n*g_m, c_tot = n*c, coupled to the soma via g_c. Used for the
    reduction audit (full vs reduced somatic amplitude).
    """
    _dx, _x, g_ax, g_m, c = mb.conductances()
    m = mb.m
    g_m_tot = mb.n * g_m
    c_tot = mb.n * c
    g_soma = g_m * 10.0
    c_soma = c * 10.0
    g_c = np.asarray(g_c, float)
    N = m + 1
    V0 = np.full(N, V_REST, float)
    by_branch = [[] for _ in range(m)]
    for (bi, comp, syn, t0) in syn_list:
        by_branch[bi].append((syn, t0))   # collapse compartment index

    def rhs(_t, y):
        Vp = y[m]
        d = np.empty(N, float)
        for b in range(m):
            Vb = y[b]
            I = 0.0
            for (syn, t0) in by_branch[b]:
                I += syn.g_t(_t - t0) * syn.B(Vb) * (syn.E - Vb)
            d[b] = (g_c[b] * (Vp - Vb) - g_m_tot * (Vb - V_REST) + I) / c_tot
        Is = sum(g_c[b] * (y[b] - Vp) for b in range(m))
        d[m] = (Is - g_soma * (Vp - V_REST)) / c_soma
        return d

    sol = solve_ivp(rhs, (0.0, float(t_eval[-1])), V0, t_eval=t_eval,
                    method="BDF", rtol=1e-8, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y


# --------------------------------------------------------------------------
def main():
    p = CableParams()
    print("=" * 92)
    print("D14  MULTI-BRANCH COUPLING, LOCAL-TO-GLOBAL, REDUCTION AUDIT  (read-only)")
    print("=" * 92)
    print(f"Cable: lambda={p.lam*1e4:.0f} um, tau={p.tau*1e3:.2f} ms; "
          f"V_rest={V_REST*1e3:.0f} mV, E_syn=0 mV; synapses=D13 illustrative (not fitted)")
    print()

    t = np.arange(0.0, 0.120, 5e-5)

    print("-" * 92); print("1. COUPLING MATRIX G_eff[i,j] = g_c[i] g_c[j] / g_soma"); print("-" * 92)
    mb = MultiBranch(m=3)
    _dx, _x, g_ax, g_m, c = mb.conductances()
    g_soma = g_m * 10.0
    for gc_val in (1e-10, 1e-9, 1e-8):
        g_c = [gc_val, gc_val, gc_val]
        G = coupling_matrix(g_c, g_soma)
        print(f"  g_c={gc_val:.0e} S (all): G_eff off-diag={G[0,1]:.3e} S, "
              f"diag={G[0,0]:.3e} S")
    print("  => G_eff scales as g_c^2/g_soma; stronger coupling -> larger cross-branch transfer.")
    print()

    print("-" * 92); print("2. LOCAL-TO-GLOBAL (M=3 branches, NMDA, one input per branch)"); print("-" * 92)
    mb3 = MultiBranch(m=3)
    syn = [(b, mb3.n // 2, NMDA, 0.0) for b in range(3)]
    for gc_val in (1e-10, 1e-9, 1e-8):
        g_c = [gc_val] * 3
        Yg, Yi, C = local_to_global(mb3, syn, t, g_c)
        print(f"  g_c={gc_val:.0e}: Y_global={Yg*1e3:7.4f} mV  sum_Yi={sum(Yi)*1e3:7.4f} mV  "
              f"C={C*1e3:+.4f} mV  C/Y_global={C/Yg if Yg else 0:+.3f}")
    print("  => global (somatic) response ~ sum of single-branch somatic responses;")
    print("     interaction C small (weak electrotonic coupling via soma).")
    print()

    print("-" * 92); print("3. COUPLING MATRIX DEPENDENCE (M=3, NMDA, vs g_c)"); print("-" * 92)
    print(f"  {'g_c (S)':>10} {'Y_global(mV)':>13} {'sum_Yi(mV)':>12} {'C(mV)':>9} {'C/Y_glob':>9}")
    for gc_val in (1e-11, 1e-10, 1e-9, 1e-8, 1e-7):
        g_c = [gc_val] * 3
        Yg, Yi, C = local_to_global(mb3, syn, t, g_c)
        print(f"  {gc_val:>10.0e} {Yg*1e3:>13.4f} {sum(Yi)*1e3:>12.4f} {C*1e3:>+9.4f} "
              f"{C/Yg if Yg else 0:>+9.3f}")
    print("  => Y_global grows with g_c; interaction C grows with g_c (independence")
    print("     degrades as coupling rises).")
    print()

    print("-" * 92); print("4. REDUCTION AUDIT (full vs single-compartment, 1 branch, NMDA)"); print("-" * 92)
    print(f"  {'L/lambda':>9} {'Y_full(mV)':>11} {'Y_red(mV)':>10} {'rel_err':>9}")
    for L_um in (100.0, 250.0, 500.0, 1000.0):
        mbr = MultiBranch(m=1, n=20, L_um=L_um)
        g_c = [1e-9]
        yf = simulate_multi(mbr, [(0, mbr.n // 2, NMDA, 0.0)], t, g_c)
        yr = reduction_single_compartment(mbr, [(0, mbr.n // 2, NMDA, 0.0)], t, g_c)
        Yf = somatic_amp(yf, mbr); Yr = float(np.max(yr[1]) - V_REST)
        err = abs(Yf - Yr) / abs(Yf) if Yf else 0.0
        print(f"  {L_um/(p.lam*1e4):>9.2f} {Yf*1e3:>11.4f} {Yr*1e3:>10.4f} {err:>9.3e}")
    print("  => single-compartment reduction accurate for L<<lambda; error grows with")
    print("     electrotonic length (spatial structure matters beyond ~0.5 lambda).")
    print()
    print("=" * 92)
    print("END D14. Local-to-global ~ additive under weak coupling; reduction valid")
    print("only for compact (L<<lambda) branches. No frozen file modified; no bio claim.")


if __name__ == "__main__":
    main()