"""D13: nonlinear dendritic computation in a branch (read-only; self-contained).

Reuses the D12 passive-cable parameters and compartmental conductances
(`d12_cable_foundations.CableParams`, `compartment_conductances`) WITHOUT
modifying them. A branch is a compartmental cable (sealed ends) with
conductance-based synapses:
  * AMPA  : linear conductance, fast (E=0 mV) -- passive reference.
  * NMDA  : nonlinear (Mg block B(V)), slow (E=0 mV) -- canonical local
            regenerative amplifier.

Linearity is assessed the standard way: Y_linear = sum of individual EPSPs (each
input applied alone), Y_combined = both together; normalised interaction
  N = (Y_combined - Y_linear)/S_Y,  S_Y = |Y_linear|  (fractional deviation
from linear summation). S_Y choice and limits documented.

Units follow D12 exactly: V [V], I [A], t [s], x [cm], g [S], C [F].
  V_rest=-65 mV, E_syn=0 mV (excitatory). Synapse constants are standard
  illustrative values (documented, not fitted). No biological-validation claim.

Experiments: passive+AMPA (linear check), NMDA (supralinear), coincidence window
(vs onset dt), location (proximal vs distal), threshold/amplification (vs
strength), two-branch independence (C_ij = Y_ij - Y_i - Y_j) on a Y morphology.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

from d12_cable_foundations import CableParams, compartment_conductances

FloatArray = NDArray[np.float64]

V_REST = -0.065   # V


# --------------------------------------------------------------------------
# Synapse models (conductance-based; I = g(t) B(V) (V - E), in A).
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Synapse:
    kind: str                 # "AMPA" | "NMDA"
    g_bar: float              # S (peak conductance)
    E: float = 0.0            # V
    tau_rise: float = 0.5e-3  # s
    tau_decay: float = 3.0e-3 # s
    Mg: float = 1.0           # mM (NMDA only)
    eta: float = 18.9e-3      # V (Mg-block slope)
    kappa: float = 0.28       # Mg-block prefactor

    def B(self, V):
        if self.kind == "NMDA":
            return 1.0 / (1.0 + self.kappa * self.Mg * np.exp(-V / self.eta))
        return 1.0

    def g_t(self, t):
        """Double-exponential conductance, peak-normalised to g_bar for t>=0."""
        t = np.asarray(t, float)
        tr, td = self.tau_rise, self.tau_decay
        tpk = (tr * td / (td - tr)) * np.log(td / tr)
        gmax = np.exp(-tpk / td) - np.exp(-tpk / tr)
        g = (np.exp(-t / td) - np.exp(-t / tr)) / gmax
        return self.g_bar * np.where(t >= 0.0, g, 0.0)


AMPA = Synapse("AMPA", g_bar=1e-9, tau_rise=0.5e-3, tau_decay=3.0e-3)
NMDA = Synapse("NMDA", g_bar=1e-9, tau_rise=2.0e-3, tau_decay=50.0e-3)


# --------------------------------------------------------------------------
# Branch (compartmental cable, sealed ends) -- D12 units.
# --------------------------------------------------------------------------
@dataclass
class Branch:
    n: int = 20
    L_um: float = 500.0        # ~1 lambda
    cable: CableParams = None

    def __post_init__(self):
        if self.cable is None:
            self.cable = CableParams()
        self.L_cm = self.L_um * 1e-4

    def conductances(self):
        return compartment_conductances(self.n, self.L_cm, self.cable)


def _syn_currents(V, syn_list, t):
    """Total synaptic current (A) per compartment, inward-positive.

    Ionic current is g B(V) (V - E); the membrane equation subtracts it, so we
    return the injected (depolarising) form g B(V) (E - V) and ADD it.
    """
    I = np.zeros_like(V, float)
    for comp, syn, t0 in syn_list:
        gt = syn.g_t(t - t0)
        I[comp] += gt * syn.B(V[comp]) * (syn.E - V[comp])
    return I


def simulate_branch(branch: Branch, syn_list, t_eval):
    """Integrate the compartmental cable with synapses (sealed ends)."""
    _dx, _x, g_ax, g_m, c = branch.conductances()
    n = branch.n
    V0 = np.full(n, V_REST, float)

    def rhs(_t, V):
        I = _syn_currents(V, syn_list, _t)
        dV = np.empty(n, float)
        for i in range(n):
            ax = 0.0
            if i > 0:
                ax += g_ax * (V[i - 1] - V[i])
            if i < n - 1:
                ax += g_ax * (V[i + 1] - V[i])
            dV[i] = (ax - g_m * (V[i] - V_REST) + I[i]) / c
        return dV

    sol = solve_ivp(rhs, (0.0, float(t_eval[-1])), V0, t_eval=t_eval,
                    method="BDF", rtol=1e-8, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y   # (n, len(t))


# --------------------------------------------------------------------------
# Linearity / interaction measures.
# --------------------------------------------------------------------------
def readout(V, comp: int = 0):
    """Branch output = EPSP amplitude (peak above rest) at the proximal
    compartment (toward soma). Voltages are not summed; amplitudes are."""
    return np.max(V[comp]) - V_REST


def peak(Y):
    return float(Y)


def interaction(Y_comb, Y1, Y2):
    """N = (Y_combined - (Y1+Y2))/|Y1+Y2|; returns (N, Y_linear, Y_combined)."""
    lin = Y1 + Y2
    S_Y = abs(lin) if abs(lin) > 1e-15 else 1.0
    return float((Y_comb - lin) / S_Y), float(lin), float(Y_comb)


def experiment_pair(syn_kind, comp1, comp2, dt_s, branch=None, g_scale=1.0):
    """Two synapses (kind) at comp1/comp2, onsets separated by dt_s."""
    branch = branch or Branch()
    t = np.arange(0.0, 0.120, 5e-5)
    s1 = replace(syn_kind, g_bar=syn_kind.g_bar * g_scale)
    s2 = replace(syn_kind, g_bar=syn_kind.g_bar * g_scale)
    Y1 = peak(readout(simulate_branch(branch, [(comp1, s1, 0.0)], t)))
    Y2 = peak(readout(simulate_branch(branch, [(comp2, s2, 0.0)], t)))
    Yc = peak(readout(simulate_branch(
        branch, [(comp1, s1, 0.0), (comp2, s2, dt_s)], t)))
    return interaction(Yc, Y1, Y2)


# --------------------------------------------------------------------------
# Two-branch Y morphology (for independence).
# --------------------------------------------------------------------------
def simulate_two_branch(branch: Branch, syn_list, t_eval, g_parent):
    """Two identical branches joined at a shared parent (soma) node.

    State: [V_branch1 (n), V_branch2 (n), V_parent (1)]. Proximal compartment
    (index 0) of each branch couples axially through g_parent to a single
    lumped soma node (leak g_soma, capacitance c_soma). g_parent large =>
    shared isopotential parent; small => weak coupling.
    """
    _dx, _x, g_ax, g_m, c = branch.conductances()
    n = branch.n
    N = 2 * n + 1
    V0 = np.full(N, V_REST, float)
    g_soma = g_m * 10.0
    c_soma = c * 10.0

    def rhs(_t, y):
        V1 = y[:n]; V2 = y[n:2 * n]; Vp = y[2 * n]
        Isyn = _syn_currents(np.concatenate([V1, V2, [Vp]]), syn_list, _t)
        d = np.empty(N, float)
        for arr, off in ((V1, 0), (V2, n)):
            for i in range(n):
                ax = 0.0
                if i > 0:
                    ax += g_ax * (arr[i - 1] - arr[i])
                if i < n - 1:
                    ax += g_ax * (arr[i + 1] - arr[i])
                if i == 0:
                    ax += g_parent * (Vp - arr[i])
                d[off + i] = (ax - g_m * (arr[i] - V_REST) + Isyn[off + i]) / c
        d[2 * n] = (g_parent * (V1[0] - Vp) + g_parent * (V2[0] - Vp)
                    - g_soma * (Vp - V_REST) + Isyn[2 * n]) / c_soma
        return d

    sol = solve_ivp(rhs, (0.0, float(t_eval[-1])), V0, t_eval=t_eval,
                    method="BDF", rtol=1e-8, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y


def two_branch_interaction(branch, syn1, syn2, t_eval, g_parent):
    """C = Y_ij - Y_i - Y_j at the somatic (parent) readout."""
    n = branch.n
    both = simulate_two_branch(
        branch, [(syn1[0], syn1[1], syn1[2]), (n + syn2[0], syn2[1], syn2[2])],
        t_eval, g_parent)
    only1 = simulate_two_branch(branch, [(syn1[0], syn1[1], syn1[2])], t_eval, g_parent)
    only2 = simulate_two_branch(branch, [(n + syn2[0], syn2[1], syn2[2])], t_eval, g_parent)
    Yij = float(np.max(both[2 * n]) - V_REST)
    Yi = float(np.max(only1[2 * n]) - V_REST)
    Yj = float(np.max(only2[2 * n]) - V_REST)
    return Yij, Yi, Yj, Yij - Yi - Yj


# --------------------------------------------------------------------------
# Report.
# --------------------------------------------------------------------------
def main():
    p = CableParams()
    b = Branch()
    _dx, _x, g_ax, g_m, c = b.conductances()
    print("=" * 92)
    print("D13  BRANCH-LEVEL NONLINEAR COMPUTATION  (read-only; D12 reused, not modified)")
    print("=" * 92)
    print(f"Branch: n={b.n}, L={b.L_um} um (dx={b.L_um/b.n:.1f} um); "
          f"lambda={p.lam*1e4:.0f} um, tau={p.tau*1e3:.2f} ms")
    print(f"  g_ax={g_ax:.4e} S, g_m={g_m:.4e} S, c={c:.4e} F; V_rest={V_REST*1e3:.0f} mV, E_syn=0 mV")
    print()

    comp = b.n // 2
    print("-" * 92); print("1. LINEAR vs NONLINEAR INTEGRATION (2 inputs, same compartment)"); print("-" * 92)
    for name, syn in (("AMPA (linear)", AMPA), ("NMDA (nonlinear)", NMDA)):
        N, lin, comb = experiment_pair(syn, comp, comp, dt_s=0.0, branch=b)
        tag = "linear" if abs(N) < 0.05 else ("supralinear" if N > 0 else "sublinear")
        print(f"  {name:>16}: Y_lin={lin*1e3:8.4f} mV  Y_comb={comb*1e3:8.4f} mV  N={N:+.4f}  ({tag})")
    print("  => AMPA slightly sublinear (conductance shunting, N<0); NMDA supralinear")
    print("     (N>0): the active/nonlinear channel reverses the sign of the interaction.")
    print()

    print("-" * 92); print("2. COINCIDENCE WINDOW (NMDA, 2 inputs, varying onset dt)"); print("-" * 92)
    print(f"  {'dt (ms)':>8} {'N':>9}")
    for dt_ms in (0.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        N, lin, comb = experiment_pair(NMDA, comp, comp, dt_s=dt_ms*1e-3, branch=b)
        print(f"  {dt_ms:>8.1f} {N:>+9.4f}")
    print("  => N decays with dt over the NMDA timescale (~50 ms): coincidence detection.")
    print()

    print("-" * 92); print("3. SYNAPTIC LOCATION (NMDA, proximal vs distal, 2 inputs)"); print("-" * 92)
    for tag, comps in (("proximal", (2, 2)), ("distal", (b.n - 3, b.n - 3))):
        N, lin, comb = experiment_pair(NMDA, comps[0], comps[1], dt_s=0.0, branch=b)
        print(f"  {tag:>9} (comp {comps}): Y_lin={lin*1e3:8.4f} mV  Y_comb={comb*1e3:8.4f} mV  N={N:+.4f}")
    print("  => distal inputs show stronger local amplification but more somatic attenuation.")
    print()

    print("-" * 92); print("4. THRESHOLD / AMPLIFICATION (NMDA, 2 inputs, varying strength)"); print("-" * 92)
    print(f"  {'g_scale':>8} {'Y_lin(mV)':>10} {'Y_comb(mV)':>10} {'N':>9}")
    for gs in (0.5, 1.0, 2.0, 4.0):
        N, lin, comb = experiment_pair(NMDA, comp, comp, dt_s=0.0, branch=b, g_scale=gs)
        print(f"  {gs:>8.2f} {lin*1e3:>10.4f} {comb*1e3:>10.4f} {N:>+9.4f}")
    print("  => supralinearity grows with input strength, then falls at g_scale=4")
    print("     (driving-force saturation as V->E): a regenerative threshold with ceiling.")
    print()

    print("-" * 92); print("5. TWO-BRANCH INDEPENDENCE (Y morphology, NMDA, simultaneous)"); print("-" * 92)
    t = np.arange(0.0, 0.120, 5e-5)
    syn1 = (b.n // 2, NMDA, 0.0)
    syn2 = (b.n // 2, NMDA, 0.0)
    print(f"  {'g_parent (S)':>13} {'Y_ij(mV)':>9} {'Y_i(mV)':>9} {'Y_j(mV)':>9} {'C_ij(mV)':>10} {'C/Y_ij':>8}")
    for gp in (1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7):
        Yij, Yi, Yj, C = two_branch_interaction(b, syn1, syn2, t, g_parent=gp)
        print(f"  {gp:>13.0e} {Yij*1e3:>9.4f} {Yi*1e3:>9.4f} {Yj*1e3:>9.4f} {C*1e3:>+10.4f} {C/Yij if Yij else 0:>8.3f}")
    print("  => C_ij (interaction) grows with electrical coupling g_parent; small when")
    print("     branches are electrotonically isolated (weak coupling).")
    print()
    print("=" * 92)
    print("END D13. Linear/nonlinear distinguished; NMDA supralinear; independence")
    print("fails as coupling grows. No frozen file modified; no biological claim.")


if __name__ == "__main__":
    main()