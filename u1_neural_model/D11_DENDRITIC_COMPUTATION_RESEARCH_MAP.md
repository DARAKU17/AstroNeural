# D11 — Dendritic Computation Research Map

**Status:** research map and mathematical foundations. **No dendritic model is
implemented here.** The U(1) implementation is a reduced, effectively
single-compartment model; this document records what that cannot represent and
what new mathematics a future dendritic framework would require. It does not
claim biological validity, does not invent citations, and keeps **synaptic** and
**intrinsic** plasticity as distinct research dimensions.

Companion to `D11_LOW_CURRENT_BOUNDARY.md`. The U(1) model is treated as frozen
evidence; nothing here modifies it.

---

## 0. Why this boundary exists

The U(1) state is \((r,\phi)\) with \(V=V_{\mathrm{mid}}+r\cos\phi\) — a **single**
voltage trace with no spatial coordinate. Its radial flow is a 1-D bistable ODE
(D11 §2) and its phase is a 1-D rotational flow. There is **no axial current, no
membrane being a function of position, and no branch structure**. AstroNeural's
broader ambition — understanding how biological neurons *compute*, not merely
reproducing somatic voltage — therefore requires a spatially distributed
framework that the present model cannot supply. This map identifies what that
framework must contain.

---

## 1. Biological phenomena requiring spatially distributed representations

| phenomenon | why a single compartment fails |
|---|---|
| **Dendritic cable filtering** | voltage attenuation with electrotonic distance requires a spatial coordinate x; a point model has no x. |
| **Active dendritic spikes** (Na⁺, Ca²⁺, NMDA) | local regenerative events depend on local channel density and local voltage — a spatial field, not one scalar V. |
| **Branch-specific computation** | different branches integrate independently then combine; requires ≥2 coupled spatial domains. |
| **Synaptic integration** | location-dependent summation (proximal vs distal) needs x. |
| **Dendritic–somatic interaction** | forward (dendrite→soma) and back-propagating (soma→dendrite) coupling needs ≥2 compartments. |
| **Plasticity localisation** | synaptic plasticity is synapse-specific and often branch/cluster-specific; intrinsic plasticity is cell-wide — both need structure the point model lacks. |

---

## 2. Existing mathematical frameworks, equations, assumptions

### 2.1 Passive cable equation (linear, 1-D)

For membrane potential \(V(x,t)\) on a cylinder of electrotonic coordinate \(x\):
\[
c_m \frac{\partial V}{\partial t}
= \frac{1}{r_i}\frac{\partial^2 V}{\partial x^2}
- g_L\,(V-E_L) + i_{\mathrm{syn}}(x,t) + i_{\mathrm{active}}(x,t).
\]
* **Assumptions:** constant \(c_m, r_i, g_L\); passive membrane; continuum limit of
  compartments; sealed/killed/voltage-clamp boundary conditions at the ends.
* **Key derived quantities:** electrotonic length constant
  \(\lambda=\sqrt{(1/r_i)/g_L}\); attenuation \(V(x)=V_0 e^{-x/\lambda}\) (steady,
  semi-infinite); Rall's \(\lambda\) and the \(3/2\) power law for branch
  impedance matching.
* **Limitations:** linear — cannot produce spikes; constant parameters — ignores
  channel kinetics; 1-D — ignores taper and 3-D geometry (cylinder/cone
  approximations needed).

### 2.2 Compartmental approximation (discrete cable)

Divide the neuron into \(N\) compartments \(V_i(t)\):
\[
C_i \dot V_i = \sum_{j\in \mathcal N(i)} g_{ij}(V_j-V_i) - I_i^{\mathrm{ion}}(V_i,\mathbf w_i) + I_i^{\mathrm{ext}}(t).
\]
* **Assumptions:** isopotential within each compartment; axial conductance
  \(g_{ij}\) from geometry; lumped ionic current per compartment.
* **Limitations:** discretisation error; \(N\) and geometry are modelling choices;
  channel densities per compartment are many parameters (identifiability burden).

### 2.3 Active dendritic channels (Hodgkin–Huxley-type, per compartment)

\[
I_i^{\mathrm{ion}} = \sum_k \bar g_{k,i}\, m_k^{p_k} h_k^{q_k}(V_i-E_k),\qquad
\dot m_k=\alpha_k(V_i)(1-m_k)-\beta_k(V_i)m_k,\ \dot h_k=\dots
\]
* **NMDA spike:** a slow, voltage-dependent conductance with Mg²⁺ block —
  \(I_{\mathrm{NMDA}}=\bar g\, m_\infty(V)\, B(V)\,(V-E)\), \(B(V)=1/(1+[Mg]e^{-V/\eta})\).
* **Ca²⁺ / Na⁺ spikes:** fast regenerative currents with inactivation.
* **Assumptions:** HH gating; local channel homogeneity within a compartment;
  temperature/Q₁₀ factors.
* **Limitations:** many channels × many compartments ⇒ high-dimensional,
  stiff, and **weakly identifiable** from somatic voltage alone (D5.1
  ill-conditioning is the reduced analogue of this).

### 2.4 Synaptic input

\[
i_{\mathrm{syn}}(x,t)=\sum_s \bar g_s\, s_s(t)\,(V-E_s),\qquad
\dot s_s = \alpha_s[T](1-s_s)-\beta_s s_s,
\]
with conductance-based (not current-based) synapses, nonlinear reversal
potentials, and **location** \(x_s\).
* **Assumptions:** conductance-based; linear driving force; separable kinetics.
* **Limitations:** ignores shunting nonlinearity details, stochastic vesicle
  release, and receptor saturation unless added explicitly.

### 2.5 Reduced/phase models (where U(1) sits)

Phase–amplitude reductions (Stuart–Landau / polar forms like U(1)) collapse a
high-dimensional oscillator to \((r,\phi)\). They are **spatially lumped**:
* **Assumptions:** a single oscillatory mode; weak forcing; separation of
  timescales.
* **Limitations (the D11 boundary):** no x, no branches, no local spikes; cannot
  represent cable filtering or branch-specific computation. U(1) is exactly such
  a reduction and inherits these limits.

---

## 3. What a single-compartment U(1) model cannot explain

1. **Electrotonic attenuation** — no spatial decay; a distal synapse and a
   proximal one with identical conductance produce identical somatic effect.
2. **Local dendritic spikes (NMDA/Ca/Na)** — no local regenerative field; only a
   single global oscillation.
3. **Branch independence / clustering** — no inter-branch coupling operator.
4. **Back-propagating action potentials** — no soma→dendrite direction.
5. **Location-dependent plasticity** — no synapse identity or position.
6. **Onset bifurcation** — D11 §2: the radial flow is bistable with no onset
   bifurcation, so even the somatic rest→firing transition is not predicted.

---

## 4. Can any aspect be represented with complex / reduced variables?

* The U(1) complex variable \(z=re^{i\phi}\) already encodes amplitude+phase of
  **one** oscillatory mode. A **finite set of coupled complex amplitudes**
  \(z_1,\dots,z_M\) (one per branch/segment) is the natural reduced extension:
  \(\dot z_m = F_m(z_m;\mu) + \sum_n K_{mn}(z_n-z_m)\).
  * This can represent **branch coupling** and **amplitude/phase competition**
    (winner–take-all between branches) with few variables.
  * It **cannot** represent a continuous electrotonic profile (needs a field, i.e.
    infinitely many modes) or local channel kinetics (needs extra gating
    variables per segment).
* **Verdict:** coupled complex amplitudes are a legitimate *candidate* reduced
  representation for **branch-level** computation, but not a substitute for a
  cable/PDE model when the phenomenon is genuinely spatial.

---

## 5. Additional state variables / coordinates / operators a future model needs

| need | mathematical object |
|---|---|
| space | coordinate \(x\in[0,L]\) (or a tree graph of segments) |
| continuous profile | field \(V(x,t)\) ⇒ PDE (cable) or many compartments |
| axial coupling | \(\partial_x^2\) operator / graph Laplacian \(g_{ij}\) |
| active channels | gating variables \(m,h\) per compartment (extra ODEs) |
| synaptic state | \(s_s(t)\) per synapse + position \(x_s\) |
| plasticity (synaptic) | weight dynamics \(\dot w_s=F(w_s,\text{local }V,\text{Ca})\) |
| plasticity (intrinsic) | slow excitability variables \(\dot\theta=g(\bar V,\text{Ca})\) (cell-wide) |
| branch computation | coupling operator \(K_{mn}\) between segment amplitudes |
| numerics | stiff solvers, spatial discretisation, branch-order reduction |

---

## 6. Candidate future architectures (research candidates, not decisions)

1. **Multi-compartment (Rall) model** — a few coupled isopotential segments; the
   minimal spatial extension; keeps ODE structure.
2. **Continuous cable (PDE) model** — \(V(x,t)\) with active terms; most faithful
   for electrotonic/propagation questions; stiff, needs method-of-lines.
3. **Coupled nonlinear dynamical systems** — per-branch limit-cycle/phase models
   with coupling (the coupled-complex-amplitude idea, §4).
4. **Hybrid** — reduced (U(1)-like) soma + compartmental dendrite; couples a
   low-dimensional spike generator to a spatial input integrator.
5. **Dendritic computation layer + somatic spike generator** — an explicit
   input-integration layer feeding the somatic oscillator; modular and testable.

Each must be chosen against a **precise, independently testable objective**
(e.g. "reproduce measured distal→somatic attenuation", "reproduce NMDA-spike
threshold vs distance") — not adopted for biological appearance.

---

## 7. Mathematical foundations to develop first

1. **Well-posedness** of the cable PDE with active (nonlinear) terms and realistic
   boundary conditions; existence/uniqueness/stability of the rest state.
2. **Reduction theory**: conditions under which a compartmental/PDE model collapses
   to coupled low-dimensional amplitudes (centre-manifold / averaging), and the
   error of that reduction.
3. **Identifiability** of per-compartment channel densities from somatic data
   (the high-dimensional D5.1 problem); which combinations are recoverable.
4. **Bifurcation structure** of the spatial model (onset of firing, propagation
   failure, dendritic spike thresholds) — the spatial analogue of the missing
   onset bifurcation in D11 §2.
5. **Numerical analysis**: stiff spatial discretisation, branch-order reduction,
   and convergence certification.
6. **Plasticity coupling**: separation of timescales between fast membrane
   dynamics and slow synaptic/intrinsic plasticity; stability of the coupled
   fast–slow system.

---

## 8. Plasticity: two distinct research dimensions (kept separate)

| dimension | object | locus | mathematical form | relation to dendrites |
|---|---|---|---|---|
| **Synaptic plasticity** | change in synaptic efficacy \(w_s\) | individual synapse (often branch/cluster-specific) | \(\dot w_s=F(w_s, V(x_s), [\mathrm{Ca}]_s, \text{spike timing})\) (e.g. STDP, BCM, calcium-based) | needs synapse position \(x_s\) and local voltage/Ca — inherently spatial |
| **Intrinsic plasticity** | change in excitability / membrane properties \(\theta\) | whole cell (or large region) | \(\dot\theta=g(\bar V, \langle[\mathrm{Ca}]\rangle, \text{activity})\) | cell-wide; may be modulated by local dendritic activity but is not synapse-specific |

**Do not conflate them.** A future dendritic framework must carry **both** a
synaptic weight field \(w(x)\) and (slow) intrinsic variables \(\theta\), with
**local** dendritic activity (Ca²⁺, local spikes) driving synaptic change and a
**global/regional** activity signal driving intrinsic change. The present U(1)
model has **neither** — it has no synapse, no position, and no slow plasticity
variable — so it cannot represent either form without a structural extension.

---

## 9. Proposed research questions and evidence gaps

1. What is the **minimal** spatial model (fewest compartments/modes) that
   reproduces measured electrotonic attenuation and branch-specific summation?
   *(gap: no spatial data in the present model.)*
2. Under what conditions does a compartmental model **reduce** to coupled
   complex amplitudes without qualitative loss? *(gap: reduction error bounds.)*
3. Which **combinations** of dendritic channel densities are identifiable from
   somatic recordings? *(gap: identifiability analysis.)*
4. Does the spatial model exhibit a **firing-onset bifurcation** absent from the
   U(1) radial flow (D11 §2)? *(gap: bifurcation analysis of the spatial model.)*
5. How do **synaptic** and **intrinsic** plasticity interact through local
   dendritic activity on separated timescales? *(gap: fast–slow coupled
   dynamics.)*
6. What **experiments** would independently constrain a dendritic layer (e.g.
   distance-dependent attenuation, NMDA-spike threshold vs path length)? *(gap:
   no such data are used here.)*

---

## 10. Explicit relationship to the present U(1) results

* U(1) is a **spatially lumped** phase–amplitude reduction (§2.5); it sits at the
  far-reduced end of the architecture spectrum (§6, option 3/5 reduced soma).
* Its D11 low-current limitation (bistable radial, no onset bifurcation) is the
  **temporal** analogue of the **spatial** limitations above: in both cases the
  reduced model lacks the structure (a bifurcation; a spatial field) needed for
  the phenomenon.
* A future dendritic layer would be a **hybrid** (§6, options 4–5): a spatial
  input/integration layer coupled to a somatic spike generator, with U(1)-like
  reductions retained only where a single oscillatory mode suffices.
* **No dendritic variable is introduced into U(1) here** — doing so without a
  precise, testable objective would be cosmetic, not explanatory.

---

## 11. Summary

The U(1) model cannot represent dendritic cable filtering, active local spikes,
branch-specific computation, back-propagation, location-dependent plasticity, or
even the somatic onset bifurcation. A future framework requires a **spatial
coordinate**, **axial coupling**, **per-compartment gating**, **synaptic state
with position**, and **separated synaptic vs intrinsic plasticity** — built on
well-posedness, reduction, identifiability, bifurcation, and numerical-analysis
foundations. Coupled complex amplitudes are a legitimate reduced candidate for
**branch-level** computation but not a substitute for a cable model. These are
research candidates and open questions, not design decisions, and no biological
validity is claimed.