# D12 — Mathematical Gap Register

Evidence-backed unresolved mathematical questions in dendritic computation, with
the existing explanation, the specific limitation, evidence the limitation is
real, significance, and whether it is a genuine research question or an
implementation limitation. The relationship to AstroNeural's U(1) framework is
made explicit. **No novelty is manufactured; no U(1) file is modified.**

---

## G1. Reduction of spatially distributed nonlinear dendrites
- **Existing:** passive cable is exactly reducible (A1–A4); linear compartmental
  reduction converges (D12 §4).
- **Limitation:** no general, error-bounded reduction of the **nonlinear active**
  cable (B2) to a few variables that preserves regenerative thresholds and
  branch interactions.
- **Evidence:** active cable has no closed-form solution; compartmental
  convergence is O(Δx²) only in the linear/smooth case; near a regenerative
  hotspot the solution is steep and reduction error is uncontrolled.
- **Significance:** without it, large morphological models are computationally
  heavy and not analytically tractable.
- **Verdict:** **genuine research question** (reduction theory for nonlinear
  reaction–diffusion on trees).

## G2. When is a branch an independent computational unit?
- **Existing:** empirical two-layer/subunit models (E1) reproduce supralinear
  branch summation.
- **Limitation:** no mathematical criterion for when inter-branch coupling is
  negligible (electrotonic isolation) vs essential.
- **Evidence:** coupling depends on branch-point impedance and \(\lambda\); for
  thick/proximal branches coupling is strong (not independent).
- **Significance:** determines whether a branch can be modelled in isolation.
- **Verdict:** **genuine** (needs a coupling/electrotonic criterion).

## G3. Branch–branch interaction representation
- **Existing:** full compartmental (A2) represents it exactly (given morphology).
- **Limitation:** no reduced operator \(K_{mn}\) between branch amplitudes with
  error bounds; the form of \(K\) (linear/ diffusive vs nonlinear) is open.
- **Evidence:** branch coupling is passive (linear) at subthreshold but becomes
  nonlinear when a branch spikes.
- **Significance:** needed for reduced multi-branch models.
- **Verdict:** **genuine** (reduced coupling operator).

## G4. Passive→regenerative transition
- **Existing:** HH/B1 gives threshold via saddle-node on the branch.
- **Limitation:** no closed-form criterion in terms of morphology + channel
  distribution for when a branch transitions from passive to regenerative.
- **Evidence:** depends on \(\bar g_k(x)\), \(\lambda\), and input geometry;
  D11 §2 shows the **temporal** analogue (U(1) radial has no onset bifurcation).
- **Significance:** predicts where/when dendritic spikes initiate.
- **Verdict:** **genuine** (bifurcation analysis of the spatial model).

## G5. Local nonlinearity → global somatic dynamics
- **Existing:** compartmental (A2) propagates local events to soma.
- **Limitation:** no reduced map from local branch spikes to somatic output that
  preserves timing/rate.
- **Evidence:** distal spikes are attenuated/filtered (A4) and can fail to reach
  soma; the map is nonlinear and history-dependent.
- **Significance:** links dendritic computation to somatic firing.
- **Verdict:** **genuine** (input–output reduction).

## G6. Geometry + conductance distribution in reduced models
- **Existing:** \(\lambda(x),\tau(x)\) for varying parameters (position-dependent).
- **Limitation:** no systematic incorporation of taper/branching/nonuniform
  \(\bar g_k(x)\) into low-dimensional models.
- **Evidence:** \(\lambda\propto\sqrt a\); tapering changes \(\lambda(x)\); no
  general reduction.
- **Significance:** realistic neurons are not uniform cylinders.
- **Verdict:** **genuine** (geometry-aware reduction).

## G7. Synaptic vs intrinsic plasticity as distinct coupled processes
- **Existing:** F1/F2 (synaptic) and G1 (intrinsic) separately; H (coupled) proposed.
- **Limitation:** no well-identified coupled multiscale model with separated
  timescales and distinct loci; parameter confounding is severe.
- **Evidence:** D5.1 ill-conditioning is the reduced analogue; here the
  high-dimensional channel/weight space is worse.
- **Significance:** plasticity is central to computation/learning.
- **Verdict:** **genuine** (coupled fast–slow identification).

## G8. Information lost in somatic reduction
- **Existing:** U(1)/phase reductions collapse to \((r,\phi)\).
- **Limitation:** a single somatic state cannot encode branch-specific input
  patterns that produce the **same** somatic trace (non-injective map).
- **Evidence:** two different dendritic input patterns can yield identical
  somatic \(V(t)\) (degenerate inverse); D5.1 waveform ill-conditioning.
- **Significance:** somatic recording alone underdetermines dendritic state.
- **Verdict:** **genuine** (observability/inverse problem).

---

## Relationship to AstroNeural's U(1) framework

**What U(1) represents (D1–D11, frozen):** a spatially lumped phase–amplitude
oscillator \((r,\phi)\), \(V=V_{\mathrm{mid}}+r\cos\phi\), with a bistable radial
flow (D11) and a rotational phase. It reproduces somatic firing-domain timing
after HH calibration (H7, D9–D10) and is bit-for-bit radially invariant.

**What it does not represent:** any spatial coordinate \(x\); electrotonic
attenuation; active local channels; NMDA/Ca/Na spikes; branch structure;
synapses; synaptic or intrinsic plasticity; the somatic **onset bifurcation**
(D11 §2: radial has no rest→firing bifurcation).

**Which dendritic phenomena cannot be recovered from its state variables:** all
of §1–§4 in the foundations doc — they require \(x\), local gating, and synapses,
none of which exist in \((r,\phi)\).

**Could complex-valued variables represent reduced dendritic states?** A **finite
set** of coupled complex amplitudes \(z_m=r_m e^{i\phi_m}\) (one per branch) is a
legitimate **candidate** reduced representation for **branch-level** computation
(coupled Stuart–Landau / phase models), capturing amplitude/phase competition and
winner–take-all between branches. It **cannot** represent a continuous
electrotonic profile (needs a field / infinitely many modes) or local channel
kinetics (needs extra gating variables). Complex/polar form alone is **not**
biologically meaningful — a connection must be justified by the reduction
mathematics (G1–G3) and the biology, not by the algebra.

**Additional variables a future reduction would require:** a spatial coordinate
(or branch graph), axial coupling \(g_{ij}\)/graph Laplacian, per-compartment
gating \(\mathbf q\), synaptic state \(s_s\) with position \(x_s\), synaptic
weights \(w_s\), and slow intrinsic variables \(\theta\) — with **separated**
synaptic vs intrinsic plasticity (G7).

**Mathematical properties to preserve in any future reduction:** (i) the
passive/active **bifurcation structure** (threshold, onset) that U(1) currently
lacks (G4); (ii) **electrotonic attenuation/filtering** (A4) for location
dependence; (iii) **branch nonlinearity** (supralinear subunits, E1); (iv)
**observability limits** (G8) — a reduction must declare what it cannot recover.

**Non-integration:** U(1) is **not modified** in D12. A future dendritic layer
would be a **hybrid** (spatial input/integration layer + somatic generator), with
U(1)-like reductions retained only where a single oscillatory mode suffices. The
present evidence does not establish a sufficiently precise, independently
testable objective to implement one — so none is implemented.

---

## Summary
Eight genuine mathematical gaps (G1–G8), each evidence-backed, spanning reduction
of nonlinear spatial dynamics, branch independence/coupling, the
passive→regenerative transition, local→global mapping, geometry-aware reduction,
coupled plasticity, and somatic observability. U(1) sits at the maximally reduced
end and cannot address any of them without new spatial/coupling/conductance
mathematics; complex amplitudes are a candidate for branch-level reduction only.
No dendritic model is built; no U(1) file is changed.