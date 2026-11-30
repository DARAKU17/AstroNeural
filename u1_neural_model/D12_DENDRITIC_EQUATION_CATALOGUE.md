# D12 — Dendritic Equation Catalogue

Structured identity cards for the mathematical foundations of dendritic
computation. Each card records: name, phenomenon, expression, derivation/source,
variables+units, assumptions, boundary conditions, timescale, capabilities,
limitations, relations, and status (established / approximation / proposed).
Equations from **different modelling assumptions are not interchangeable** and
are tagged as such. No citations are invented; classic sources are named
generally. No biological validation is claimed.

---

## A. Passive cable dynamics

### A1. Cable equation (passive, linear)
- **Phenomenon:** electrotonic spread of subthreshold voltage.
- **Expression:** \(c_m\,\partial_t V = r_i^{-1}\partial_x^2 V - V/r_m + i_{\mathrm{ext}}\).
- **Derivation/source:** derived in `D12_CABLE_FOUNDATIONS.md` §1 from
  Kirchhoff + Ohm; classical (Rall; Jack–Noble–Tsien; Koch).
- **Variables/units:** \(V\) [V], \(x\) [cm], \(t\) [s], \(c_m\) [F/cm],
  \(r_i\) [Ω/cm], \(r_m\) [Ω·cm], \(i_{\mathrm{ext}}\) [A/cm].
- **Assumptions:** isopotential extracellular; constant \(a,r_m,c_m\); passive
  (linear) membrane; continuum.
- **BCs:** sealed (Neumann \(\partial_x V=0\)), killed (Dirichlet \(V=0\)), or
  lumped soma at the boundary.
- **Timescale:** \(\tau_m=r_m c_m\).
- **Capabilities:** exact attenuation/length constant; low-pass filtering.
- **Limitations:** linear (no spikes); constant parameters; 1-D.
- **Relations:** discretises to A2; adds \(I_{\mathrm{ion}}\) → B1.
- **Status:** established.

### A2. Compartmental current balance
- **Phenomenon:** discrete cable / multi-compartment neuron.
- **Expression:** \(C_i\dot V_i=\sum_j g_{ij}(V_j-V_i)-I_{\mathrm{ion},i}+I_{\mathrm{syn},i}+I_{\mathrm{ext},i}\).
- **Derivation/source:** finite-difference of A1; `d12_cable_foundations.py`.
- **Variables/units:** \(C_i\) [F], \(g_{ij}\) [S], \(V_i\) [V], \(I\) [A].
- **Assumptions:** isopotential per compartment; lumped axial \(g_{ij}\).
- **BCs:** sealed ends (no \(g\) beyond ends); branch-point conservation.
- **Timescale:** per-compartment \(C_i/\sum g\).
- **Capabilities:** arbitrary morphology; nonlinear \(I_{\mathrm{ion}}\) allowed.
- **Limitations:** discretisation error O(Δx²) smooth / O(Δx) near point sources;
  many parameters.
- **Relations:** limit of A1 as \(N\to\infty\).
- **Status:** approximation (convergent).

### A3. Length constant / time constant
- **Phenomenon:** passive decay scales.
- **Expression:** \(\lambda=\sqrt{r_m/r_i}\), \(\tau_m=r_m c_m\).
- **Source:** A1 steady/uniform limits (derived).
- **Variables/units:** \(\lambda\) [cm], \(\tau_m\) [s].
- **Assumptions:** passive, constant parameters.
- **Capabilities:** sets attenuation and charging scales.
- **Limitations:** position-dependent if parameters vary.
- **Status:** established (derived).

### A4. Complex space constant (AC)
- **Phenomenon:** frequency-dependent passive propagation.
- **Expression:** \(\lambda_\omega=\lambda/\sqrt{1+i\omega\tau_m}\).
- **Source:** sinusoidal steady state of A1 (derived).
- **Assumptions:** linear, passive.
- **Capabilities:** low-pass attenuation \(\exp(-L\Re(1/\lambda_\omega))\).
- **Limitations:** linear only.
- **Status:** established (derived).

---

## B. Active membrane dynamics

### B1. HH conductance current
- **Phenomenon:** voltage-gated regenerative membrane current.
- **Expression:** \(I_{\mathrm{ion}}=\sum_k \bar g_k m_k^{p_k}h_k^{q_k}(V-E_k)\),
  \(\dot m_k=\alpha_k(V)(1-m_k)-\beta_k(V)m_k\).
- **Source:** Hodgkin–Huxley 1952; standard.
- **Variables/units:** \(\bar g_k\) [S/cm or S], \(E_k\) [V], gates dimensionless.
- **Assumptions:** independent gates; voltage-clamp-derived rates; temperature
  fixed (Q₁₀ absorbed).
- **BCs:** n/a (membrane).
- **Timescale:** gate \(\tau\) (0.1–10 ms).
- **Capabilities:** spikes, threshold, refractoriness.
- **Limitations:** many parameters; per-compartment \(\bar g_k(x)\) unidentifiable
  from soma alone.
- **Relations:** inserted into A1/A2 as \(I_{\mathrm{ion}}\).
- **Status:** established.

### B2. Active cable equation
- **Phenomenon:** propagation with regeneration.
- **Expression:** \(c_m\partial_t V=r_i^{-1}\partial_x^2 V-I_{\mathrm{ion}}(V,\mathbf q)+i_{\mathrm{ext}}\).
- **Source:** A1 + B1.
- **Assumptions:** as A1 + B1.
- **Capabilities:** dendritic spikes, propagation, amplification.
- **Limitations:** nonlinear (numerical only); stiff.
- **Status:** established (combination).

---

## C. Dendritic spike mechanisms (distinct; not interchangeable)

### C1. NMDA conductance
- **Phenomenon:** ligand- + voltage-dependent (Mg²⁺ block) nonlinear synaptic
  current; local regenerative NMDA spike.
- **Expression:** \(I_{\mathrm{NMDA}}=g_{\mathrm{NMDA}} s(t) B(V)(V-E_{\mathrm{NMDA}})\),
  \(B(V)=1/(1+[Mg]e^{-V/\eta}/\kappa)\).
- **Source:** Jahr & Stevens 1990; Nowak et al. 1984; Koch 1999. **\(B(V)\) algebra
  is source-dependent** (different \(\eta,\kappa\)); recorded, not reconciled.
- **Variables/units:** \(g_{\mathrm{NMDA}}\) [S], \(s\in[0,1]\), \(B\in(0,1]\),
  \(E_{\mathrm{NMDA}}\approx0\) V, \([Mg]\) [mM].
- **Assumptions:** single glutamate-binding variable; instantaneous or slow \(s\);
  local isopotential.
- **Timescale:** \(\tau_{\mathrm{NMDA}}\sim50\)–150 ms (slow).
- **Capabilities:** supralinear coincidence detection; NMDA spikes.
- **Limitations:** \(B(V)\) convention varies; Ca²⁺ dynamics not explicit.
- **Status:** established form, source-dependent constants.

### C2. Na⁺ dendritic spike
- **Phenomenon:** fast regenerative Na⁺ spike.
- **Expression:** B1 with Na⁺ (\(m^3h\), \(E_{\mathrm{Na}}\)).
- **Timescale:** ~1 ms; **brief, all-or-none**.
- **Capabilities:** fast forward propagation.
- **Limitations:** inactivating; brief.
- **Status:** established.

### C3. Ca²⁺ dendritic spike / plateau
- **Phenomenon:** slow regenerative Ca²⁺ plateau.
- **Expression:** B1 with Ca²⁺ (HVA \(m^2h\) / LVA \(m^3h\), \(E_{\mathrm{Ca}}\)).
- **Timescale:** ~10–100 ms; **sustained plateau**.
- **Capabilities:** burst/plateau, long coincidence window.
- **Limitations:** slower; distinct from Na⁺ (not interchangeable).
- **Status:** established.

---

## D. Synaptic input dynamics

### D1. Conductance-based synapse
- **Phenomenon:** synaptic current.
- **Expression:** \(I_{\mathrm{syn}}=g_{\mathrm{syn}}(t)(V-E_{\mathrm{syn}})\),
  \(\dot g_{\mathrm{syn}}=-g_{\mathrm{syn}}/\tau_{\mathrm{syn}}+\sum_s\bar g\delta(t-t_s)\).
- **Source:** Destexhe; Koch.
- **Variables/units:** \(g_{\mathrm{syn}}\) [S], \(E_{\mathrm{syn}}\) [V],
  \(\tau_{\mathrm{syn}}\) [s].
- **Assumptions:** linear driving force; exponential conductance; separable.
- **Timescale:** AMPA 2–5 ms, GABA_A 5–10 ms, NMDA 50–150 ms.
- **Capabilities:** location-dependent, conductance-based (shunting) input.
- **Limitations:** ignores saturation/stochastic release unless added.
- **Status:** established (exponential); alpha/biexponential are variants.

---

## E. Nonlinear dendritic integration

### E1. Two-layer / subunit model
- **Phenomenon:** branch as nonlinear subunit feeding a somatic nonlinearity.
- **Expression:** somatic \(y=f(\sum_m w_m\,\sigma(u_m))\), subunit
  \(\sigma\) sigmoidal/NMDA-like.
- **Source:** Poirazi & Mel; Häusser & Mel.
- **Assumptions:** quasi-static subunits; lumped branch.
- **Capabilities:** supralinear branch summation; coincidence detection.
- **Limitations:** phenomenological; not mechanistic channels.
- **Status:** proposed/reduced (model-specific).

### E2. Reduced branch normal form
- **Phenomenon:** regenerative branch with few variables.
- **Expression:** \(\dot u=f(u)+I\), \(f\) nonlinear (e.g. cubic).
- **Source:** normal-form theory (Stuart–Landau / pitchfork).
- **Capabilities:** threshold, bistability, saturation.
- **Limitations:** qualitative, not conductance-explicit.
- **Status:** proposed/reduced.

---

## F. Synaptic plasticity (efficacy \(w_s\))

### F1. Calcium-based (BCM-like)
- **Phenomenon:** LTP/LTD via local Ca²⁺ threshold.
- **Expression:** \(\dot w_s=\phi([\mathrm{Ca}]_s)\), \(\phi<0\) below \(\theta\),
  \(\phi>0\) above.
- **Source:** BCM; Graupner & Brunel; Lisman.
- **Variables/units:** \(w_s\) [dimensionless], \([\mathrm{Ca}]_s\) [µM].
- **Timescale:** seconds–hours.
- **Locus:** individual synapse.
- **Status:** established rate model.

### F2. STDP
- **Phenomenon:** spike-timing-dependent weight change.
- **Expression:** \(\Delta w_s=A_+e^{-\Delta t/\tau_+}\) (\(\Delta t>0\)),
  \(-A_-e^{\Delta t/\tau_-}\) (\(\Delta t<0\)).
- **Source:** Bi & Poo; Song–Miller–Abbott.
- **Variables:** pre/post traces, \(w_s\).
- **Timescale:** ms (pairing), seconds–hours (accumulation).
- **Locus:** synapse.
- **Status:** established rate model.

---

## G. Intrinsic plasticity (excitability \(\theta\))

### G1. Activity-dependent excitability
- **Phenomenon:** slow change of channel density/gating.
- **Expression:** \(\dot\theta=g_\theta(\theta,\bar V,\langle[\mathrm{Ca}]\rangle)\).
- **Source:** Turrigiano; Desai; Zhang & Linden.
- **Variables/units:** \(\theta\) = \(\{\bar g_k,\text{half-acts}\}\).
- **Timescale:** minutes–days.
- **Locus:** cell-wide / regional (NOT synapse-specific).
- **Status:** established phenomenon; rate form model-specific.

---

## H. Coupled multiscale (synaptic + intrinsic)
- **Phenomenon:** local dendritic activity driving both plasticity forms.
- **Expression:** \(\dot w_s=f_w(w_s,[\mathrm{Ca}]_s)\),
  \(\dot\theta=g_\theta(\theta,\langle[\mathrm{Ca}]\rangle)\),
  \(\dot{[\mathrm{Ca}]}=h([\mathrm{Ca}],V,\text{input})\).
- **Assumptions:** separated timescales; local Ca as shared driver.
- **Capabilities:** coupled but distinct plasticity.
- **Limitations:** weakly identifiable; model-specific.
- **Status:** proposed.

---

## Non-interchangeability notes
- A1 (passive) vs B1/B2 (active): linear vs nonlinear — not interchangeable.
- C1/C2/C3: different receptors/kinetics/timescales — not interchangeable.
- D1 variants (AMPA/NMDA/GABA): different \(E,\tau,\) nonlinearity.
- F1/F2 vs G1: different loci (synapse vs cell) and timescales — **never merge**.