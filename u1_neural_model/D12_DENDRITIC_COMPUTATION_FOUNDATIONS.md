# D12 — Dendritic Computation: Mathematical Foundations

**Status:** mathematical foundations and verified-equation review. **No dendritic
model is implemented and nothing is integrated into U(1).** Equations are
presented with their standard sources named generally; assumptions and
limitations are kept explicit. No biological validation is claimed; no citations
are invented. Where formulations differ, the difference is recorded, not silently
reconciled.

Companion to `D12_CABLE_FOUNDATIONS.md` and `D12_DENDRITIC_EQUATION_CATALOGUE.md`.

---

## 1. Active dendritic dynamics

Passive cable theory (§ D12_CABLE_FOUNDATIONS) is linear and cannot produce
regenerative events. Voltage-gated channels add a **nonlinear** membrane current
per unit length \(i_{\mathrm{ion}}(V,\mathbf q)\), with gating variables
\(\mathbf q\) obeying first-order kinetics. The active cable equation is
\[
c_m\frac{\partial V}{\partial t}
=\frac{1}{r_i}\frac{\partial^2 V}{\partial x^2}
-i_{\mathrm{ion}}(V,\mathbf q,x,t)+i_{\mathrm{ext}}.
\]

### 1.1 Hodgkin–Huxley conductance form
\[
i_{\mathrm{ion}}=\sum_k \bar g_k\, m_k^{p_k} h_k^{q_k}\,(V-E_k),\qquad
\dot m_k=\alpha_k(V)(1-m_k)-\beta_k(V)m_k,\quad \dot h_k=\dots
\]
(Hodgkin–Huxley 1952; standard textbooks.) Each channel \(k\) has a maximal
conductance density \(\bar g_k\) (possibly position-dependent \(\bar g_k(x)\)),
reversal \(E_k\), and activation/inactivation gates.

### 1.2 Channel classes relevant to dendrites
* **Na⁺ (fast, activating+inactivating):** \(\bar g_{\mathrm{Na}} m^3 h\),
  \(E_{\mathrm{Na}}\approx+50\) mV; fast activation (\(\tau_m\sim0.1\) ms),
  slower inactivation; supports fast regenerative spikes.
* **K⁺ (delayed rectifier / A-type):** \(\bar g_{\mathrm K} n^4\) (delayed
  rectifier) or \(\bar g_{\mathrm A} a^3 b\) (A-type, transient); \(E_{\mathrm K}
  \approx-77\) mV; repolarising, spike-frequency adaptation, transient damping.
* **Ca²⁺ (high-voltage-activated, low-voltage-activated T-type):** \(\bar g_{\mathrm{Ca}}
  m^2 h\) (HVA) or \(m^3 h\) (LVA); \(E_{\mathrm{Ca}}\approx+120\) mV; slower
  kinetics; supports **dendritic Ca²⁺ spikes** and plateau potentials.
* **NMDA:** voltage- and ligand-gated (see §2.1); slow, nonlinear.

### 1.3 Spatial distributions
Channel densities \(\bar g_k(x)\) are generally **nonuniform** (e.g. increasing
Na⁺/Ca²⁺ with distance in some pyramidal dendrites). This breaks the
constant-parameter cable and can create **hot spots** where regenerative events
initiate. The distribution is a modelling choice constrained by (sparse)
experimental data — an identifiability burden.

### 1.4 Passive vs active vs regenerative vs propagating
| regime | condition | behaviour |
|---|---|---|
| passive | \(i_{\mathrm{ion}}\approx V/r_m\) | linear decay, low-pass |
| active amplification | subthreshold \(\bar g_k\) | boosted, graded |
| local regenerative event | local \(\partial_x^2\) negligible, \(I_{\mathrm{ion}}\) drives \(V\) | all-or-none local spike (NMDA/Ca/Na) |
| propagating spike | axial coupling strong enough | travelling regenerative wave (dendritic Na⁺ spike) |

**Do not assume all dendritic spikes share a mechanism:** Na⁺, Ca²⁺, and NMDA
spikes differ in conductance, kinetics, and spatial extent (§2).

---

## 2. Nonlinear dendritic computation

### 2.1 NMDA spikes
NMDA conductance is **ligand-gated** (glutamate) and **voltage-dependent** via
Mg²⁺ block. A standard form (Jahr & Stevens 1990; Nowak et al. 1984; Koch 1999):
\[
I_{\mathrm{NMDA}}=g_{\mathrm{NMDA}}\, s(t)\, B(V)\,(V-E_{\mathrm{NMDA}}),\qquad
B(V)=\frac{1}{1+[Mg^{2+}]\,e^{-V/\eta}}/\kappa,
\]
where \(s(t)\) is the glutamate-bound fraction (rises with presynaptic input,
decays with \(\tau_{\mathrm{NMDA}}\sim50\)–150 ms), \(B(V)\in(0,1]\) is the Mg²⁺
unblock (increasing with \(V\)), \(E_{\mathrm{NMDA}}\approx0\) mV, \([Mg^{2+}]\)
external magnesium, \(\eta,\kappa\) constants. **Note:** the exact algebraic form
of \(B(V)\) varies between sources (different \(\eta,\kappa\) conventions); this
is recorded as a **source-dependent convention**, not reconciled.

**Nonlinearity:** \(B(V)\) makes \(I_{\mathrm{NMDA}}\) increase **supralinearly**
with local depolarisation. A single EPSP barely unblocks Mg²⁺; **coincident**
synaptic input depolarises enough to unblock, producing a **regenerative local
spike** — a nonlinear threshold, not a linear sum. This is the canonical
**NMDA-spike** subunit (Häusser & Mel; Poirazi & Mel; Major et al.).

### 2.2 Ca²⁺ and Na⁺ dendritic spikes (distinct)
* **Na⁺ spike:** fast activation/inactivation, large \(\bar g_{\mathrm{Na}}\),
  brief (\(\sim\)ms), initiates in the axon initial segment classically but can be
  dendritic; supports fast forward propagation.
* **Ca²⁺ spike:** slower HVA/LVA Ca²⁺, longer plateau (\(\sim\)10–100 ms),
  \(E_{\mathrm{Ca}}\) high; supports **burst/plateau** generation and
  compartmentalised regenerative events; **not interchangeable** with Na⁺
  (different \(\tau\), \(E\), spatial extent, and computational role — Ca²⁺
  plateaus can sustain depolarisation for coincidence windows; Na⁺ spikes are
  brief all-or-none).
* **NMDA spike:** ligand-dependent, very slow, local; a **coincidence detector**
  requiring glutamate + depolarisation.

### 2.3 Branch-level nonlinear integration
A dendritic branch with active conductances behaves as a **nonlinear subunit**:
its output is a **supralinear** (regenerative) or **sublinear** (shunting/
saturation) function of input, not a linear sum. Mathematical descriptions:
* **Two-layer / subunit models** (Poirazi–Mel): sigmoidal subunit outputs
  combined by a somatic nonlinearity — reproduces supralinear branch summation.
* **Reduced polynomial / normal-form** branch models: \(\dot u = f(u)+I\),
  \(f\) nonlinear (e.g. cubic) — captures threshold/regenerative behaviour with
  few variables.
* **Passive-cable + lumped nonlinearity** at branch tips.

**Distinction:** a branch as a **nonlinear subunit** (active, threshold,
supralinear) vs a dendrite as a **passive cable** (linear, sublinear, saturating
only via shunting). The presence of a regenerative current is the mathematical
divider.

---

## 3. Synaptic input and integration

Conductance-based synapse (Destexhe; Koch):
\[
I_{\mathrm{syn}}(t)=g_{\mathrm{syn}}(t)\,(V-E_{\mathrm{syn}}),\qquad
\dot g_{\mathrm{syn}}=-\frac{g_{\mathrm{syn}}}{\tau_{\mathrm{syn}}}+
\sum_{\mathrm{spikes}}\bar g\,\delta(t-t_s).
\]
* **AMPA:** fast (\(\tau\sim2\)–5 ms), \(E\approx0\) mV, linear (no Mg block).
* **NMDA:** slow (§2.1), nonlinear (Mg block), Ca²⁺-permeable.
* **GABA_A:** fast inhibitory, \(E_{\mathrm{Cl}}\approx-70\) mV, shunting.
* **GABA_B:** slow, G-protein-gated K⁺, \(E_{\mathrm K}\).

**Location dependence.** Two synapses with identical \(g_{\mathrm{syn}}(t)\) and
timing but at different \(x\) produce **different somatic \(V\)** because the
steady cable attenuates by \(e^{-x/\lambda}\) and the transient by a
frequency-dependent factor (§ D12_CABLE_FOUNDATIONS §2.5). Distal input is both
**attenuated** (smaller) and **filtered** (slower, broader) — so identical
synaptic drive can be subthreshold at the soma from distal sites but suprathreshold
from proximal ones. **Shunting inhibition** is especially location-sensitive: an
inhibitory conductance on the path between an excitatory synapse and the soma
divides the local input resistance and can veto the excitation nonlinearly.

**Local vs global integration:** local (within a branch) summation can trigger a
branch spike (nonlinear); global (somatic) summation is the linear/ passive
combination of branch outputs. The two are linked by the branch nonlinearity.

---

## 4. Dendritic plasticity (synaptic vs intrinsic — kept distinct)

### 4.1 Synaptic plasticity (efficacy \(w_s\))
State variable: synaptic weight \(w_s\) (per synapse), possibly with a tag and a
Ca²⁺/voltage trace. Mechanisms:
* **Calcium-based (BCM-like / Graupner–Brunel):** \(\dot w_s=\phi([\mathrm{Ca}]_s)\)
  with a **threshold** \(\theta\): low Ca → LTD, high Ca → LTP. State:
  \([\mathrm{Ca}]_s\) (local), \(w_s\).
* **STDP (spike-timing):** \(\Delta w_s=A_+ e^{-\Delta t/\tau_+}\) (\(\Delta t>0\),
  pre-before-post) and \(\Delta w_s=-A_- e^{\Delta t/\tau_-}\) (\(\Delta t<0\)).
  State: pre/post spike traces \(x_{\mathrm{pre}},x_{\mathrm{post}}\), \(w_s\).
* **Local synaptic signalling:** Ca²⁺/calmodulin, kinases/phosphatases — a
  biochemical cascade, reduced to the above rate rules.
Timescale: seconds–hours (induction), to days (consolidation).
**Locus:** individual synapse (often branch/cluster-specific).

### 4.2 Intrinsic plasticity (excitability \(\theta\))
State variable: slow excitability parameters \(\theta\) (e.g. \(\bar g_k\),
half-activations, or a lumped excitability scalar). Mechanism:
\[
\dot\theta=g\big(\bar V,\ \langle[\mathrm{Ca}]\rangle,\ \text{activity}\big),
\]
driven by **cell-wide / regional** activity (mean voltage, mean Ca, firing rate),
on a slow timescale (minutes–days). Examples: activity-dependent changes in
Na⁺/K⁺/Ca²⁺ channel densities or gating (Turrigiano; Desai; Zhang & Linden).
**Locus:** whole cell or large region; **not** synapse-specific.

### 4.3 Interaction (distinct but coupled)
Local dendritic activity (Ca²⁺ spikes, NMDA plateaus) can **drive both**: it
provides the local \([\mathrm{Ca}]_s\) for **synaptic** plasticity and contributes
to the regional Ca/voltage signal for **intrinsic** plasticity. A coupled
multiscale system is:
\[
\dot w_s=f_w(w_s,[\mathrm{Ca}]_s),\qquad
\dot\theta=g_\theta(\theta,\langle[\mathrm{Ca}]\rangle,\bar V),\qquad
\dot{[\mathrm{Ca}]}=h([\mathrm{Ca}],V,\text{input}).
\]
**Do not collapse** \(w_s\) and \(\theta\) into one variable: they have different
loci (synapse vs cell), different timescales, and different drivers (local vs
global). Existing formulations often treat them **independently**; joint coupled
treatments exist but are less standard and harder to identify.

---

## 5. What is established vs proposed

* **Established:** passive cable (exact); HH conductances; conductance-based
  synapses; NMDA Mg-block form (source-dependent constants); cable location
  dependence; STDP/BCM rate rules; intrinsic-plasticity existence.
* **Approximation:** compartmental discretisation; reduced subunit/branch models;
  lumped plasticity rules.
* **Proposed / model-specific:** exact channel distributions \(\bar g_k(x)\);
  the precise coupled synaptic–intrinsic dynamics; branch reduction operators.
* **Unresolved:** see `D12_MATHEMATICAL_GAP_REGISTER.md`.

---

## 6. Relationship to U(1)

U(1) is a **spatially lumped** phase–amplitude reduction (one complex amplitude,
no \(x\)). It cannot represent any phenomenon in §1–§4 that requires a spatial
coordinate, local channel kinetics, or a synapse. Complex amplitudes could
represent **branch-level** reduced states (coupled \(z_m\)) but not a continuous
electrotonic profile. A future connection must be justified by the biology and
the reduction mathematics, not by polar/complex form alone. U(1) is **not
modified** here.