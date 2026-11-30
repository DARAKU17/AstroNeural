# D12 — Passive Cable Foundations

**Status:** mathematical foundations + numerical demonstrations. Self-contained
(`d12_cable_foundations.py`); **no frozen U(1) file, calibration table, or D1–D11
result is modified.** Agreement is with **analytical cable theory**, not
biological validation.

---

## 1. Physical derivation of the cable equation

Consider a cylindrical dendrite of radius \(a\), axis coordinate \(x\),
membrane potential \(V(x,t)\) (intracellular minus extracellular, with the
extracellular assumed isopotential/grounded). Divide the cylinder into a slice of
width \(\Delta x\).

### 1.1 Quantities (per unit length, consistent units)

| symbol | meaning | unit |
|---|---|---|
| \(r_i\) | axial (intracellular) resistance per unit length | \(\Omega\,\mathrm{cm}^{-1}\) |
| \(r_m\) | membrane resistance per unit length (\(\times\) length) | \(\Omega\,\mathrm{cm}\) |
| \(c_m\) | membrane capacitance per unit length | \(\mathrm{F\,cm^{-1}}\) |
| \(i_m\) | transmembrane ionic current per unit length | \(\mathrm{A\,cm^{-1}}\) |
| \(i_{\mathrm{ext}}\) | externally applied current per unit length | \(\mathrm{A\,cm^{-1}}\) |

Geometry links to specific (per-area) quantities:
\[
r_m=\frac{R_m}{2\pi a},\qquad
r_i=\frac{R_i}{\pi a^2},\qquad
c_m=C_m\,2\pi a,
\]
with \(R_m\) specific membrane resistance (\(\Omega\,\mathrm{cm}^2\)), \(R_i\)
axial resistivity (\(\Omega\,\mathrm{cm}\)), \(C_m\) specific capacitance
(\(\mathrm{F\,cm^{-2}}\)).

### 1.2 Conservation of current

The axial (intracellular) current \(I_a(x,t)\) obeys Ohm's law:
\[
I_a(x,t)=-\frac{1}{r_i}\frac{\partial V}{\partial x}.
\]
Kirchhoff's current law for the slice \([x,x+\Delta x]\): the net axial current
entering minus leaving equals the current lost across the membrane plus applied:
\[
I_a(x)-I_a(x+\Delta x)= \big(i_m+i_{\mathrm{ext}}\big)\Delta x + c_m\Delta x\,\frac{\partial V}{\partial t}.
\]
Divide by \(\Delta x\) and let \(\Delta x\to0\):
\[
-\frac{\partial I_a}{\partial x}=i_m+i_{\mathrm{ext}}+c_m\frac{\partial V}{\partial t}.
\]
Substitute \(I_a=-r_i^{-1}\partial_x V\):
\[
\boxed{\;c_m\frac{\partial V}{\partial t}
=\frac{1}{r_i}\frac{\partial^2 V}{\partial x^2}-i_m(V,t)+i_{\mathrm{ext}}(x,t)\;}
\]
This is the **passive cable equation** (Rall; Jack–Noble–Tsien; Koch). For a
purely passive membrane \(i_m=V/r_m\) (leak), giving the linear cable equation.

### 1.3 Sign conventions

\(V\) is intracellular-minus-extracellular; outward membrane current is positive;
\(i_{\mathrm{ext}}>0\) is depolarising (inward/applied). The axial term
\(r_i^{-1}\partial_x^2 V\) is diffusive (voltage spreads to neighbours).

---

## 2. Derived quantities

### 2.1 Space (length) constant
Steady state, passive, no input: \(\partial_x^2 V=V/r_m\cdot r_i\) ⇒
\[
\lambda=\sqrt{\frac{r_m}{r_i}}\quad[\mathrm{cm}].
\]
\(\lambda\) is the distance over which a steady voltage decays by \(1/e\).

### 2.2 Membrane time constant
Spatially uniform (space-clamped) passive membrane:
\[
\tau_m=r_m c_m\quad[\mathrm{s}].
\]
\(\tau_m\) is the charging time of the membrane capacitance through the leak.

### 2.3 Electrotonic distance
Dimensionless \(X=x/\lambda\); the cable equation becomes
\(\partial_T V=\partial_X^2 V-V+\dots\) with \(T=t/\tau_m\).

### 2.4 Passive attenuation
* **Semi-infinite, steady, end injection** \(I_0\) at \(x=0\):
  \(V(x)=V_0 e^{-x/\lambda}\), \(V_0=I_0\sqrt{r_m r_i}=I_0 r_i\lambda\).
* **Finite, sealed end at \(L\)**: \(V(x)=V_0\cosh((L-x)/\lambda)/\cosh(L/\lambda)\),
  \(V_0=I_0\sqrt{r_m r_i}/\tanh(L/\lambda)\).
* **Infinite, point input** at \(x_k\): \(V(x)=\tfrac{I_0}{2}\sqrt{r_m r_i}\,
  e^{-|x-x_k|/\lambda}\).

### 2.5 Frequency-dependent propagation
Sinusoidal steady state \(V\propto e^{i\omega t}\) gives
\(\partial_x^2 V=(1+i\omega\tau_m)V/\lambda^2\), i.e. a **complex** space constant
\[
\lambda_\omega=\frac{\lambda}{\sqrt{1+i\omega\tau_m}}.
\]
Attenuation \(|V(L)/V(0)|=\exp(-L\,\Re(1/\lambda_\omega))\) **decreases with
frequency** — the passive cable is a spatial **low-pass filter** (distal synapses
are filtered more, and fast components more than slow).

### 2.6 Geometry
\(\lambda\propto a^{1/2}\) (for fixed \(R_m,R_i\)): thicker dendrites have longer
\(\lambda\). Tapering, branching, and nonuniform channel distributions invalidate
the constant-\(a\), constant-\(r_m\) assumptions; then \(\lambda,\tau_m\) become
position-dependent and the simple exponentials/cosh no longer hold.

---

## 3. Compartmental approximation

Discretise \([0,L]\) into \(N\) compartments of width \(\Delta x=L/N\), lumped
capacitance \(c=c_m\Delta x\), leak conductance \(g_m=\Delta x/r_m\), and axial
coupling \(g_{ij}=1/(r_i\Delta x)\) between neighbours. Current balance:
\[
C_i\frac{dV_i}{dt}=\sum_{j\in\mathcal N(i)} g_{ij}(V_j-V_i)-I_{\mathrm{ion},i}
+I_{\mathrm{syn},i}+I_{\mathrm{ext},i}.
\]
This is the discrete analogue of the PDE; as \(N\to\infty\) it converges to the
cable equation. **Sealed (Neumann) ends:** no axial current beyond the ends.
**Branch points:** current conservation \(\sum_k g_{k}(V_k-V_{\mathrm{branch}})=0\).
**Soma–dendrite coupling:** the soma is a large lumped compartment coupled axially
to the proximal dendrite.

**What is lost in reduction:** a finite \(N\) cannot resolve electrotonic
structure finer than \(\Delta x\); sharp spatial gradients (near a synapse or a
branch tip) are smeared; the discrete axial coupling is a finite-difference
approximation. Compartmental models are **sufficient** when \(\Delta x\ll\lambda\)
and the input is spatially smooth; a **more resolved** representation is needed
near localised input, branch points, or when \(\lambda\) varies sharply.

---

## 4. Numerical demonstrations (`d12_cable_foundations.py`)

Default parameters (physiological): \(a=0.5\,\mu\mathrm m\), \(R_m=10^4\,
\Omega\mathrm{cm}^2\), \(R_i=100\,\Omega\mathrm{cm}\), \(C_m=1\,\mu\mathrm F
\mathrm{cm}^{-2}\) ⇒ \(\lambda=500\,\mu\mathrm m\), \(\tau_m=10\,\mathrm{ms}\).
\(I_0=0.1\,\mathrm nA\).

### 4.1 Semi-infinite cable (long cable, sealed far end) vs compartmental
Analytical \(V(x)=I_0\sqrt{r_m r_i}\,e^{-x/\lambda}\) (the \(L\gg\lambda\),
\(\tanh\to1\) limit). Max relative error at \(x=\lambda,2\lambda,3\lambda\):

| N | max rel err |
|---|---|
| 10 | 7.9e-1 |
| 20 | 2.5e-1 |
| 40 | 6.3e-2 |
| 80 | 1.6e-2 |
| 160 | 3.9e-3 |

Convergence is **O(Δx) near the discretised point source** (the injected current
is spread over one compartment and the source sits at a cell face) — a real
feature of point-source discretisation, not an error.

### 4.2 Finite sealed-end cable vs compartmental (convergence)
Analytical \(V(x)=V_0\cosh((L-x)/\lambda)/\cosh(L/\lambda)\), \(L=2\lambda\),
probe at \(L/2\):

| N | Δx/L | V_num | V_ana | rel err |
|---|---|---|---|---|
| 10 | 0.100 | 2.728e-2 | 2.709e-2 | 7.2e-3 |
| 20 | 0.050 | 2.713e-2 | 2.709e-2 | 1.8e-3 |
| 40 | 0.025 | 2.710e-2 | 2.709e-2 | 4.5e-4 |
| 80 | 0.0125 | 2.709e-2 | 2.709e-2 | 1.1e-4 |
| 160 | 0.0062 | 2.709e-2 | 2.709e-2 | 2.8e-5 |

Clean **O(Δx²)** convergence in the smooth region (error ÷4 per halving of Δx).

### 4.3 Single-compartment step charging
\(V(t)=V_\infty(1-e^{-t/\tau})\), \(\tau=C/g=r_m c_m\). Numerical vs analytical
max error **1.1e-9 V**; \(V_\infty=I_0/g=31.8\,\mathrm{mV}\), \(\tau=10\,\mathrm{ms}\).

### 4.4 Frequency-dependent attenuation
\(|V(L)/V(0)|\) at \(L=2\lambda\): 0.135 (1 Hz), 0.124 (10 Hz), 0.022 (100 Hz),
1.2e-5 (1000 Hz) — **monotonically decreasing** (low-pass).

---

## 5. Convergence and limitations

* Compartmental convergence is **O(Δx²)** in smooth regions (sealed-end, §4.2)
  and **O(Δx)** near a discretised point source (§4.1). Both converge to the
  analytical value.
* The linear passive cable is exactly solvable; active membranes (§ D12
  foundations) are **not** and require numerical integration.
* Constant-\(a\), constant-\(r_m\) assumptions fail for tapering/branching/
  nonuniform channels; then \(\lambda,\tau_m\) are position-dependent.
* The extracellular-isopotential assumption fails in some preparations.
* Numerical demonstration validates the **math**, not the biology.

---

## 6. Relationship to other equations

Passive cable ⊂ compartmental (discretisation) ⊂ active cable (add \(I_{\mathrm{ion}}\))
⊂ dendritic computation (add nonlinear channels, synapses, plasticity). Each
layer adds state variables and loses the exact solvability of the layer below.
See `D12_DENDRITIC_EQUATION_CATALOGUE.md` for identity cards.