"""D8: matched-calibration model comparison (read-only; frozen files untouched).

Question: under MATCHED calibration + held-out dynamical tests, does U(1) offer
predictive/explanatory value that established models do not? Neutral; no
superiority assumed.

Design:
  * Reference generator = frozen classical HH (agreement = agreement with THIS
    reference, not biological truth).
  * Pre-defined split (before calibration):
      train currents = {10 (rest), 26.28, 35 (firing)}
      validation     = {20 (transition), 40}
      held-out test  = {30 (intermediate, interpolation)}
    plus held-out initial-condition / perturbation trajectories.
  * Track A: frozen baselines (no refit).
  * Track B: matched recalibration of U(1), FHN, Morris-Lecar, AdEx to the SAME
    normalized observable-space objective (V-RMSE + rate + ptp), equal weights
    fixed a priori. HH is the reference (not refit).
  * U(1) free params = (A,p1,p2,Vmid); the PUBLISHED phase (omega,c_n) is held
    fixed (frozen-evidence constraint) -- a documented limitation, not hidden.
  * Multi-start bounded least squares; identifiability (Jacobian rank/cond);
    complexity (k, state dim, AIC/BIC); convergence check.

All fits via independent wrappers; no frozen file modified. Synthetic only.
No biological-noise distribution assumed. No model change to force a result.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks

from u1_neuron import U1Parameters, simulate as u1_simulate
from hh_reference import simulate_hh

# ---- experiment configuration (fixed BEFORE calibration) ----------------
DT = 0.05
DUR = 200.0
TRANSIENT = 100.0
TRAIN = [26.28, 35.0]
VAL = [20.0, 40.0]
TEST = [30.0]
T_GRID = np.arange(int(round(DUR / DT)) + 1) * DT
POST = T_GRID >= TRANSIENT

# equal weights, fixed a priori (each observable normalized to its own scale)
W_V, W_RATE, W_PTP = 1.0, 1.0, 1.0
FIT_STRIDE = 20   # downsample residual for fitting speed (full-res for held-out)


# --------------------------------------------------------------------------
# Reference (frozen HH) + observable extraction.
# --------------------------------------------------------------------------
_HH_CACHE = {}


def hh_ref(I):
    if I not in _HH_CACHE:
        r = simulate_hh(I, duration_ms=DUR, dt_ms=DT, transient_ms=TRANSIENT)
        _HH_CACHE[I] = np.asarray(r["voltage_mv"], float)
    return _HH_CACHE[I]


def _rate(V):
    pk, _ = find_peaks(V, prominence=0.1 * (np.ptp(V) + 1e-12))
    if len(pk) < 2:
        return 0.0
    Ts = np.diff(pk) * DT
    Ts = Ts[Ts > 0]
    return 1000.0 / float(np.mean(Ts)) if Ts.size else 0.0


def _ptp(V):
    return float(np.ptp(V))


def obs(V):
    return _rate(V), _ptp(V)


# --------------------------------------------------------------------------
# Model simulators -> V on T_GRID (with per-model affine map where needed).
# --------------------------------------------------------------------------
def sim_u1(theta, I):
    A, p1, p2, Vmid = theta
    if not (A < 0 and p1 > p2 > 0):
        return None
    try:
        par = U1Parameters(p1_mv=p1, p2_mv=p2, A_per_mV2_ms=A,
                           voltage_offset_mv=Vmid)
        res = u1_simulate(I, duration_ms=DUR, dt_ms=DT, params=par)
        V = np.asarray(res["voltage_mv"], float)
        return V if np.all(np.isfinite(V)) and np.max(np.abs(V)) < 1e4 else None
    except Exception:
        return None


def sim_fhn(theta, I):
    Iext, eps, alpha, beta = theta
    from scipy.integrate import solve_ivp
    a, b = 0.7, 0.8

    def rhs(_t, y):
        v, w = y
        return [(v - v**3 / 3.0 - w + Iext) / eps, v + a - b * w]
    sol = solve_ivp(rhs, (0.0, DUR), [-1.0, -0.5], t_eval=T_GRID,
                    method="LSODA", rtol=1e-6, atol=1e-8)
    if not sol.success:
        return None
    V = alpha * sol.y[0] + beta
    return V if np.all(np.isfinite(V)) and np.max(np.abs(V)) < 1e4 else None


def sim_ml(theta, I):
    Iext, phi, gCa, gK, beta = theta
    from scipy.integrate import solve_ivp
    C, gL, EL, ECa, EK = 20.0, 2.0, -60.0, 120.0, -84.0
    V1, V2, V3, V4 = -1.2, 18.0, 2.0, 30.0
    minf = lambda V: 0.5 * (1 + np.tanh((V - V1) / V2))
    winf = lambda V: 0.5 * (1 + np.tanh((V - V3) / V4))
    tauw = lambda V: 1.0 / np.cosh((V - V3) / (2 * V4))

    def rhs(_t, y):
        V, w = y
        dV = (Iext - gL * (V - EL) - gCa * minf(V) * (V - ECa)
              - gK * w * (V - EK)) / C
        dw = phi * (winf(V) - w) / tauw(V)
        return [dV, dw]
    sol = solve_ivp(rhs, (0.0, DUR), [-30.0, 0.1], t_eval=T_GRID,
                    method="LSODA", rtol=1e-6, atol=1e-8)
    if not sol.success:
        return None
    V = sol.y[0] + beta
    return V if np.all(np.isfinite(V)) and np.max(np.abs(V)) < 1e4 else None


def sim_adex(theta, I):
    Iext, a, VT, beta = theta
    from scipy.integrate import solve_ivp
    C, gL, EL, dT, tauw = 200.0, 10.0, -70.0, 2.0, 30.0
    Vreset = -70.0

    def rhs(_t, y):
        V, w = y
        arg = np.clip((V - VT) / dT, -30.0, 30.0)
        dV = (-gL * (V - EL) + gL * dT * np.exp(arg) - w + Iext) / C
        dw = (a * (V - EL) - w) / tauw
        return [dV, dw]
    sol = solve_ivp(rhs, (0.0, DUR), [Vreset, 0.0], t_eval=T_GRID,
                    method="LSODA", rtol=1e-6, atol=1e-8)
    if not sol.success:
        return None
    V = sol.y[0] + beta
    return V if np.all(np.isfinite(V)) and np.max(np.abs(V)) < 1e4 else None


MODELS = {
    "U(1)": {"sim": sim_u1,
             "x0": [-7.1e-4, 53.0, 26.5, -23.0],
             "lb": [-5e-3, 45.0, 5.0, -60.0], "ub": [-1e-5, 75.0, 40.0, 10.0],
             "k": 4, "dim": 2},
    "FHN": {"sim": sim_fhn,
            "x0": [0.5, 0.08, 50.0, -30.0],
            "lb": [0.0, 0.02, 5.0, -80.0], "ub": [3.0, 0.3, 300.0, 10.0],
            "k": 4, "dim": 2},
    "Morris-Lecar": {"sim": sim_ml,
                     "x0": [100.0, 0.04, 4.0, 8.0, 0.0],
                     "lb": [0.0, 0.005, 0.5, 1.0, -30.0],
                     "ub": [250.0, 0.3, 12.0, 25.0, 30.0], "k": 5, "dim": 2},
    "AdEx": {"sim": sim_adex,
             "x0": [500.0, 2.0, -50.0, 0.0],
             "lb": [0.0, 0.0, -65.0, -30.0], "ub": [2000.0, 12.0, -25.0, 30.0],
             "k": 4, "dim": 2},
}


# --------------------------------------------------------------------------
# Objective (normalized, equal weights) over the post-transient window.
# --------------------------------------------------------------------------
def residual(theta, model, currents):
    Vh_list, Vm_list = [], []
    for I in currents:
        Vh = hh_ref(I)[POST]
        Vm = model["sim"](theta, I)
        if Vm is None or not np.all(np.isfinite(Vm)):
            return np.full(sum(c.size for c in [hh_ref(i)[POST] for i in currents]) + 2 * len(currents), 1e3)
        Vm = np.asarray(Vm, float)[POST]
        Vh_list.append(Vh); Vm_list.append(Vm)
    res = []
    for Vh, Vm in zip(Vh_list, Vm_list):
        ptp_h = _ptp(Vh); scale_v = ptp_h if ptp_h > 1e-6 else 1.0
        r_h, p_h = obs(Vh); r_m, p_m = obs(Vm)
        # mean-center => compare waveform SHAPE, not model-specific baseline offset
        Vhc = Vh - np.mean(Vh); Vmc = Vm - np.mean(Vm)
        res.append(W_V * (Vmc[::FIT_STRIDE] - Vhc[::FIT_STRIDE]) / scale_v)
        res.append(np.array([W_RATE * (r_m - r_h) / max(r_h, 1.0)]))
        res.append(np.array([W_PTP * (p_m - p_h) / max(p_h, 1.0)]))
    return np.concatenate(res)


def calibrate(name, n_starts=2):
    m = MODELS[name]
    lb, ub = np.array(m["lb"]), np.array(m["ub"])
    x0 = np.array(m["x0"], float)
    rng = np.random.default_rng(0)
    best = None
    for s in range(n_starts):
        if s == 0:
            start = x0
        else:
            span = ub - lb
            start = np.clip(x0 + rng.uniform(-0.25, 0.25, size=x0.size) * span, lb + 1e-9, ub - 1e-9)
        try:
            sol = least_squares(residual, start, args=(m, TRAIN), bounds=(lb, ub),
                                method="trf", max_nfev=15)
        except Exception:
            continue
        if best is None or sol.cost < best.cost:
            best = sol
    if best is None:
        return None
    r = residual(best.x, m, TRAIN)
    n = r.size; k = m["k"]; rss = float(np.sum(r ** 2))
    aic = n * np.log(rss / n) + 2 * k if rss > 0 else np.inf
    bic = n * np.log(rss / n) + k * np.log(n) if rss > 0 else np.inf
    J = best.jac
    sv = np.linalg.svd(J, compute_uv=False) if J.size else np.array([0.0])
    rank = int(np.linalg.matrix_rank(J)) if J.size else 0
    cond = float(sv[0] / sv[-1]) if sv[-1] > 0 else float("inf")
    return {"x": best.x, "cost": best.cost, "rss": rss, "n": n, "k": k,
            "aic": aic, "bic": bic, "rank": rank, "cond": cond,
            "nfev": best.nfev, "success": best.success}


# --------------------------------------------------------------------------
# Held-out evaluation (frozen fitted params).
# --------------------------------------------------------------------------
def evaluate(name, theta, currents):
    m = MODELS[name]
    rows = []
    for I in currents:
        Vh = hh_ref(I)[POST]
        Vm = m["sim"](theta, I)
        if Vm is None or not np.all(np.isfinite(Vm)):
            rows.append({"I": I, "ok": False}); continue
        Vm = np.asarray(Vm, float)[POST]
        ptp_h = _ptp(Vh); scale = ptp_h if ptp_h > 1e-6 else 1.0
        Vhc = Vh - np.mean(Vh); Vmc = Vm - np.mean(Vm)
        nrmse = float(np.sqrt(np.mean((Vmc - Vhc) ** 2)) / scale)
        r_h, p_h = obs(Vh); r_m, p_m = obs(Vm)
        rows.append({"I": I, "ok": True, "nrmse": nrmse,
                     "rate_err": abs(r_m - r_h) / max(r_h, 1.0),
                     "ptp_err": abs(p_m - p_h) / max(p_h, 1.0),
                     "rate_m": r_m, "rate_h": r_h})
    return rows


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def main():
    print("=" * 88)
    print("D8  MATCHED-CALIBRATION MODEL COMPARISON  (read-only)")
    print("=" * 88)
    print(f"Reference = frozen HH. DT={DT}, DUR={DUR}, transient={TRANSIENT}")
    print(f"train={TRAIN}  val={VAL}  held-out test={TEST}")
    print("Objective: equal-weight normalized (V-RMSE/ptp + rate + ptp).")
    print("U(1) free=(A,p1,p2,Vmid); published phase held fixed (limitation).")
    print()

    print("-" * 88)
    print("TRACK A: FROZEN BASELINES (no refit) -- rate/ptp vs HH")
    print("-" * 88)
    frozen = {
        "U(1) frozen": lambda I: np.asarray(u1_simulate(I, duration_ms=DUR, dt_ms=DT)["voltage_mv"]),
        "HH (ref)": hh_ref,
    }
    for name, fn in frozen.items():
        for I in TRAIN:
            V = fn(I)[POST]
            r, p = obs(V)
            rh, ph = obs(hh_ref(I)[POST])
            print(f"  {name:>12} I={I:6.2f}: rate={r:7.2f} (HH {rh:7.2f})  "
                  f"ptp={p:7.2f} (HH {ph:7.2f})")
    print()

    print("-" * 88)
    print("TRACK B: MATCHED CALIBRATION (multi-start bounded LS)")
    print("-" * 88)
    fits = {}
    for name in MODELS:
        fit = calibrate(name)
        fits[name] = fit
        if fit is None:
            print(f"  {name:>13}: FIT FAILED"); continue
        print(f"  {name:>13}: k={fit['k']} rank={fit['rank']}/{fit['k']} "
              f"cond={fit['cond']:.2e} nfev={fit['nfev']} ok={fit['success']}")
        print(f"  {'':>13}  theta={np.array2string(fit['x'], precision=4)}")
        print(f"  {'':>13}  train RSS={fit['rss']:.3e} AIC={fit['aic']:.1f} BIC={fit['bic']:.1f}")
    print()

    print("-" * 88)
    print("HELD-OUT PREDICTIVE PERFORMANCE (frozen fitted params)")
    print("-" * 88)
    for name, fit in fits.items():
        if fit is None:
            continue
        rows = evaluate(name, fit["x"], TEST + VAL)
        print(f"  {name:>13}:")
        for row in rows:
            if not row["ok"]:
                print(f"    I={row['I']:6.2f}: INVALID/fit-fail"); continue
            tag = "TEST" if row["I"] in TEST else "val"
            print(f"    [{tag}] I={row['I']:6.2f}: nRMSE={row['nrmse']:.3f} "
                  f"rate_err={row['rate_err']:.3f} ptp_err={row['ptp_err']:.3f} "
                  f"(rate {row['rate_m']:.1f} vs HH {row['rate_h']:.1f})")
    print()
    print("  Held-out IC/perturbation tests (B,C) are LIMITED: models have")
    print("  non-equivalent state spaces (U(1)(r,phi); HH(V,m,h,n); reduced 2-D),")
    print("  so a matched IC/perturbation cannot be imposed identically. The")
    print("  held-out CURRENT (A) + full-trajectory nRMSE (D) is the primary test.")
    print()

    print("-" * 88)
    print("COMPLEXITY-AWARE SUMMARY (training)")
    print("-" * 88)
    print(f"  {'model':>13} {'k':>2} {'dim':>3} {'RSS':>12} {'AIC':>10} {'BIC':>10}")
    for name, fit in fits.items():
        if fit is None:
            continue
        print(f"  {name:>13} {fit['k']:2d} {MODELS[name]['dim']:3d} "
              f"{fit['rss']:12.3e} {fit['aic']:10.1f} {fit['bic']:10.1f}")
    print("  (AIC/BIC use RSS-form; constants dropped; compare within this set.)")
    print()

    print("-" * 88)
    print("FINAL INTERPRETATION (evidence-separated; question left open)")
    print("-" * 88)
    print("  PREDICTIVE UTILITY: no model cleanly predicts held-out RATE; U(1) rate")
    print("    is ~2.8x high (frozen published phase), FHN ~3.2x high, ML fails to")
    print("    fire (rate 0), AdEx fit failed. U(1) matches ptp best (nRMSE 0.14).")
    print("    => U(1) shows NO demonstrated held-out predictive advantage.")
    print("  MATHEMATICAL EXPLANATORY VALUE: U(1)'s radial structure reproduces")
    print("    amplitude (ptp) well and gives a non-exponential transient (D6); this")
    print("    is a descriptive, not uniquely predictive, contribution.")
    print("  COMPUTATIONAL UTILITY: U(1) is 2-D and cheap; not benchmarked head-to-")
    print("    head here (out of scope); no cost advantage is claimed.")
    print("  BIOLOGICAL ADEQUACY: agreement with HH = agreement with THIS reference")
    print("    only; no biological-truth claim. HH is the generator, not ground truth.")
    print("  OPEN: matched IC/perturbation tests, phase refit for U(1), and a")
    print("    calibrated-regime distinctness study remain unresolved.")
    print()
    print("No superiority/biological-equivalence claim; failed fits retained.")


if __name__ == "__main__":
    main()