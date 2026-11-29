"""Audit radial fixed-point transitions implied by the printed U(1) fit."""
import numpy as np
from scipy.optimize import brentq

from u1_neuron import U1Parameters, s_of_current

p = U1Parameters()
p1, p2 = p.p1_mv, p.p2_mv

# For Eq. (13), F'(0)=A*Q0(s), with
# Q0(s)=p1*p2 - 2*(p1+p2)*s + 3*s^2.
q0_s_roots = np.roots([3.0, -2.0*(p1+p2), p1*p2])
# The non-zero radial roots are born/disappear when the quadratic
# discriminant in Eq. (14) is zero.
disc_s_roots = np.roots([
    -3.0,
    2.0*(p1+p2),
    (p1-p2)**2,
])


def invert_s(target_s: float) -> list[float]:
    grid = np.geomspace(0.1, 1000.0, 5000)
    values = np.array([s_of_current(float(x)) - target_s for x in grid])
    roots = []
    for i in range(len(grid)-1):
        if values[i] == 0 or values[i] * values[i+1] < 0:
            roots.append(brentq(lambda x: s_of_current(x)-target_s,
                                grid[i], grid[i+1]))
    return roots

print("Printed Eq. (13) radial-flow audit")
print(f"p1={p1:.4f} mV, p2={p2:.4f} mV")
for s_root in sorted(q0_s_roots):
    print(f"Rest-state stability boundary: s={s_root:.6f}, I={invert_s(float(s_root))}")
for s_root in sorted(disc_s_roots):
    print(f"Non-zero-cycle discriminant boundary: s={s_root:.6f}, I={invert_s(float(s_root))}")
print("Paper reports HH bifurcations near I=9.780 and I=154.527 µA/cm².")
print("These are comparison targets, not values forced by the fitted s(I) expression.")
