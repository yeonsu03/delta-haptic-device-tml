"""
Compliance of the Assembly_4 flexure (same PRBM method and datasheet values as delta_flex_compliance.py)
Stress-free state = the drawn flat pose (printed flat, cams attached flat).
Notch profiles from Assembly_4_Copy_1.step, h(s) = thickness, s = 0 at the thinnest point:
  H1 : r = 4 notch from the top on the inboard side, r = 1 fillet then 4 mm on the outboard side, web 2.0, b = 12
  H2 : r = 2 fillet from the 4 mm end link down to a 1.0 web at the cam face (cam side rigid), b = 12
  Pa : bar 3 mm wide, r = 1.25 notches on both edges -> 0.5 web, b = 6 (sheet thickness); 4 per leg
"""
import numpy as np
import delta_flex_v3_assembly4 as kin
from delta_flex_compliance import hinge, E_XY, SIGMA_CAP


def h_H1(s):
    left = 6.0 - np.sqrt(np.clip(16 - s * s, 0, None))
    right = 3.0 - np.sqrt(np.clip(1 - s * s, 0, None))
    return np.where(s < 0, np.where(s < -4, 6.0, left), np.where(s > 1, 4.0, np.maximum(right, 2.0)))


def h_H2(s):           # s <= 0 only (cam side is rigid)
    return np.where(s < -2, 4.0, 2.99 - np.sqrt(np.clip(4 - s * s, 0, None)) + 0.0 * s)


def w_pa(s):
    r = 1.25
    return np.where(np.abs(s) < r, 3.0 - 2 * np.sqrt(np.clip(r * r - s * s, 0, None)), 3.0)


HINGES = {
    "H1": hinge(h_H1, 12.0, (-5, 3)),
    "Pa": hinge(w_pa, 6.0, (-2, 2)),
    "H2": hinge(lambda s: np.maximum(h_H2(s), 0.99), 12.0, (-4, 0)),
}


def moment(name, d):
    H = HINGES[name]; return np.sign(d) * min(H["k"] * abs(d), H["Mp"])


def bends(p, q):
    return np.array([np.deg2rad(kin.hinge_bends(i, p, q[i])) for i in range(3)])   # (leg, [H1, Pa, H2])


def tau_spring(p, h=1e-6):
    """dU/dtheta at plate position p (q from IK), virtual work, holding p's branch"""
    q = kin.ik(p, near=np.deg2rad(4))
    b0 = bends(p, q)
    M = np.array([[moment("H1", b[0]), moment("Pa", b[1]), moment("H2", b[2])] for b in b0])
    mult = np.array([1.0, 4.0, 1.0])
    J, *_ = kin.jacobian(p, q)
    tau = np.zeros(3)
    for j in range(3):                       # move theta_j, plate follows via J
        dq = np.zeros(3); dq[j] = h
        dp = J @ dq
        db = (bends(p + dp, q + dq) - bends(p - dp, q - dq)) / (2 * h)
        tau[j] = np.sum(M * mult * db)
    F = -np.linalg.solve(J.T, tau)
    return q, tau, F, b0, J


if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True)
    print(" hinge  t_min  k[N*mm/rad]  eps/deg[%]  M_p[N*mm]  elastic to [deg]")
    for n_, H in HINGES.items():
        print(f" {n_:4s}  {H['t']:5.2f}   {H['k']:9.1f}    {H['eps_per_rad']*100*np.pi/180:6.3f}    {H['Mp']:7.2f}     {np.rad2deg(H['d_yield']):6.2f}")
    print("\n plate z  theta[deg]  bends H1/Pa/H2 [deg]   max strain[%]   tau_each[N*mm]  F_spring_z[N]  cond")
    for z in (2.4, 1.4, 0.4, -0.6, -1.6, -2.1, -2.6, -3.6):
        p = np.array([0, 0, z]); q, tau, F, b0, J = tau_spring(p)
        bd = np.rad2deg(b0[0]); eps = max(abs(bd[k]) * HINGES[n_]["eps_per_rad"] * np.pi / 180 * 100 for k, n_ in enumerate(("H1", "Pa", "H2")))
        print(f"  {z:5.2f}    {np.rad2deg(q[0]):6.2f}    {bd[0]:6.2f}/{bd[1]:4.1f}/{bd[2]:6.2f}       {eps:5.2f}          {tau[0]:7.2f}        {F[2]:7.3f}     {np.linalg.cond(J):5.2f}")
    p = np.array([0, 0, -2.1]); q, *_ = tau_spring(p); J, *_ = kin.jacobian(p, q)
    print("\nworking point z = -2.1 mm: J [mm/deg] =\n", J * np.pi / 180)
    hx = 0.02; Kx = np.zeros((3, 3))
    for j in range(3):
        dp = np.zeros(3); dp[j] = hx
        Fp = tau_spring(p + dp)[2]; Fm = tau_spring(p - dp)[2]; Kx[:, j] = -(Fp - Fm) / (2 * hx)
    print("Cartesian spring stiffness, motors free [N/mm]:\n", Kx)
