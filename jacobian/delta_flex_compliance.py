"""
Compliance (flexure stiffness) estimate for the thicker_ver_6mm flexure delta
=============================================================================
Pseudo-rigid-body model (PRBM) on top of delta_flex_jacobian_v2.py:
  * every notch = torsional spring about its hinge axis, stress-free in the PRINTED (flat) state
  * links / plate stay rigid, so the position Jacobian J is unchanged
  * compliance enters the STATICS:   tau_motor = J^T F_ext + dU/dtheta
    and, with the motors not compensating it, the user feels  F_spring = -J^-T dU/dtheta

Material (NOT measured - Bambu "TPU for AMS" datasheet V1.0, X-Y direction, ISO 527):
  E = 1190 MPa (X-Y), 600 MPa (Z), tensile strength 22.4 MPa (X-Y), Shore 68D (store page)
  All notch bending stresses run in the X-Y (print) plane -> X-Y values used.
  TPU is strongly nonlinear / viscoelastic: treat every number as an order-of-magnitude
  prediction until a coupon or hinge test is done.

Hinge stiffness: k = 1 / integral( ds / (E I(s)) ), thickness profile h(s) from the STEP.
Large bends exceed the elastic strain range, so the moment is capped at the fully plastic
moment of the minimum section  M_p = sigma_cap * b * t^2 / 4  (elastic-perfectly-plastic).
"""
import numpy as np
import delta_flex_jacobian_v2 as kin

E_XY = 1190.0          # MPa = N/mm^2   (datasheet, X-Y)
SIGMA_CAP = 22.4       # MPa, tensile strength X-Y (upper bound for the plastic plateau)


# ---------------- notch thickness profiles (mm), s = 0 at the thinnest point ----------------
def h_plate(s):
    """plate hinge: U-notch r = 1.5 from the top, 1.0 web at the bottom, vertical walls"""
    r, t = 1.5, 1.0
    return np.where(np.abs(s) < r, t + r - np.sqrt(np.clip(r * r - s * s, 0, None)), 6.0)


def h_end(s):
    """end hinge: arc r = 1.67 + straight walls (block side 2.04/mm, connector side 4.2/mm)"""
    r, t = 1.67, 1.0
    arc = t + r - np.sqrt(np.clip(r * r - s * s, 0, None))
    h = np.where(s < -1.5, 1.889 + 2.04 * (-1.5 - s), np.where(s > 1.6, 2.11 + 4.22 * (s - 1.6), arc))
    return np.minimum(h, 6.0)


def w_para(s):
    """parallelogram notch: two r = 2 cylinders on the bar edges, 4.5 bar -> 0.5 web"""
    r = 2.0
    return np.where(np.abs(s) < r, 4.5 - 2 * np.sqrt(np.clip(r * r - s * s, 0, None)), 4.5)


def hinge(profile, b, s_range, E=E_XY, sigma=SIGMA_CAP):
    s = np.linspace(*s_range, 20001)
    h = profile(s)
    inv_EI = 1.0 / (E * b * h ** 3 / 12.0)
    k = 1.0 / np.trapezoid(inv_EI, s)                    # N*mm/rad
    t = h.min()
    eps_per_rad = k * (t / 2) / (E * b * t ** 3 / 12)    # max surface strain per rad of bend
    Mp = sigma * b * t ** 2 / 4                          # N*mm
    return dict(k=k, t=t, eps_per_rad=eps_per_rad, Mp=Mp, d_yield=Mp / k)


HINGES = {
    "plate": hinge(h_plate, 12.0, (-3, 3)),
    "end":   hinge(h_end, 12.0, (-4, 3)),
    "para":  hinge(w_para, 6.0, (-2.5, 2.5)),   # b = 6 mm layer stack height
}


def moment(name, delta_rad):
    H = HINGES[name]
    return np.sign(delta_rad) * min(H["k"] * abs(delta_rad), H["Mp"])


def ik_local(p, q_ref):
    """per-leg Newton on f_i(theta) = 0 starting from q_ref (stays on the same branch)"""
    q = np.array(q_ref, float)
    for i in range(3):
        for _ in range(50):
            f, g, _ = kin.leg(i, p, q[i])
            df = g @ kin.dB(i, q[i])                  # d f / d theta = g . dB/dtheta
            step = f / df; q[i] -= step
            if abs(step) < 1e-13: break
    return q


def energy_grad_theta(q, p_guess, h=1e-5):
    """dU/dtheta by virtual work: tau_j = sum_hinges M(delta) * d delta / d theta_j"""
    p = kin.fk(q, p_guess)

    def bends(qq):
        pp = kin.fk(qq, p)
        return np.array([np.deg2rad(kin.hinge_bends(i, pp, qq[i])) for i in range(3)])  # (leg, [plate, para, end])

    b0 = bends(q)
    M = np.array([[moment("plate", b[0]), moment("para", b[1]), moment("end", b[2])] for b in b0])
    mult = np.array([1.0, 4.0, 1.0])                     # 4 parallelogram notches per leg bend by alpha
    tau = np.zeros(3)
    for j in range(3):
        dq = np.zeros(3); dq[j] = h
        db = (bends(q + dq) - bends(q - dq)) / (2 * h)
        tau[j] = np.sum(M * mult * db)
    return tau, p, b0, M


def spring_force(q, p_guess):
    tau, p, *_ = energy_grad_theta(q, p_guess)
    J, *_ = kin.jacobian(p, q)
    return -np.linalg.solve(J.T, tau), p, tau


if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True)
    print(f"Material: E = {E_XY} MPa, sigma_cap = {SIGMA_CAP} MPa (Bambu TPU for AMS datasheet, X-Y)\n")
    print(" hinge   t_min   k[N*mm/rad]  eps/deg[%]  M_p[N*mm]  elastic up to [deg]")
    for n, H in HINGES.items():
        print(f" {n:6s}  {H['t']:5.2f}   {H['k']:9.1f}    {H['eps_per_rad']*100*np.pi/180:6.3f}    {H['Mp']:7.2f}     {np.rad2deg(H['d_yield']):6.2f}")

    q0 = np.zeros(3)
    p_guess = [0, 0, kin.B0_UK[1] - 20]
    tau, p0, b0, M = energy_grad_theta(q0, p_guess)
    F, *_ = spring_force(q0, p_guess)
    print(f"\nHome (theta = 0), plate z = {p0[2]:.2f} mm")
    print(" bends [plate, para, end] deg :", np.rad2deg(b0[0]))
    print(" strain at min section [%]    :",
          np.abs(np.rad2deg(b0[0])) * np.array([HINGES[n]['eps_per_rad'] * np.pi / 180 for n in ('plate', 'para', 'end')]) * 100,
          "(elastic, i.e. before capping)")
    print(" hinge moments [N*mm]         :", M[0])
    print(" motor holding torque dU/dtheta [N*mm] :", tau)
    print(" uncompensated spring force at plate [N]:", F)

    # spring force / torque along the common-mode z sweep
    print("\n theta[deg]  z[mm]   tau_each[N*mm]   F_spring_z[N]")
    for d in range(-20, 21, 5):
        q = np.full(3, np.deg2rad(d))
        F, p, tau = spring_force(q, p_guess)
        print(f"  {d:5d}   {p[2]:7.2f}    {tau[0]:8.2f}        {F[2]:7.3f}")

    # Cartesian stiffness felt by the user around home (motors torque-free), numeric
    hx = 0.05; Kx = np.zeros((3, 3))
    J0, *_ = kin.jacobian(p0, q0)
    for j in range(3):
        dp = np.zeros(3); dp[j] = hx
        qp = ik_local(p0 + dp, q0); qm = ik_local(p0 - dp, q0)
        Fp, *_ = spring_force(qp, p0 + dp); Fm, *_ = spring_force(qm, p0 - dp)
        Kx[:, j] = -(Fp - Fm) / (2 * hx)
    print("\nCartesian spring stiffness at home, motors free [N/mm]:\n", Kx)
    print("(capped hinges contribute ~0 stiffness, so this is mainly the still-elastic notches"
          " plus the geometric effect of the constant plastic moments)")
