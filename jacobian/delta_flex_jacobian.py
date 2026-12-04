"""
Flexure Delta (flat-printed TPU, thicker_ver_6mm.step) - kinematics & Jacobian
==============================================================================
Coordinate frame (all mm):
  origin = plate centre projected onto the out-of-plane hinge plane
           (CAD point (0.03, 0.48, -2.56); hinge web z = -3.06..-2.06)
  z      = plate normal (printed flat -> z = print-bed normal)
  leg i  : gamma_i = -90, 30, 150 deg
           u_i = radial unit, t_i = tangential unit (= out-of-plane hinge axis), k = z

Per-leg chain (measured from STEP):
  plate hinge P_i   : R_p = 19.5 from centre, axis t_i
  connector c1 = 5  : plate hinge -> parallelogram base hinge line
  parallelogram L=18: 4 in-plane notch hinges (axis normal to the leg), width 7.5
  connector c2 = 5  : parallelogram top hinge line -> end hinge
  end hinge B_i     : r = 47.5 in the flat state, axis t_i, end block bolted to cam link

Closure (exact for ideal hinges): with d = B_i - P_i,
  d_t = L sin(alpha),  |d_perp| = c + L cos(alpha),  c = c1 + c2
  => f_i = (rho_i - c)^2 + d_t^2 - L^2 = 0,   rho_i = sqrt(d_u^2 + d_k^2)
  (c = 0 recovers the classic Delta sphere |d| = L)

Cam link (ASSUMPTION - replace with your real cam geometry):
  motor axis parallel to t_i, through O_i = R_m u_i + z_m k,
  B_i(theta) = O_i + a(cos(theta) u_i + sin(theta) k)
  -> theta = 0 puts B_i at the printed (flat) position when R_m = 47.5 - a, z_m = 0
     (crank points outward; theta>0 lifts the end hinge -> plate goes below it).
  The motor axis MUST be parallel to the end hinge axis t_i, otherwise the plate
  is no longer constrained to pure translation.

Jacobian:  x_dot = J q_dot,  x = plate position (x,y,z),  q = (theta_1..3)
  g_i = grad_d f_i = 2(rho_i - c)/rho_i (d_u u_i + d_k k) + 2 d_t t_i
  A   = [g_1^T; g_2^T; g_3^T]                (direct / "forward" Jacobian)
  Bq  = diag(g_i . dB_i/dtheta_i)            (inverse Jacobian part)
  J   = A^{-1} Bq
  det A = 0  -> parallel (Type II) singularity  (e.g. the as-printed flat state!)
  Bq_ii = 0  -> serial (Type I) singularity
"""
import numpy as np

# ---------------- geometry (from STEP) ----------------
RP, C1, C2, L = 19.5, 5.0, 5.0, 18.0
C = C1 + C2
RB_FLAT = RP + C + L                  # 47.5
GAMMA = np.deg2rad([-90.0, 30.0, 150.0])
U = np.stack([np.cos(GAMMA), np.sin(GAMMA), 0 * GAMMA], 1)
T = np.stack([-np.sin(GAMMA), np.cos(GAMMA), 0 * GAMMA], 1)
K = np.array([0.0, 0.0, 1.0])

# ---------------- cam link (ASSUMED, edit me) ----------------
A_CAM = 15.0                  # crank radius: motor axis -> end hinge [mm]
R_M = RB_FLAT - A_CAM         # motor axis radial position (inside the end hinge)
Z_M = 0.0                     # motor axis height


def B(i, th):
    return R_M * U[i] + Z_M * K + A_CAM * (np.cos(th) * U[i] + np.sin(th) * K)


def dB(i, th):
    return A_CAM * (-np.sin(th) * U[i] + np.cos(th) * K)


def leg(i, p, th):
    d = B(i, th) - (p + RP * U[i])
    du, dt, dk = d @ U[i], d @ T[i], d @ K
    rho = np.hypot(du, dk)
    f = (rho - C) ** 2 + dt ** 2 - L ** 2
    g = 2 * (rho - C) / rho * (du * U[i] + dk * K) + 2 * dt * T[i]
    return f, g


def jacobian(p, q):
    A = np.zeros((3, 3)); Bq = np.zeros((3, 3))
    for i in range(3):
        _, g = leg(i, p, q[i])
        A[i] = g
        Bq[i, i] = g @ dB(i, q[i])
    J = np.linalg.solve(A, Bq) if abs(np.linalg.det(A)) > 1e-9 else None
    return J, A, Bq


def fk(q, p0):
    p = np.array(p0, float)
    for _ in range(60):
        F = np.array([leg(i, p, q[i])[0] for i in range(3)])
        A = np.array([leg(i, p, q[i])[1] for i in range(3)])
        dp = np.linalg.solve(A, F)          # dF/dp = -A
        p += dp
        if np.linalg.norm(dp) < 1e-12:
            break
    return p


def hinge_angles(i, p, th):
    """bend angles [deg]: plate hinge, parallelogram, end hinge (pseudo-rigid-body)"""
    d = B(i, th) - (p + RP * U[i])
    du, dt, dk = d @ U[i], d @ T[i], d @ K
    phi = np.arctan2(dk, du)
    alpha = np.arcsin(np.clip(dt / L, -1, 1))
    return np.rad2deg([phi, alpha, th - phi])


def ik(p, q_ref):
    """per-leg 1-D root closest to q_ref (branch selection)"""
    q = np.zeros(3)
    for i in range(3):
        ths = np.linspace(-np.pi, np.pi, 4001)
        fs = np.array([leg(i, p, t)[0] for t in ths])
        roots = []
        for j in np.where(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]:
            a, b = ths[j], ths[j + 1]
            for _ in range(60):
                m = 0.5 * (a + b)
                if np.sign(leg(i, p, m)[0]) == np.sign(leg(i, p, a)[0]): a = m
                else: b = m
            roots.append(0.5 * (a + b))
        if not roots:
            return None
        q[i] = min(roots, key=lambda r: abs(r - q_ref[i]))
    return q


if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True)
    # 1) flat (as-printed) state -> singular
    p_flat, q_flat = np.zeros(3), np.zeros(3)
    _, A0, _ = jacobian(p_flat, q_flat)
    print("as-printed flat state: det(A) =", np.linalg.det(A0), "-> Type II singular (z unconstrained)\n")

    # 2) scan plate height on the axis for both IK branches (crank down / up)
    best = None
    for name, q_start in [("crank-down branch", -0.05), ("crank-up branch", 0.6)]:
        print(f"[{name}]\n  z_plate  theta[deg]  cond(J)  bend: plate / parallelogram / end [deg]")
        qr = np.full(3, q_start)
        for z in np.arange(-2.0, -40.1, -2.0):
            q = ik(np.array([0, 0, z]), qr)
            if q is None or np.abs(q - qr).max() > np.deg2rad(30): break   # branch switch
            qr = q
            J, A, Bq = jacobian(np.array([0, 0, z]), q)
            if J is None: continue
            cnd = np.linalg.cond(J); ha = hinge_angles(0, np.array([0, 0, z]), q[0])
            print(f"  {z:6.1f}  {np.rad2deg(q[0]):8.2f}  {cnd:7.3f}   {ha[0]:6.1f} / {ha[1]:4.1f} / {ha[2]:6.1f}")
            if best is None or cnd < best[2]: best = (z, q, cnd)
        print()
    z0, q0, _ = best
    p0 = np.array([0, 0, z0])
    J, A, Bq = jacobian(p0, q0)
    print(f"\nhome: p = {p0}, theta = {np.rad2deg(q0)} deg")
    print("J [mm/rad] =\n", J)

    # 3) finite-difference validation through forward kinematics
    h = 1e-6; Jfd = np.zeros((3, 3))
    for j in range(3):
        dq = np.zeros(3); dq[j] = h
        Jfd[:, j] = (fk(q0 + dq, p0) - fk(q0 - dq, p0)) / (2 * h)
    print("FD check, max |J - J_fd| =", np.abs(J - Jfd).max())

    # 4) off-axis pose example
    p1 = p0 + np.array([3.0, -2.0, 1.0]); q1 = ik(p1, q0)
    J1, *_ = jacobian(p1, q1)
    print(f"\npose p = {p1}: theta = {np.rad2deg(q1)} deg\nJ =\n{J1}\ncond = {np.linalg.cond(J1):.3f}")
