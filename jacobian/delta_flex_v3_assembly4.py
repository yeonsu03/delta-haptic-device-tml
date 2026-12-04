"""
v3: Assembly_4_Copy_1.step  (new flat layout: flexure + cam links in the print plane)
====================================================================================
Frame: device axis k = normal of the print sheet, origin on the axis at the cam-pivot plane level
(see compare_assembly4.md for how it was recovered from the STEP).  Leg i points along u_i
(gamma = 0, 120, 240 deg), t_i tangential.  Sheet: z = 1.55 .. 7.55 (6 mm), cams below.

Leg chain measured from the STEP (leg at gamma = 0, section t = 0):
  plate --(rigid connector, NO plate hinge)--
  parallelogram: in-plane notches (axis // k) at r = 21.51 and 36.51  -> L = 15, bars 3 x 6 mm,
                 notch r = 1.25 on both bar edges, web 0.5 mm
  block 36.51..42.51 (6 mm thick)
  H1  out-of-plane hinge (axis // t) at r = 42.51: r = 4 notch from the top, web 2.0 mm (z 1.55..3.55)
  end link 42.51..63.51, 4 mm thick                                  -> l = 21.0
  H2  out-of-plane hinge at r = 63.51, against the cam face: r = 2 fillet, web 1.0 mm (z 1.55..2.54)
  cam link (same part as Assembly_1 Part 1), pivot // t at (r, z) = (85.50, -0.56)

Kinematics (per leg):  Pa keeps the block parallel to the plate, so the plate cannot rotate and
H1 = p + 27.51 u + L (cos a u + sin a t).  The end link turns about t between H2(theta) and H1:
   d = H2(theta) - (p + 27.51 u),   L sin a = d_t,
   f = (d_u - sqrt(L^2 - d_t^2))^2 + d_k^2 - l^2 = 0
Joint variable theta_i = cam rotation about +t_i from the drawn (flat) pose; motor direct-coupled.
"""
import numpy as np

L, LL, R0 = 15.0, None, 27.51
O = np.array([85.50, -0.56])                 # cam pivot (u, k)
H2_0 = np.array([63.51, 2.05])               # H2 web neutral axis (u, k) at theta = 0
H1_0 = np.array([42.51, 2.55])               # H1 web neutral axis, flat state
LL = np.linalg.norm(H1_0 - H2_0)             # end link length ~21.0
ZP = H1_0[1]                                 # plate reference height = H1 level (flat)

GAMMA = np.deg2rad([0.0, 120.0, 240.0])
U = np.stack([np.cos(GAMMA), np.sin(GAMMA), 0 * GAMMA], 1)
T = np.stack([-np.sin(GAMMA), np.cos(GAMMA), 0 * GAMMA], 1)
K = np.array([0.0, 0.0, 1.0])


def rot(v, th):
    c, s = np.cos(th), np.sin(th)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])


def H2(i, th):
    uk = O + rot(H2_0 - O, th)
    return uk[0] * U[i] + uk[1] * K


def f_leg(i, p, th):
    d = H2(i, th) - (p + R0 * U[i])
    du, dt, dk = d @ U[i], d @ T[i], d @ K
    if abs(dt) >= L: return np.nan
    return (du - np.sqrt(L * L - dt * dt)) ** 2 + dk ** 2 - LL ** 2


def F(p, q): return np.array([f_leg(i, p, q[i]) for i in range(3)])


def jac_parts(p, q, h=1e-6):
    A = np.column_stack([(F(p + h * e, q) - F(p - h * e, q)) / (2 * h) for e in np.eye(3)])
    Bq = np.column_stack([(F(p, q + h * e) - F(p, q - h * e)) / (2 * h) for e in np.eye(3)])
    return A, Bq


def jacobian(p, q):
    A, Bq = jac_parts(p, q)
    return -np.linalg.solve(A, Bq), A, Bq


def fk(q, p0):
    p = np.array(p0, float)
    for _ in range(100):
        A, _ = jac_parts(p, q); dp = np.linalg.solve(A, F(p, q)); p -= dp
        if not np.all(np.isfinite(p)): return None
        if np.linalg.norm(dp) < 1e-11: return p
    return None


def hinge_bends(i, p, th):
    """[H1, Pa (each of 4 notches), H2] in deg, signed about +t (H1, H2) / +k (Pa)"""
    d = H2(i, th) - (p + R0 * U[i]); dt = d @ T[i]
    a = np.arcsin(dt / L)
    h1 = p + R0 * U[i] + L * (np.cos(a) * U[i] + np.sin(a) * T[i])
    v = h1 - H2(i, th); phi = np.arctan2(-(v @ K), -(v @ U[i]))     # link elevation, 0 when flat
    phi0 = np.arctan2(-(H1_0 - H2_0)[1], -(H1_0 - H2_0)[0])
    link = phi - phi0
    return np.rad2deg([link, a, th - link])


if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True)
    print(f"l = {LL:.3f} mm, L = {L}, crank |H2-O| = {np.linalg.norm(H2_0-O):.3f} mm")
    pflat = np.array([0, 0, ZP])
    print("closure residual in the drawn (flat) pose:", F(pflat, np.zeros(3)))
    A, Bq = jac_parts(pflat, np.zeros(3))
    print("A at flat (rows = legs):\n", A, "\n -> det A =", np.linalg.det(A), "(z column ~ 0 : Type II singular)")
    print("\n common theta[deg]  plate z   dz/dth[mm/deg]  cond(J)  bends H1 / Pa / H2 [deg]")
    for branch, z0 in (("plate below", ZP - 5), ("plate above", ZP + 5)):
        print(" branch:", branch)
        p = np.array([0, 0, z0])
        for dd in range(-40, 41, 5):
            q = np.full(3, np.deg2rad(dd)); pp = fk(q, p)
            if pp is None or (branch == "plate below" and pp[2] > ZP) or (branch == "plate above" and pp[2] < ZP):
                continue
            J, *_ = jacobian(pp, q); b = hinge_bends(0, pp, q[0])
            print(f"   {dd:5d}        {pp[2]:7.2f}    {J.sum(1)[2]*np.pi/180:7.3f}     {np.linalg.cond(J):6.2f}   {b[0]:6.1f} / {b[1]:4.1f} / {b[2]:6.1f}")


def ik(p, near=0.0):
    """per leg: root of f(theta) nearest to `near` (rad) in [-90, 90] deg"""
    q = np.zeros(3)
    for i in range(3):
        ths = np.deg2rad(np.linspace(-90, 90, 3601)); fs = np.array([f_leg(i, p, t) for t in ths])
        roots = []
        for a, b, fa, fb in zip(ths[:-1], ths[1:], fs[:-1], fs[1:]):
            if np.isfinite(fa) and np.isfinite(fb) and fa * fb <= 0:
                for _ in range(60):
                    m = 0.5 * (a + b); fm = f_leg(i, p, m)
                    if fa * fm <= 0: b, fb = m, fm
                    else: a, fa = m, fm
                roots.append(0.5 * (a + b))
        if not roots: return None
        q[i] = min(roots, key=lambda r: abs(r - near))
    return q


def sweep_z(zs):
    rows = []; near = 0.0
    for z in zs:
        p = np.array([0, 0, z]); q = ik(p, near)
        if q is None: rows.append((z, None)); continue
        near = q[0]; J, *_ = jacobian(p, q)
        rows.append((z, q, J, hinge_bends(0, p, q[0])))
    return rows


if __name__ == "__main__":
    print("\n z sweep along the axis (IK, branch followed continuously from the flat pose)")
    print("  plate z[mm]  theta[deg]  dz/dth[mm/deg]  dx/dth_1[mm/deg]  cond(J)   H1 / H2 bend [deg]")
    for direction in (np.arange(ZP, ZP - 30.1, -2.5), np.arange(ZP, ZP + 30.1, 2.5)):
        for z, *r in sweep_z(direction):
            if r[0] is None: print(f"   {z:7.2f}   no IK"); break
            q, J, b = r
            print(f"   {z:7.2f}     {np.rad2deg(q[0]):7.2f}      {J.sum(1)[2]*np.pi/180:7.3f}         {J[0,0]*np.pi/180:7.3f}       {np.linalg.cond(J):7.2f}   {b[0]:6.1f} / {b[2]:6.1f}")
        print()
