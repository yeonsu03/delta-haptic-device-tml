"""
v2: thicker_ver_6mm legs/plate mounted on the Assembly_1 cam links (Part 1) + main_support
=========================================================================================
Assembly frame (Assembly_1.step): z up, main_support at z = 0..-10, plate hangs below.
Legs at gamma = 0, 120, 240 deg;  u_i radial, t_i tangential, k = +z.

Measured from Assembly_1.step (leg at gamma = 0, section y = 0):
  cam link pivot     : pin axis // y through (x=24, z=-5)   (main_support holes (24,+-7,-5), cam bore r5)
  end-block seat     : plane n.x = 41.28,  n = (0.966, 0, -0.259)   (15 deg tilted face of Part 1)
  seat screw axis    : along n through (39.23, -11.15)               (r1.05 pilot hole in Part 1)
Measured from thicker_ver_6mm.step (new leg):
  end block: screw hole 6.0 mm outboard of the end hinge; hinge web 1.0 mm on the bottom face
             -> hinge axis 0.5 mm above the bottom face
  R_p = 19.5, c = 5 + 5, L = 18 (see v1)

Mounting assumption (same as the old leg in the assembly):
  bottom (web) face of the new end block on the seat, screw hole on the seat screw axis,
  leg pointing down. -> end hinge axis at  B0 = H_seat + 6 m + 0.5 n,  m = (-0.259, 0, -0.966)
  The plate then hangs upside down (web side up), like the old plate.

Joint variable theta_i = cam-link rotation about +t_i from the assembly pose (rad).
Motors are direct-coupled to the cam links -> theta_i IS the motor angle (J_motor = J).
"""
import numpy as np

# ---------- new leg ----------
RP, C, L = 19.5, 10.0, 18.0
# ---------- cam link (Assembly_1, leg at gamma=0, (u,k) plane) ----------
O_UK = np.array([24.0, -5.0])                  # pivot
n = np.array([0.966, -0.259]); n /= np.linalg.norm(n)
m = np.array([-0.259, -0.966]); m /= np.linalg.norm(m)   # down along the seat
H0 = np.array([39.23, -11.15])                 # point on seat screw axis
H_seat = H0 + (41.28 - H0 @ n) * n             # screw axis ∩ seat plane
B0_UK = H_seat + 6.0 * m + 0.5 * n             # end hinge axis at theta = 0
A_CAM = np.linalg.norm(B0_UK - O_UK)
BETA = np.arctan2(*(B0_UK - O_UK)[::-1])
BLOCK_ELEV0 = np.arctan2(-m[1], -m[0])         # elevation of block's local +u (hinge -> hole)

GAMMA = np.deg2rad([0.0, 120.0, 240.0])
U = np.stack([np.cos(GAMMA), np.sin(GAMMA), 0 * GAMMA], 1)
T = np.stack([-np.sin(GAMMA), np.cos(GAMMA), 0 * GAMMA], 1)
K = np.array([0.0, 0.0, 1.0])


def B(i, th):
    return O_UK[0] * U[i] + O_UK[1] * K + A_CAM * (np.cos(BETA + th) * U[i] + np.sin(BETA + th) * K)


def dB(i, th):
    return A_CAM * (-np.sin(BETA + th) * U[i] + np.cos(BETA + th) * K)


def leg(i, p, th):
    d = B(i, th) - (p + RP * U[i])
    du, dt, dk = d @ U[i], d @ T[i], d @ K
    rho = np.hypot(du, dk)
    f = (rho - C) ** 2 + dt ** 2 - L ** 2
    g = 2 * (rho - C) / rho * (du * U[i] + dk * K) + 2 * dt * T[i]
    return f, g, (du, dt, dk)


def jacobian(p, q):
    A = np.array([leg(i, p, q[i])[1] for i in range(3)])
    Bq = np.diag([leg(i, p, q[i])[1] @ dB(i, q[i]) for i in range(3)])
    return np.linalg.solve(A, Bq), A, Bq


def fk(q, p0):
    p = np.array(p0, float)
    for _ in range(80):
        F = np.array([leg(i, p, q[i])[0] for i in range(3)])
        A = np.array([leg(i, p, q[i])[1] for i in range(3)])
        dp = np.linalg.solve(A, F); p += dp
        if np.linalg.norm(dp) < 1e-12: return p
    return None


def hinge_bends(i, p, th):
    """[plate hinge, parallelogram, end hinge] in deg.
    For the out-of-plane notches: + = notch opens (web bends, free), - = notch closes (walls collide)."""
    du, dt, dk = leg(i, p, th)[2]
    phi = np.arctan2(dk, du)                    # connector elevation (plate body elevation = 0)
    alpha = np.arcsin(np.clip(dt / L, -1, 1))
    return np.rad2deg([phi, alpha, BLOCK_ELEV0 + th - phi])


if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True)
    print(f"end hinge @theta=0 (r,z) = {B0_UK},  crank a = {A_CAM:.3f} mm, beta = {np.rad2deg(BETA):.2f} deg")
    # home: theta = 0; plate below the cam links
    p0 = fk(np.zeros(3), [0, 0, B0_UK[1] - 20])   # branch: plate below the cam links
    J0, A0, Bq0 = jacobian(p0, np.zeros(3))
    print(f"\nhome (theta=0): plate hinge-plane centre p = {p0}")
    print("bends [plate, parallelogram, end] deg:", hinge_bends(0, p0, 0.0))
    print("J [mm/rad] =\n", J0, "\ncond(J) =", round(np.linalg.cond(J0), 3))
    print("J [mm/deg] =\n", J0 * np.pi / 180)
    h = 1e-6; Jfd = np.column_stack([(fk(np.eye(3)[j] * h, p0) - fk(-np.eye(3)[j] * h, p0)) / (2 * h) for j in range(3)])
    print("FD check max|J-Jfd| =", np.abs(J0 - Jfd).max())

    # common-mode sweep (pure z) and workspace over theta box
    print("\n theta_all[deg]   z_plate    dz/dtheta[mm/deg]  cond   bends(plate/end)")
    for d in range(-30, 31, 5):
        q = np.full(3, np.deg2rad(d)); p = fk(q, p0)
        if p is None: print(f"{d:6d}  FK failed"); continue
        J, *_ = jacobian(p, q); hb = hinge_bends(0, p, q[0])
        print(f"{d:6d}       {p[2]:8.2f}     {J.sum(1)[2]*np.pi/180:8.3f}       {np.linalg.cond(J):6.3f}   {hb[0]:6.1f} / {hb[2]:6.1f}")

    rng = np.deg2rad(np.arange(-20, 20.1, 4)); P = []; worst = 0
    for a in rng:
        for b in rng:
            for c in rng:
                q = np.array([a, b, c]); p = fk(q, p0)
                if p is None: continue
                J, *_ = jacobian(p, q); worst = max(worst, np.linalg.cond(J)); P.append(p)
    P = np.array(P)
    print(f"\ntheta box +-20 deg: x [{P[:,0].min():.1f},{P[:,0].max():.1f}]  y [{P[:,1].min():.1f},{P[:,1].max():.1f}]"
          f"  z [{P[:,2].min():.1f},{P[:,2].max():.1f}] mm,  worst cond = {worst:.2f}")
