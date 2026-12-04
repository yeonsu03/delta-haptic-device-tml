# thicker_ver_6mm: flexure Delta Jacobian

## 1. Geometry read from the STEP (mm)
| Item | Value |
|---|---|
| Layout | Central plate plus 3 legs (γ = -90°, 30°, 150°), all 6 mm thick, printed flat |
| Plate hinge | R_p = 19.5, out-of-plane U-notch, web 1.0 mm × width 12 mm (bottom face), axis = tangent t_i |
| Connector c1 | 5 (plate hinge → parallelogram) |
| Parallelogram | Length L = 18, width 7.5, 4 in-plane notches with web 0.5 mm × height 6 mm, axis = leg-plane normal |
| Connector c2 | 5 (parallelogram → end hinge) |
| End hinge | r = 47.5, same out-of-plane notch (web 1.0 mm), axis = t_i |
| End block | Ø2.7 hole at r = 53.5, bolted to the cam link |

→ Same kinematics as a Delta leg (R–Pa–R). Rotation about t_i only, so the plate keeps **3 pure translational DOF**.

## 2. Closure equation (one leg)
d_i = B_i(θ_i) − (p + R_p u_i), split into d_u, d_t, d_k in the leg frame (u_i, t_i, k)

  f_i = (ρ_i − c)² + d_t² − L² = 0,   ρ_i = √(d_u² + d_k²),  c = c1 + c2 = 10

(The connector offset c turns the constraint into a **torus** instead of a sphere; c = 0 gives the classic Delta.)

## 3. Jacobian
  g_i = ∂f_i/∂d = 2(ρ_i − c)/ρ_i · (d_u u_i + d_k k) + 2 d_t t_i

  A ṗ = B_q θ̇,  A = [g_1ᵀ; g_2ᵀ; g_3ᵀ],  B_q = diag(g_i · ∂B_i/∂θ_i)

  **J = A⁻¹ B_q**  (ṗ = J θ̇, units mm/rad)

- det A = 0 → Type II singularity. **The as-printed flat state (p = 0) is exactly singular**: z is unconstrained, so the mechanism must operate folded.
- B_q,ii = 0 → Type I singularity (crank direction ⟂ g_i).

## 4. Cam assumption (replace with real dimensions)
Motor axis ∥ t_i (**required**: otherwise the plate also rotates), located at O_i = (47.5 − a) u_i, crank radius a = 15.
B_i(θ) = O_i + a(cos θ u_i + sin θ k), ∂B_i/∂θ = a(−sin θ u_i + cos θ k)

## 5. Results (under the assumption above)
Verified: J agrees with forward-kinematics finite differences to 5e-9.
See `output.txt` for the full table.

---
# v2: mounted on the Assembly_1 cam link (`delta_flex_jacobian_v2.py`, `output_v2.txt`)
Assembly frame: z up, main_support at z = 0~-10, plate hangs below; legs γ = 0°, 120°, 240°.

| Item | Value (from Assembly_1.step) |
|---|---|
| Cam link pivot | Pin axis ∥ t_i, (r, z) = (24, −5) |
| End block seat | Part 1's 15° tilted face, n = (0.966, 0, −0.259); screw axis through (39.23, −11.15) |
| New end hinge (θ=0) | Web face on the seat, hole on the screw axis → (r, z) = (38.64, −17.20) |
| Effective crank | a = 19.06 mm, β = −39.81° |

B_i(θ) = 24 u_i − 5 k + a(cos(β+θ) u_i + sin(β+θ) k), with the same closure and J = A⁻¹B_q as v1.
θ = cam link rotation angle = **motor angle (direct drive)**, 0 = assembly pose. So J is the motor Jacobian as-is.

At home (θ = 0): plate hinge-plane centre z = −37.64; J [mm/deg] = [[.324 −.162 −.162]; [0 .280 −.280]; [.152 .152 .152]], cond 1.51.

Inverse Jacobian at home (θ̇ = J⁻¹ ṗ, deg/mm):
J⁻¹ = [[2.058 0 2.197]; [−1.029 1.783 2.197]; [−1.029 −1.783 2.197]]
Singular values 0.397 / 0.397 / 0.263 mm/deg: xy is equal in every direction; z sensitivity is about 66% of xy.

---
# Compliance estimate (`delta_flex_compliance.py`, `output_compliance.txt`)
**Uses no measured values.** Material properties come from the Bambu TPU for AMS datasheet (V1.0, X-Y): E = 1190 MPa, tensile strength 22.4 MPa.

Model: pseudo-rigid-body (PRBM). Each notch is a torsional spring with k = 1/∫ds/(E·I(s)), using the thickness profile h(s) extracted from the STEP.
The stress-free state is the printed (flat) state. Large bends are capped at the plastic moment M_p = σ·b·t²/4 (elastic–perfectly plastic).
Links are rigid, so J is unchanged; compliance enters only the statics: τ_motor = Jᵀ F_ext + ∂U/∂θ.

| Hinge | t_min | k [N·mm/rad] | Elastic limit | M_p [N·mm] |
|---|---|---|---|---|
| Plate (out-of-plane) | 1.0 | 686 | ≈5.6° | 67.2 |
| End (out-of-plane) | 1.0 | 622 | ≈6.2° | 67.2 |
| Parallelogram (in-plane) | 0.5 | 65 | ≈7.4° | 8.4 |

At home (θ = 0) the plate hinge is bent 46.9° (strain ≈ 24%) and the end hinge 28.1° (≈ 13%), far beyond the elastic range (about 2%).
- Motor holding torque ≈ 67 N·mm (0.067 N·m) per motor. Both hinges sit at M_p, so the torque is nearly independent of E and proportional to σ.
- Spring force at the plate if uncompensated: about 7.7 N downward (−z).
- Plate stiffness felt with motors free: Kx ≈ diag(0.81, 0.81, −0.14) N/mm.
