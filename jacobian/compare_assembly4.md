# Assembly_4_Copy_1 vs. thicker_ver_6mm (on Assembly_1 mount)

Scripts: `delta_flex_v3_assembly4.py` (kinematics), `delta_flex_v3_compliance.py` (PRBM, same datasheet
values as before). Outputs: `output_v3_assembly4.txt`, `output_v3_compliance.txt`.
Leg sections (cut through the leg axis): `section_assembly4_t0.png`, `section_assembly4_t4p5.png` (through a bar),
`section_thicker6mm_t0.png`.

## How the frame was recovered
Assembly 4 is exported in an arbitrary Onshape pose and has no mount. The three cam links (same part as
Assembly_1 Part 1, volume 2452.5 mm^3) have motor axes that are coplanar and 120 deg apart. The device axis is their
common normal, and the centre is the mean of the three cam centroids. The plate and all leg parts are 120 deg
symmetric about that axis to within 0.02 mm. The whole flexure lies flat in one 6 mm sheet, and the cam links lie in
the same plane.

## Geometry
| | thicker_ver_6mm (v2, A1 mount) | Assembly 4 |
|---|---|---|
| out-of-plane hinge at plate | yes, r 19.0, web 1.0 | **none** (plate and connector are rigid) |
| parallelogram | r 24.0 to 42.0, L = 18, bars 4.5 wide, notch r 2 | r 21.5 to 36.5, **L = 15**, bars 3 wide, notch r 1.25, web 0.5 |
| out-of-plane hinge 1 | end hinge r 47.0, web 1.0 | H1 r 42.5, **web 2.0** (r 4 notch) |
| end link | end block fixed to cam | **21 mm link, 4 mm thick** |
| out-of-plane hinge 2 | none | H2 r 63.5 at the cam face, web 1.0 |
| cam pivot | r 24, 5 mm below, cam faces outward | **r 85.5, in the sheet plane**, cam turned around |
| TPU volume | 15.4 cm^3 | 15.7 cm^3 |

The leg chain changes from R(t)-Pa-R(t) to Pa-R(t)-R(t). The parallelogram keeps the block parallel to the plate, and
the two parallel hinges with the 21 mm link make the out-of-plane joint. The plate still only translates.

Closure per leg: d = H2(theta) - (p + 27.51 u), with
f = (d_u - sqrt(L^2 - d_t^2))^2 + d_k^2 - l^2, L = 15, l = 21.0, crank |H2 - O| = 22.1.

## Kinematics as drawn (cam pivots at r = 85.5 in the sheet plane)
* The crank (22.1) and the link (21.0) are almost collinear and reach 43.1 mm, against a needed span of 43.0 mm.
  The leg is at full stretch (toggle), and the link is horizontal, so the drawn pose is near a Type II singularity
  (cond J = 30).
* The reachable workspace is **z of about 8 mm** (from +3.4 to -4.4) for a cam turn of 0 to 12 deg. **Lateral reach is
  about 0.1 to 0.3 mm.** Moving the plate sideways would need a leg to stretch further.
* Best point at z = -2.1: cond 6.05 (v2 home: 1.51); dz/dtheta = 0.17 mm/deg per motor; dx/dtheta about 0.04 mm/deg.

## Compliance (datasheet E = 1190 MPa, sigma = 22.4 MPa; same caveats)
| hinge | t_min | k [N*mm/rad] | strain per deg | elastic to |
|---|---|---|---|---|
| H1 | 2.0 | 3040 | 0.56 % | 5.1 deg |
| H2 | 1.0 | 1089 | 0.82 % | 3.5 deg |
| Pa (x4) | 0.5 | 84 | 0.49 % | 5.8 deg |

* The drawn pose is the printed, stress-free pose. Near it the bends stay small: at most 8 deg and 4.6 % strain over
  the 8 mm z range. The v2 home had 24 %.
* The two out-of-plane hinges are 3 to 9 times stiffer than v2's. Holding torque is 60 to 850 N*mm per motor and
  peaks near the singular pose. The spring force on the plate is up to 26 N.

## Moving the cam pivots inward (same flexure, home at theta = 0)
| pivot moved in | home z | cond J | dz/dtheta | H1/H2 bend | x reach |
|---|---|---|---|---|---|
| 0 mm (as drawn) | 1.6 | 29.7 | (singular) | 3 deg | +0.2/-0.1 mm |
| 3 mm | -8.8 | **1.18** | 0.46 mm/deg | 33 deg | +3.9/-2.3 mm |
| 6 mm | -12.7 | 1.39 | 0.43 | 46 deg | +6.6/-4.4 |
| 10 mm | -15.8 | 2.30 | 0.41 | 61 deg | +9.6/-7.3 |

Moving the pivots inward makes the kinematics good, but the hinges then fold 30 to 60 deg away from the print
state. This is the same flat-print vs. folded-operation trade-off seen in v2. Options are to print H1 and H2
pre-bent at the home angle, or to make them longer and thinner.
