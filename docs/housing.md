# Pressure housings (S6)

`subshape housing design.sc --depth 300` (and the plugin entry **Pressure housing**) give, for
each housing, the limit pressure of each failure mode, the allowable pressure P_all, the
allowable depth, and the result at the design depth.

**Basis.** Cylinders, cones, spheres and dished heads follow ABS, Rules for Building and
Classing Underwater Vehicles, Systems and Hyperbaric Facilities, 2025, Section 6: 6/9
(cylinders under external pressure), 6/10 (cones) and 6/11 (spheres, and hemispherical,
ellipsoidal and torispherical heads). Each mode has the rule's usage factor η, and P_all is the
least η · P_limit. Flat end caps are not in Section 6: they use plate formulas with a safety
factor (default 1.5). Not yet in: acrylic windows (Section 7, ASME PVHO-1; Q-43), the
cone-to-cylinder transitions (6/10.5, and 6/10.9 with 6/9.7), heavy frames (6/9.15.2,
6/10.17.2), fatigue (6/5), non-pressure loads (6/2), and the out-of-roundness checks of
Section 5. A crewed or classed housing needs the full rule and ABS review.

The full formulas, with the clause of each, are in the docstring of `src/subshape/housing.py`.
One note: 6/9.5.2 prints a "+" between the two factors of P_ℓ; the product is used, as it is the
formula that has the units of a pressure.

## Housing bodies

Give the body's component the property `subshape.housing`:

| Value | Shape | Measured on the body (UW-84) |
| --- | --- | --- |
| `cylinder` | a tube; axis along the longest side of its box | outer radius, length; wall from the volume of an open tube (the area must agree) |
| `cone` | a conical shell (frustum), open at both ends | large-end outer diameter (the two sides of the box that agree), axial length (the third side); wall from the volume of an open frustum shell. Give `subshape.small_diameter_mm` |
| `sphere` | a spherical shell | radius; wall from the volume |
| `hemisphere` | a hemispherical head, with or without a straight flange | outer diameter, height; flange = height − radius; wall from the volume |
| `ellipsoidal` | an ellipsoidal head | outer diameter, outer height (flange included); wall from the volume |
| `torispherical` | a torispherical head | outer diameter, outer height. Give `subshape.wall_mm`, `subshape.crown_radius_mm` and `subshape.knuckle_radius_mm` |
| `plate` | a flat round end cap | radius; thickness (the short side) |

A body with the role envelope is a closed body (the outside of a dry space), so its wall cannot
be measured: give `subshape.wall_mm`. Give the wall with the corrosion allowance removed (6/6).

| Property | Meaning |
| --- | --- |
| `subshape.wall_mm` | wall or plate thickness, in place of the measured value |
| `subshape.frame_spacing_mm` | ring frame spacing L_s, centre to centre |
| `subshape.frame_web_mm`, `subshape.frame_depth_mm` | flat-bar frame: web thickness t_w and radial depth h |
| `subshape.frame_side` | `internal` (default) or `external` frames |
| `subshape.compartment_mm` | L_c for overall buckling (6/9.9); default the tube length. With dome ends, add 40 % of the head height |
| `subshape.edge` | plate edge: `clamped` (default) or `simple` |
| `subshape.small_diameter_mm` | cone: outer diameter at the small end |
| `subshape.flange_mm` | head: straight flange ℓ_h (hemisphere: default height − radius; others: default 0) |
| `subshape.crown_radius_mm`, `subshape.knuckle_radius_mm` | torispherical head: crown radius R (to the outer surface) and knuckle radius r |
| `subshape.material` | `al6061-t6`, `al7075-t6`, `ss316`, `ti-6al-4v`, `pom` (typical values) or `custom` |
| `subshape.yield_mpa`, `subshape.e_gpa`, `subshape.nu` | material values; each replaces the preset value |

Section 6 uses the specified minimum yield. The presets are typical values: give the values of
your material.

With no frames, the cylinder is unstiffened (6/9.7: F = 0, L = L_c). A frame spacing with no
frame size makes the frames heavy supports: L_c = the spacing, with a warning. Cones use the same
frame properties; the frames are at L_s from the small end, and each bay is checked. With no
frames, the cone is unstiffened (6/10.9: F = 0, L = the axial length).

## Modes and checks

| Shape | Mode or check | Clause | η |
| --- | --- | --- | --- |
| Cylinder | inter-stiffener limit P_c (P_m, P_y, F) | 6/9.5.1, 6/9.7 | 0.80 |
| Cylinder with frames | longitudinal yield at frames P_ℓ | 6/9.5.2 | 0.67 |
| Cylinder with frames | overall buckling P_n, least over n ≥ 2 lobes | 6/9.13 | 0.50 |
| Cylinder with frames | frame stress P_t (out-of-roundness δ = 0.005 R) | 6/9.15.1(a) | 0.50 |
| Cylinder with frames | tripping σ_T > σy; flat bar h/t_w ≤ 0.3√(E/σy); inertia I ≥ P D_o L_s R_s²/(6Eη) | 6/9.15.1(b) to (d) | |
| Cone | inter-stiffener limit P_co (P_mo, P_yo, F with t cos α), least bay | 6/10.7.1, 6/10.9 | 0.72 |
| Cone with frames | longitudinal yield at frames P_ℓo, least bay | 6/10.7.2 | 0.67 |
| Cone with frames | overall buckling P_no (R_c, λ = πR_c cos α/L_c, R_H2), least over n ≥ 2 | 6/10.15 | 0.50 |
| Cone with frames | frame stress P_to (δ = 0.005 R_b), least bay | 6/10.17.1(a) | 0.50 |
| Cone with frames | tripping; flat bar; inertia I ≥ P(2R_b + t)L R_so²/(6Eη cos α) | 6/10.17.1(b) to (d) | |
| Cone | half-apex angle α ≤ 60° | 6/10.5 | |
| Sphere, hemisphere | limit P_cs from P_ys and P_es at R_o | 6/11.3, 6/11.5 | 0.67 |
| Ellipsoidal head | P_cs at R_e = D_o D_i/(4h), h the inside depth from the tangent line | 6/11.7 | 0.67 |
| Torispherical head | P_cs at the crown radius | 6/11.9 | 0.67 |
| Sphere, hemisphere | 0.0002 D ≤ t ≤ 0.16 D | 6/11.11 | |
| Ellipsoidal, torispherical | 0.0002 D ≤ t ≤ 0.80 D (as printed), h ≥ 0.18 D, ℓ_h ≥ 2t | 6/11.11 | |
| Torispherical | r ≥ 0.06 D, r ≥ 2t, R ≤ D | 6/11.11 | |
| Plate | yield at the clamped edge or the centre | Timoshenko, Roark | 1/safety |

Frames are taken as flat bars with an effective shell length L_e = min(1.5√(Rt), 0.75 L_s).
The frame checks use the design pressure (the water pressure at the design depth).

## Validation

V-40: the rule has no worked example, so `tests/test_v40_housing.py` computes each step of 6/9
by hand for a ring-stiffened cylinder (section properties, shell parameters, P_c, P_ℓ, P_n, P_t
from its quadratic, the frame checks), an unstiffened cylinder, spheres on both sides of
P_es/P_ys = 1, and plates. `tests/test_v40_cones_heads.py` does the same for 6/10 and 6/11.5 to
6/11.11: an unstiffened cone, a ring-stiffened cone bay by bay (P_co, P_ℓo, P_no, the inertia
check), and the three heads with their shape limits. It also shows that each cone formula
becomes the cylinder formula as α goes to 0. `tests/test_plugin_s6.py` compares the plugin with
Python for all the shapes.

The rule prints the upper thickness limit of ellipsoidal and torispherical heads as 0.80 D
(6/11.11). Subshape uses the printed value.
