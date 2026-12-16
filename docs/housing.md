# Pressure housings (S6)

`subshape housing design.sc --depth 300` (and the plugin entry **Pressure housing**) give, for
each housing, the limit pressure of each failure mode, the allowable pressure P_all, the
allowable depth, and the result at the design depth.

**Basis.** Cylinders and spheres follow ABS, Rules for Building and Classing Underwater
Vehicles, Systems and Hyperbaric Facilities, 2025, Section 6: 6/9 (cylinders under external
pressure) and 6/11 (spheres and hemispherical heads). Each mode has the rule's usage factor η,
and P_all is the least η · P_limit. Flat end caps are not in Section 6: they use plate formulas
with a safety factor (default 1.5). Not yet in: cones (6/10), ellipsoidal and torispherical heads
(6/11.7, 6/11.9), acrylic windows (Section 7, ASME PVHO-1; Q-43), fatigue (6/5), non-pressure
loads (6/2), and the out-of-roundness checks of Section 5. A crewed or classed housing needs the
full rule and ABS review.

The full formulas, with the clause of each, are in the docstring of `src/subshape/housing.py`.
One note: 6/9.5.2 prints a "+" between the two factors of P_ℓ; the product is used, as it is the
formula that has the units of a pressure.

## Housing bodies

Give the body's component the property `subshape.housing`:

| Value | Shape | Measured on the body (UW-84) |
| --- | --- | --- |
| `cylinder` | a tube; axis along the longest side of its box | outer radius, length; wall from the volume of an open tube (the area must agree) |
| `sphere` | a spherical shell or hemispherical head | radius; wall from the volume |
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
| `subshape.material` | `al6061-t6`, `al7075-t6`, `ss316`, `ti-6al-4v`, `pom` (typical values) or `custom` |
| `subshape.yield_mpa`, `subshape.e_gpa`, `subshape.nu` | material values; each replaces the preset value |

Section 6 uses the specified minimum yield. The presets are typical values: give the values of
your material.

With no frames, the cylinder is unstiffened (6/9.7: F = 0, L = L_c). A frame spacing with no
frame size makes the frames heavy supports: L_c = the spacing, with a warning.

## Modes and checks

| Shape | Mode or check | Clause | η |
| --- | --- | --- | --- |
| Cylinder | inter-stiffener limit P_c (P_m, P_y, F) | 6/9.5.1, 6/9.7 | 0.80 |
| Cylinder with frames | longitudinal yield at frames P_ℓ | 6/9.5.2 | 0.67 |
| Cylinder with frames | overall buckling P_n, least over n ≥ 2 lobes | 6/9.13 | 0.50 |
| Cylinder with frames | frame stress P_t (out-of-roundness δ = 0.005 R) | 6/9.15.1(a) | 0.50 |
| Cylinder with frames | tripping σ_T > σy; flat bar h/t_w ≤ 0.3√(E/σy); inertia I ≥ P D_o L_s R_s²/(6Eη) | 6/9.15.1(b) to (d) | |
| Sphere | limit P_cs from P_ys and P_es | 6/11.3, 6/11.5 | 0.67 |
| Sphere | 0.0002 D ≤ t ≤ 0.16 D | 6/11.11 | |
| Plate | yield at the clamped edge or the centre | Timoshenko, Roark | 1/safety |

Frames are taken as flat bars with an effective shell length L_e = min(1.5√(Rt), 0.75 L_s).
The frame checks use the design pressure (the water pressure at the design depth).

## Validation

V-40: the rule has no worked example, so `tests/test_v40_housing.py` computes each step of 6/9
by hand for a ring-stiffened cylinder (section properties, shell parameters, P_c, P_ℓ, P_n, P_t
from its quadratic, the frame checks), an unstiffened cylinder, spheres on both sides of
P_es/P_ys = 1, and plates. `tests/test_plugin_s6.py` compares the plugin with Python.
