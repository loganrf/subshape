# Pressure housings (S6, first part)

`subshape housing design.sc --depth 300` (and the plugin entry **Pressure housing**) give the
collapse and yield pressures of each housing, the governing one, the allowable pressure (the
least of them divided by a safety factor, default 1.5) and the allowable depth.

**Basis.** The spec takes the numbers from ABS 2024, Rules for Building and Classing Underwater
Vehicles, Systems and Hyperbaric Facilities, Section 6 (D-36). This session cannot read the rule
text, so this first part uses the classical formulas that the rule methods start from. The ABS
criteria (knock-down and safety factors, general instability of ring-stiffened cylinders,
cones) and V-40 (a worked example from the rule) come when the rule text is available. Acrylic
windows (ASME PVHO-1) wait for a copy of that standard (Q-43). Do not use these results alone
for a crewed or high-value housing.

## Housing bodies

Give the body's component the property `subshape.housing`:

| Value | Shape | Measured on the body (UW-84) |
| --- | --- | --- |
| `cylinder` | a tube; axis along the longest side of its box | outer radius, length; wall from the volume of an open tube (the area must agree) |
| `sphere` | a spherical shell | radius; wall from the volume |
| `plate` | a flat round end cap | radius; thickness (the short side) |

A body with the role envelope is a closed body (the outside of a dry space), so its wall cannot
be measured: give `subshape.wall_mm`. Other properties:

| Property | Meaning |
| --- | --- |
| `subshape.wall_mm` | wall or plate thickness, in place of the measured value |
| `subshape.frame_spacing_mm` | ring frame spacing of a cylinder (default: the length) |
| `subshape.edge` | plate edge: `clamped` (default) or `simple` |
| `subshape.material` | `al6061-t6`, `al7075-t6`, `ss316`, `ti-6al-4v`, `pom` (typical values) or `custom` |
| `subshape.yield_mpa`, `subshape.e_gpa`, `subshape.nu` | material values; each replaces the preset value |

The material presets are typical values. Use the values of your supplier.

## Formulas

| Shape | Mode | Formula |
| --- | --- | --- |
| Cylinder | shell yield | p = σy t / R |
| Cylinder | buckling between frames (Windenburg and Trilling) | p = 2.42 E (t/D)^2.5 / ((1 − ν²)^0.75 (L/D − 0.45 (t/D)^0.5)), not less than the long-tube value E/(4(1 − ν²)) (t/R)³ |
| Sphere | shell yield | p = 2 σy t / R |
| Sphere | buckling (Zoelly × knock-down) | p = k · 2 E (t/R)² / √(3(1 − ν²)), k = 0.2 by default |
| Plate | yield, clamped edge | σ = 3 p a² / (4 t²) |
| Plate | yield, simply supported | σ = 3 (3 + ν) p a² / (8 t²) |

R is the mean radius, t the wall, D = 2R, L the bay (frame spacing). The thin-wall formulas
warn above t/R = 0.1. Tests: `tests/test_v40_housing.py` (hand calculations) and
`tests/test_plugin_s6.py` (plugin against Python).
