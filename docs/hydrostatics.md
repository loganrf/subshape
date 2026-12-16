# Submerged hydrostatics and the buoyancy budget

This page tells you how to use the S1 analyses, in the plugin and in the `subshape` command
(Python). The two use the same methods. The tests compare their results. The requirement ids (UW-xx) and the validation ids (V-xx) are in the
"Subshape: specification" document.

## 1. Set the roles

Subshape reads the component property `subshape.role`. If a component has no such property,
Subshape reads `shipshape.role`. A component with no role gets the role of its parent.

| Role | Buoyancy | Mass |
| --- | --- | --- |
| `solid` | Its own volume | From its material |
| `envelope` | Its own volume | None. Put the contents in `mass-item` components. |
| `foam` | Its own volume, less compression at depth | From its material |
| `opening` | Removes its volume (a flooded space in an envelope) | None |
| `mass-item` | None | `shipshape.mass_kg` at `shipshape.cg_mm` (x,y,z in mm, component axes) |
| `thruster`, `fin`, `drop-weight` | Its own volume | From its material |
| `tank` | None | From the loading condition (phase S5) |
| `ignore` | None | None |

The Shipshape roles `weight` and `appendage` become `solid`. The role `windage` becomes `ignore`.

A closed body with no role is `solid`. You get a warning. An open body with no role is not used.

Do not put a `solid` body inside an `envelope` body. Its volume then counts two times. Give the
contents of a housing the role `mass-item`.

Set these properties for the depth budget:

| Property | Role | Value |
| --- | --- | --- |
| `subshape.foam_bulk_modulus_mpa` | `foam` | Bulk modulus K, MPa (from the data sheet) |
| `subshape.foam_uptake_pct` | `foam` | Water uptake at the rated depth, percent of the volume |
| `subshape.housing_mm3_per_mpa` | `envelope` | Loss of volume with pressure, mm³ per MPa |

## 2. Make a hull (optional)

```
subshape myring --save auv.sc                       # REMUS 100 hull
subshape myring --save auv.sc --a 200 --b 900 --c 600 --d 200 --n 2 --theta 22
subshape myring --save auv.sc --fins '{"span": 80, "root_chord": 100, "tip_chord": 60, "x": 150, "sweep": 20}'
```

The hull is a Myring body of revolution (UW-01). The nose points to +X. The tail ends at x = 0.
The hull is in the component "Hull" with the role `envelope`. The design parameters `myring_a`,
`myring_b`, `myring_c`, `myring_d`, `myring_n` and `myring_theta` control it. If you change a
parameter, the hull changes. You do not have to run the command again (UW-02).

The fins (UW-03) are NACA 00xx sections, lofted from the root chord to the tip chord, in the
component "Fins" with the role `fin`:

| Key | Meaning |
| --- | --- |
| `span` | mm, from the hull surface at the root quarter chord to the tip |
| `root_chord`, `tip_chord` | mm |
| `x` | mm, the leading edge of the root, from the aft end |
| `sweep` | degrees, the leading edge (default 0) |
| `thickness` | t/c (default 0.12) |
| `layout` | `cruciform` (top, sides, bottom) or `x` (turned 45°) |

Subshape cuts the fins with the hull, so no volume counts two times. The fins are not
parametric. To change them, delete them and run the command again.

You can analyse any closed assembly (UW-04). The generator is only a start.

## 3. Submerged state

```
subshape hydro auv.sc --out hydro.json
subshape hydro auv.sc --water fresh --band 0,3
subshape hydro auv.sc --water 34.5,4 --depth 300     # S (g/kg) and T (°C), density at 300 m
```

The result gives:

- ∇ (m³) and the centre of buoyancy B (UW-10);
- the mass and the centre of gravity G (UW-11);
- the net buoyancy F_B − W in N, in kg and in percent of the mass. You get a warning if it is
  outside the band (default 0 to +2 %, a design target, not a rule) (UW-12);
- BG (z_B − z_G), the vector B − G, and the heel and trim at rest (UW-13);
- the righting moment from 0 to 180°, the same in roll and in pitch (UW-14);
- the advice (UW-15): the ballast mass and the x, y position that put G below B and the net
  buoyancy at the middle of the band; the shift of mass (kg·m) that is necessary when the
  ballast is too small; the foam volume when the craft is too heavy.

The exit code is 1 if G is not below B. Then the craft turns over under water.

Signs: x forward from the aft end, y to port, z up from the lowest point of the buoyant bodies.
Heel is positive when the starboard side goes down. Trim is positive when the bow goes down.
`axis_z` is the height of the middle of the buoyant bodies (the hull axis of a body of
revolution).

The surfaced state (UW-16) is not in S1a. It uses the free-floating equilibrium of Shipshape,
which moves to marinekit in Shipshape 0.8.0.

## 4. Buoyancy against depth

```
subshape depth auv.sc --depths 0:300:25 --out depth.csv
subshape depth auv.sc --water seawater --depths 0,100,1000 --rated 1000
```

The default is two water cases, fresh water and seawater, so the table shows both (UW-24). The
plot comes in step S1c.

At each depth (UW-20 to UW-23):

- the pressure is the integral of ρ·g down the water column, with ρ from TEOS-10 at each step;
- a foam body loses the volume V₀·p/K. It takes up water, linear in pressure, to its uptake at
  the rated depth (default: the deepest depth). The water counts as mass at the foam centroid;
- an envelope loses the volume C·p;
- other bodies are rigid.

## 5. Water cases

```
subshape water --water seawater --depths 0:1000:100
```

A water case is an Absolute Salinity S (g/kg) and a temperature T (°C), the same at all depths.
The presets are `fresh` (S 0, T 15 °C) and `seawater` (S 35.16504 g/kg, which is Practical
Salinity 35, T 15 °C). Density comes from TEOS-10 (the `gsw` package). The ITTC 2011 tables use
the same seawater formulation, so the surface values agree with them. All forces use
g = 9.80665 m/s².

## Plugin entries

| Entry | Use | Python |
| --- | --- | --- |
| **Myring hull** (`myring-hull`) | Section 2, the hull | `subshape myring` |
| **Fins** (`fins`) | Section 2, the fins. "Hull radius from the Myring parameters" uses `myring_*` for the root; else the hull's bounding box | `subshape myring --fins` |
| **Sub role** (`sub-role`) | Section 1: the role and the properties of a component. An empty value removes a property | component properties |
| **Water** (`water`) | Section 5: the water case of the design (kept in the design) | `--water` |
| **Sub hydrostatics** (`sub-hydro`) | Section 3. The result goes in the note "Subshape: submerged state" | `subshape hydro` |
| **Sub depth** (`sub-depth`) | Section 4. The table goes in the note "Subshape: buoyancy against depth" | `subshape depth` |

Sub hydrostatics makes the drawing "Subshape submerged state": the summary table, the righting
moment from 0 to 180°, and a side view with B and G. Sub depth makes the drawing "Subshape
buoyancy against depth": net buoyancy and trim against depth (one curve for each water case) and
the table (UW-24). Clear "Make the drawing" to skip it. A new run replaces the drawing.

In the analysis entries, "Water" is `design` (the case of the entry Water, else seawater),
`fresh` or `seawater`. Sub depth also has `both` (fresh water and seawater, the default).

The plugin cannot load `gsw`. It carries a TEOS-10 table of ρ(S, T, p) that the Python package
makes (`python -m subshape.water > plugin/subshape-src/src/water_table.rs`): S 0 to 45 g/kg,
T −2 to 40 °C, p 0 to 7000 dbar. The interpolated density is within 2 × 10⁻⁵ of `gsw`. The
plugin accepts depths to 6500 m.

## Validation

| Id | Case | Test |
| --- | --- | --- |
| V-30 | Sphere and capped cylinder with G offset | `tests/test_v30_submerged.py` |
| V-31 | REMUS Myring hull against a numerical integral | `tests/test_v31_myring.py` |
| V-32 | Foam block and housing at 100 m and 1000 m against a hand calculation with gsw | `tests/test_v32_depth.py` |
