# Drag, speed and endurance

This page tells you how to use the S2 analyses, in the `subshape` command (Python) and in the
plugin. The two use the same methods. The requirement ids (UW-xx) and the validation ids (V-xx)
are in the "Subshape: specification" document.

## 1. What Subshape reads from the design

| Part | How Subshape finds it | What it uses |
| --- | --- | --- |
| Hull | The bodies with the role `envelope` | Wetted area (the measured surface area), length (x), diameter (largest of y and z) |
| Fins | The bodies with the role `fin` | Wetted area; `subshape.fin_tc` (t/c) and `subshape.fin_chord_mm` (mean chord). The Fins entry sets the two properties. Without them: t/c 0.12 and the length of the body in x, with a warning. |
| Appendages | Components with `subshape.cd_area_m2` | A drag area C_D·A (m²) for each component: a mast, a sensor, an antenna, a transponder |

If the design has no `envelope` body, the largest `solid` or `foam` body is the hull, with a warning.

## 2. Methods

Deep submergence: no wave drag. The flow is turbulent.

- Friction (ITTC-1957): C_F = 0.075 / (log10 Re − 2)², Re = V·L/ν.
- Hull (UW-30), Hoerner (Fluid-Dynamic Drag, 1965, chapter 6), on the wetted area S:
  C_D,S = C_F · [1 + 1.5 (D/L)^1.5 + 7 (D/L)³].
- Fins (UW-31), Hoerner, on the wetted area of each fin, Re on the mean chord:
  C_D,S = C_F · [1 + 2 (t/c) + 60 (t/c)⁴].
- Appendages (UW-32): ½ρV²·C_D·A.
- Margin (UW-33): a percent on the sum.
- Sway and heave (UW-34): ½ρ·v|v|·(C_dc·A_p,hull + C_dc,fin·ΣA_p,fin). A_p,hull = S/π (side and
  plan). A fin's planform is S_fin / (2 (1 + 0.2 t/c)); the direction of its span sets the part
  in the side view and the part in the plan view. C_dc = 1.1 (a cylinder in cross-flow) and
  C_dc,fin = 0.56 (the REMUS fins in Prestero 2001) are the defaults.
- Viscosity: Sharqawy, Lienhard and Zubair (2010), with the temperature and salinity of the water
  case. It agrees with the ITTC 7.5-02-01-03 tables within 0.2 %.

Speed and endurance (UW-40 to UW-45). The thrusters and the battery come from marinekit:

- Thruster (UW-41): a table of electrical power and bollard thrust (and rpm). The thrust falls
  linearly with the advance speed to zero at the pitch speed `v_max`. The power at speed is the
  bollard power at the same rpm: on the safe side.
- T200 (UW-42): the Blue Robotics T200 data at 16 V and 20 V is built in. The pitch speed is
  7.5 kn. Your own CSV needs a header with `power_w` (or `power_kw`), `thrust_kgf` (or `thrust_n`,
  `thrust_kn`) and, if you have it, `rpm`. Rows with no forward thrust are not used.
- Speed for a power (UW-40): n·T(V (1 − w), P)·(1 − t) = R(V), at 10, 25, 50, 75 and 100 % of the
  maximum power of one thruster.
- Endurance and range (UW-43): the battery of marinekit (energy, voltage, chemistry, depth of
  discharge, reserve, Peukert exponent, bus efficiency) with the hotel load.
- Best range (UW-45): the speed of the least energy per km.

## 3. Command line

```
subshape drag design.sc --speeds 0.25:3:0.25 --margin 10 --water seawater --out drag.json
subshape performance design.sc --battery-kwh 1.0 --voltage 29.6 --chemistry nmc --hotel 15 \
    --thruster t200-16 --count 1 --speeds 0.25:3:0.25 --out performance.json
```

`--thruster` is `t200-16`, `t200-20` or a CSV file (then give `--v-max` in kn).

## 4. Plugin entries

| Entry | What it does |
| --- | --- |
| **Battery** | Keeps the battery of the design (energy, voltage, chemistry, depth of discharge, reserve, and the other marinekit inputs). Blank values take the chemistry defaults. |
| **Thruster** | Keeps the thrusters: the built-in T200 at 16 V or 20 V, or your table (paste the CSV; rows on new lines or separated by `;`), the count and the pitch speed. |
| **Sub drag** | Drag against speed, and sway and heave drag. A note and the drawing "Subshape drag". It keeps the margin and the cross-flow coefficients for Sub performance. |
| **Sub performance** | Speed, power, endurance and range at each speed, the speed at 10 to 100 % power, and the speed of the least energy per km. A note and the drawing "Subshape speed and endurance". With no battery, it gives the power only. With no thruster, it uses one T200 at 16 V, with a warning. |

**Sub role** sets `subshape.cd_area_m2` on an appendage component.

## 5. Checks

- V-33 (REMUS, Prestero 2001). The Hoerner drag of the bare REMUS hull gives C_D = 0.115 to 0.126
  on the frontal area (0.0285 m²) at 1.0 to 1.5 m/s. The source's own empirical estimates are
  0.11 to 0.13. The tow tank measured 0.267 on the full vehicle, with the transponder and the
  nose pockets. With the fins the model gives 0.135 to 0.148. The difference, about 0.004 m² of
  C_D·A, is the drag of parts that the model does not have: give it as `subshape.cd_area_m2` on
  those parts, or as a margin. Do not expect the bare-hull method to give the drag of a real
  vehicle without them.
- V-34. The endurance of two T200 at 1700 µs (16 V) on a 0.5 kWh battery with a 12 W hotel load
  agrees with a hand calculation from the table within 0.5 %.
