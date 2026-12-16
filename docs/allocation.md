# Open-frame ROV: thrust allocation and tether (S4)

`subshape allocation design.sc` (and the plugin entries **Thrust allocation** and **Tether**)
give, for a craft with more than one thruster:

- the allocation matrix B (6 × n) in the Fossen body frame (x forward, y starboard, z down),
  about the centre of gravity (default) or of buoyancy (UW-44);
- the largest pure force and moment in each direction, + and − (UW-44);
- the speed in each direction (surge, sway, heave, + and −), with the thrust drop with speed;
- the drawing "Subshape thruster layout": plan and side views with the thrust axes, and the
  tables (UW-88);
- the tether drag, its load at the craft and the current that the craft holds (UW-35).

The method and its sources are in `src/subshape/allocation.py` (Python) and
`plugin/subshape-src/src/alloc.rs` (plugin). The two use the same simplex method and give the
same results (`tests/test_plugin_s4.py`).

## Thrusters

Give each thruster component the role `thruster` (entry **Sub role**). Properties:

| Property | Value | Default |
| --- | --- | --- |
| `subshape.thrust_axis` | x,y,z in model axes: the direction of forward thrust | The longest axis of the body, with the sign that points most to +x, +y or +z of the ship (a warning shows it) |
| `subshape.thruster` | `t200-16`, `t200-20` or `design` | `design`: the thruster of the entry **Thruster**, else the T200 at 16 V |
| `subshape.reverse_pct` | reverse thrust, % of forward | The reverse part of the T200 table (77.6 % at 16 V, 74.9 % at 20 V); for a CSV, 100 % with a warning |

The position of a thruster is the centroid of its body.

## Pure force and moment

The largest force in a direction is the most τ_k with the other components of τ = B u at zero,
and each thruster between its reverse and forward limits. An open-frame ROV is stable in roll
and pitch by its weight and buoyancy, so by default (`dofs` 4) roll and pitch are free: the
result also gives the whole τ, with the roll and pitch moments that BG must take. With `dofs` 6
all six components other than τ_k must be zero.

## Speeds

The speed in a direction is where the largest pure force at that speed is equal to the drag. A
thruster's limits drop with the advance speed along its axis (marinekit `Thruster.thrust_at`).
The drag is a C_D·A that you give for the direction (`cd_surge`, `cd_sway`, `cd_heave`, m²), or
else the drag model of **Sub drag** (axial drag for surge, cross-flow drag for sway and heave).
That model is for a streamlined hull: for an open frame, give C_D·A values. The entry warns when
it uses the model.

## Tether

Normal drag on the length in the water, with the current normal to the tether:
D = ½ ρ C_n d L V², C_n = 1.2 (circular cylinder below the critical Reynolds number). The load at
the craft is D/2 (a straight tether held at the top). The current that the craft holds is where
the largest pure surge force (with the thrust drop) is equal to the craft drag plus that load.
This is a first estimate: it does not include the catenary shape, strumming or a current that
changes with depth.

## Validation (V-38)

`tests/test_v38_allocation.py`: a frame of four horizontal thrusters at 45° and two vertical
ones, with forward and reverse limits that are not equal. The matrix and the twelve limits agree
with a hand calculation to 1e-9. The simplex agrees with an enumeration of all the vertices of
small random problems.
