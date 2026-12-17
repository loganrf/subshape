# Ballast, diving and emergency (S5)

`subshape ballast design.sc loading.json` (and the plugin entries **Weight item**, **Ballast tank**,
**Loading condition**, **Floodable compartment**, **Hatch**, **Equilibrium polygon**, **Diving** and
**Emergency**) give the state of each loading condition under water, the equilibrium polygon of the
trim and compensating tanks, GM against the fill of the main ballast tanks, the drop weight and
flooding cases, and the checks of a criteria set (UW-70 to UW-76, UW-88).

The full method is in the docstring of `src/subshape/ballast.py`. In short:

- **Loading data.** The marinekit loading file (as in Shipshape: `items`, `tanks`, `conditions`,
  `compartments`, `downflooding`; t and m). An item is a mass that is not in the design (payload,
  crew); the design's own masses are always on board. A tank has a `kind`: `main`, `trim`,
  `compensating` or `other`. A Subshape box tank is the box itself (a prism); a body tank is a
  closed body with the role `tank`. The tank must be inside a buoyant body: its water is a
  weight, and its volume is in the buoyant volume.
- **Under water** (UW-70). Main tanks are full unless the condition gives their fill. The free
  surface of a part-full tank lowers the effective BG: BG − Σρ·i_t/m in roll, BG − Σρ·i_l/m in pitch.
- **Equilibrium polygon** (UW-71). A condition needs the ballast b = ρ∇ − m and the moment
  M = ρ∇(x_B − x_r) − m(x_G − x_r). The trim and compensating tanks give the polygon (a zonotope)
  Σ cᵢ·[0, 1]·(1, xᵢ − x_r). A point in the polygon can be balanced; the result gives the fills that
  do it with the least water. The x of a tank's water is the x of its full centroid (exact for a
  tank with vertical ends).
- **Diving** (UW-72). The main tanks fill in steps from empty. At each step the craft floats
  (marinekit equilibrium, free trim and heel) and GM = GM(waterplane) − Σρ·i_t/Δ; when the mass is
  more than ρ∇ the craft is under water and the value is the effective BG.
- **Emergency** (UW-73, UW-74). The drop-weight bodies go (mass and volume). Each compartment in
  turn floods (permeability μ, added-weight method: the envelope keeps its volume); the result
  gives net buoyancy, BG, heel and trim, then the same with the drop weight released.
- **Criteria** (UW-75, UW-76). A set is JSON: `{"name", "checks": [{"id", "text", "kind", ...}]}`
  with the kinds `gb`, `gb_emergency`, `surface_after_drop`, `surface_flooded`, `gm_surface`,
  `coaming` and `roll`. Built in: `abs-submersible` (ABS UWVS 2025 11/31.7, 11/31.9 with
  GB_min = max(51 mm, n·w·N·d/(W·tan α)), 11/31.11 one half of it, 11/31.5 i)) and `abs-auv`
  (19/19 and 19/21). 19/19 gives no number: the set asks for BG and GM more than 0. 11/31.7 gives
  sea states, not a roll angle: give the roll that you expect (`--roll`, field "Roll in the design
  sea state").

## Validation

V-39 (`tests/test_v39_ballast.py`): a box submarine 4 × 1 × 1 m with two trim tanks, a
compensating tank and a main tank, three conditions. Ballast, moment and the polygon corners
agree with the hand calculation to 1e-6. Also: box and body tank fills (i_t, i_l), the free
surface, GM on the surface (KB + BM − KG − FSM/Δ) at each main tank fill, drop weight and a
flooded box compartment, and the ABS formula. `tests/test_plugin_s5.py` checks the plugin against
the Python package.

## Limits

- A part-full **body** tank in the plugin gives the roll free surface only; the Python command
  also gives the pitch one (the result says so). Box tanks give both everywhere.
- Openings (role `opening`) are not cut from the hull on the surface (diving).
- The ascent rate (11/31.5 i) asks for the normal ascent rate) is not computed: the check asks for
  net buoyancy more than 0.
- The PDF report of all results (UW-89) is not in yet.

## Plugin

The equilibrium-polygon, diving and emergency entries are long jobs (they make many cuts). They
make the drawings "Subshape equilibrium polygon" and "Subshape diving".
