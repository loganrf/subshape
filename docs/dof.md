# 6-DOF model (Fossen form)

`subshape dof design.sc --out model.json --yaml model.yaml` writes the model of the craft for a
simulator or a controller:

    M ν̇ + C(ν) ν + D(ν) ν + g(η) = τ,   M = M_RB + M_A

The requirement ids (UW-60 to UW-64) and the validation ids (V-35, V-37) are in the "Subshape:
specification" document. The methods and their sources are in `src/subshape/dof.py` and
`src/subshape/panel.py`.

## Frame

The body frame of Fossen: x forward, y to starboard, z down. The origin O is the centre of
buoyancy (`--ref cb`, the default) or the centre of gravity (`--ref cg`). `origin_ship_m` gives O
in the Subshape ship frame (x forward from the aft end, y to port, z up).

## What the file has

| Key | What it is |
| --- | --- |
| `M_RB` | Rigid-body mass matrix about O (Fossen eq. 3.44). Material bodies have their exact inertia; a mass item is a point mass. |
| `M_A` | Added mass. The hull (role `envelope`): a source panel method (Hess and Smith). Each fin: a flat plate in strips. |
| `M` | M_RB + M_A |
| `D_linear` | Zero. The lift terms give the linear forces. |
| `D_quadratic` | X_u\|u\| from the drag at the reference speed; Y_v\|v\|, Z_w\|w\|, M_q\|q\|, N_r\|r\| from the cross-flow drag of the hull panels and the fins; K_p\|p\| from the fins. |
| `lift` | Body lift (Hoerner) and fin lift (C_Lα from the effective aspect ratio), and the rudder and stern-plane terms, as in Prestero 2001. |
| `coefficients` | The same values with the usual names (X_udot, Y_vv, Y_uv, Y_uudr ...), in the body frame. |
| `W`, `B`, `r_g`, `r_b` | For g(η). |

C(ν) is not in the file: it follows from M_RB and M_A (Fossen 2011, eq. 3.57 and 6.43).

## Accuracy

- Panel method (V-35): sphere and 6:1 spheroid within 3 % of the exact values (about 1 to 3 %
  high at 500 to 3000 panels). The spec target was 2 %; flat constant-source panels converge
  slowly. Use `--panels` for a finer hull.
- REMUS (V-37, Prestero 2001): Z_ẇ −30.7 kg (Prestero −35.5 kg), Y_v|v| −133 kg/m (−131),
  M_q|q| −8.7 kg·m² (−9.40), fin C_Lα formula 3.12. Prestero's X_u̇ (−0.93 kg) is for a
  spheroid of the same length and diameter; the panel method on the fuller Myring hull gives
  about −1.5 kg.

## Plugin entry

The entry **Sub 6-DOF model** (`dof-model`) makes the same model in SolidCraft. Fields: water and
depth, reference speed, origin (`cb` or `cg`), the approximate number of hull panels (200 to 2000;
the plugin keeps the solve inside the host time limit), the drag margin and a file name. It writes
`NAME.json` and `NAME.yaml` to the folder grant `exports` (the folder that you approve when you
install the plugin), keeps its settings in the design (`dof`), and shows a design note.

The plugin meshes the hull bodies at a tolerance of D/100 and refines the panels to the panel
size, as the Python package does. The plugin solves with GMRES; the Python package solves the full
matrix. Added-mass terms agree within 3 %, and the other terms within 0.1 %
(`tests/test_plugin_s3.py`).
