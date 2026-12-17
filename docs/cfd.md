# OpenFOAM case of a deep craft (S3a)

Spec: UW-50 to UW-53. Python: `subshape.cfd`, commands `cfd-case` and `cfd-import`. Plugin: entry
**Sub CFD** (`sub-cfd`), steps `case` and `import`.

## The case

- Solver: openfoam.org 13, `foamRun` with `incompressibleFluid`, steady (SIMPLE), k-omega SST,
  `nutUSpaldingWallFunction` on the hull. One phase: the craft is deep, so there is no free surface.
- Geometry: the hull and fin bodies (the drag model's bodies) as one STL, in m.
- Case frame: x forward, y to port, z up, with the origin at B (the centre of the buoyant volume).
  The forces function takes moments about B (`CofR (0 0 0)`).
- Domain: a box from 4 L astern of the tail to 1.5 L ahead of the nose, and 1.5 L to each side,
  with one patch `farField` (`freestreamVelocity`, `freestreamPressure`). Background cubes of
  L / cells (default 12). snappyHexMesh: surface level 4 to 5, a near box at level 2, a wake box
  at level 1, 3 layers.
- Inflow: k from 0.5 % intensity, omega = 10 V / L.
- Runs: one run for each speed at alpha = beta = 0; one run for each (alpha, beta) pair at the
  design speed (default: the highest speed); with the mesh study, a coarse mesh (cells / sqrt 2)
  and a fine mesh (cells x sqrt 2) at the design speed. The runs share their mesh folder.
- Run `./Allrun` in the case folder with the OpenFOAM environment loaded. Each run copies its
  forces to `forces.dat`.

## The import

- Forces: the mean of the last 10 % of the iterations. The note tells you when the drag changes
  more than 2 % over these iterations, or when a run did not finish.
- Each run: the force and moment in the case frame and in the Fossen body frame (x forward,
  y starboard, z down, about B), the drag along the flow, the lift, C_T = drag / (0.5 rho V^2 S),
  C_F (ITTC-1957) and the form factor 1 + k = C_T / C_F.
- Derivatives: 1 + k is the mean of the runs at alpha = beta = 0 on the base mesh. Z_uw and M_uw
  are the least-squares slopes (through 0) of Z and M against u w for the runs with alpha only;
  Y_uv and N_uv the same against u v for the runs with beta only. Give two or more angles on each
  side for a good slope, for example `4,0; 8,0; 0,4; 0,8`.
- Mesh study: C_T on the three meshes at the design speed, as Shipshape (ITTC 7.5-03-01-01).

## Use of the results

- The plugin keeps the derivatives (`cfd` in the plugin data). **Sub drag**, **Sub performance**
  and **Sub 6-DOF model** use them unless you set *Use the CFD results* off. In Python, give the
  `cfd-import --out` file to `drag`, `performance` and `dof` with `--cfd`.
- Drag: the hull and the fins together get C_F (1 + k) on their wetted area, in place of Hoerner's
  hull and fin form factors. Appendages (C_D A) and the margin stay.
- 6-DOF model: Z_uw, M_uw, Y_uv and N_uv of the CFD (hull and fins together) replace the
  empirical body and fin lift. The moments move from B to the origin of the model. X_uu comes
  from the drag above. The fin control terms (Z_uuds and the others) stay empirical.

## Trial run (REMUS bare hull)

The case runs end to end in openfoam.org 11 (Docker image `openfoam/openfoam11-paraview510:11`,
4 processors). REMUS Myring hull (L 1.386 m, D 0.191 m), seawater, 1.5 m/s, and alpha 4 degrees:

| Background cells per L | Cells | 1 + k | C_D (frontal) | Z_uw kg/m | M_uw kg | Time |
| --- | --- | --- | --- | --- | --- | --- |
| 8 | 94 549 | 1.039 | 0.108 | -13.0 | 22.3 | 45 s |
| 12 (default) | 221 713 | 1.053 | 0.111 | -11.6 | 22.7 | 2.5 min |

C_D 0.111 is in the band of Prestero's (2001) empirical bare-hull estimates, 0.11 to 0.13 (V-33).
SIMPLE converges in about 250 iterations. Hoerner's form factor for this L/D is 1.095. The trial
found one error, now fixed: openfoam.org 11 needs `searchableBox` for the refinement boxes.

## V-36: SUBOFF bare hull (AFF-1)

Geometry: `subshape.suboff` (Groves, Huang and Chang 1989): L 4.356 m, D 0.508 m, S 5.986 m².
Fresh water, rho 998.2 kg/m³, nu 1.004e-6 m²/s (20 °C; the report does not give the tank
temperature). openfoam.org 11, the default case (12 background cells per L, surface level 4 to 5,
3 layers, 214k cells), 4 processors, about 4 minutes for each speed.

Tank data: Liu and Huang (1998), CRDKNSWC/HD-1298-11 (DTIC ADA359226), Table 14, configuration 1
(bare hull, DTMB model 5470, tripwire at 5 % of the length).

| Speed kn | Tank N | CFD N | Difference | C_T x 1000 (CFD) | 1 + k (CFD) |
| --- | --- | --- | --- | --- | --- |
| 5.92 | 87.40 | 85.7 | -1.9 % | 3.09 | 1.082 |
| 10.00 | 242.2 | 227.5 | -6.1 % | 2.88 | 1.098 |
| 11.84 | 332.9 | 311.9 | -6.3 % | 2.81 | 1.103 |
| 13.92 | 451.5 | 421.5 | -6.6 % | 2.75 | 1.107 |
| 16.00 | 576.9 | 546.9 | -5.2 % | 2.70 | 1.111 |
| 17.99 | 697.0 | 681.2 | -2.3 % | 2.66 | 1.115 |

**V-36 is met** with a band of 10 %: the CFD is 4.7 % low on average. Part of the difference can
be the tripwire (not modelled) and the water temperature (colder water gives more drag).
`tests/test_v36_cfd.py` checks the kept import (`tests/data/v36_suboff_openfoam11.json`) against
the table; CI does not run OpenFOAM.

Mesh study at 6.096 m/s: coarse 106k cells 340.3 N, medium 214k cells 312.4 N, fine 491k cells
304.8 N; monotonic convergence (R 0.27). A finer surface (level 5 to 6, 5 layers, 583k cells) gives
310.6 N. So a finer mesh does not close the gap.

Note: the tank values that papers often quote for "SUBOFF" (102.3 N to 821.1 N) are configuration 8,
the fully appended model, in the same table.

## Not done yet

- A run in openfoam.org 13: not tested here (no image). The dictionaries are the same as
  Shipshape's (also tested on 11 only).
- The import is checked with forces made from known derivatives
  (`tests/test_v36_cfd.py`), and the plugin against Python (`tests/test_plugin_s3a.py`).
- Rotating-arm runs (Y_ur, N_ur, Z_uq, M_uq) and propeller models.
