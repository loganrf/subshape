# Subshape

Naval architecture of submerged craft (AUVs, ROVs and small submarines) on the exact B-rep of a
SolidCraft assembly.

![Subshape](docs/img/workshop-cover.png)

## What it does

Subshape has 25 entries. Each analysis writes a design note, and most make a drawing.

| Area | Entries | What you get |
|---|---|---|
| Hull and roles | **Myring hull**, **Fins**, **Sub role**, **Water** | A Myring hull of revolution and NACA fins from parameters. The role of each component under water (solid, envelope, foam, opening, mass item, thruster, fin, drop weight, tank). The water case by TEOS-10. |
| Submerged hydrostatics | **Sub hydrostatics**, **Sub depth** | Volume, centre of buoyancy, net buoyancy, BG, heel and trim at rest, righting moment, ballast and foam advice. Net buoyancy, heel and trim against depth, with foam and housing compression. |
| Drag and endurance | **Battery**, **Thruster**, **Sub drag**, **Sub performance** | Drag against speed (ITTC-1957 and Hoerner form factors), cross-flow drag, speed for a power, endurance and range from the battery. Blue Robotics T200 data is built in, or you paste your own thruster table. |
| Open-frame ROVs | **Thrust allocation**, **Tether** | The thruster allocation matrix, the largest pure force and moment in each direction, the speed in each direction, and the tether drag in a current. |
| Pressure housings | **Pressure housing** | Allowable pressure and depth of cylinders and cones with ring frames, spheres and dished heads (ABS 2025 Section 6), and flat end caps. |
| Ballast and diving | **Weight item**, **Ballast tank**, **Loading condition**, **Floodable compartment**, **Hatch**, **Equilibrium polygon**, **Diving**, **Emergency** | Tanks and conditions, the equilibrium polygon of the trim and compensating tanks, GM from surfaced to dived, drop weight and flooding, and the ABS stability criteria (UWVS 2025 11/31 and 19/19). |
| Models and files | **Sub 6-DOF model**, **Sub CFD (OpenFOAM)**, **Sub report (PDF)** | A 6-DOF model in the Fossen form for a simulator (JSON and YAML), a one-phase OpenFOAM case of the hull and fins and the import of its results, and one PDF report of all the results. |
| Help | **About Subshape** | A design note about the plugin. |

The last three entries in "Models and files" write files to the folder that you approve for the
plugin when you install it.

## Validation checks

| Check | Source | Result |
|---|---|---|
| Submerged hydrostatics (V-30, V-31) | Sphere, capped cylinder and the REMUS Myring hull against exact values and a numerical integral | Agrees |
| Panel method added mass (V-35) | Sphere and 6:1 spheroid, exact values | Within 3 % |
| Drag of the REMUS 100 hull (V-33) | Prestero (2001) | Bare hull C_D inside the published empirical band (0.11 to 0.13) |
| 6-DOF terms of the REMUS 100 (V-37) | Prestero (2001) | Z_ẇ −30.7 kg against −35.5 kg; Y_v\|v\| −133 kg/m against −131 kg/m |
| SUBOFF bare hull resistance by the OpenFOAM case (V-36, openfoam.org 11) | DTMB tow tank, Liu and Huang (1998) | 2 to 7 % low |

The details are in the documents in the repository.

## Limits

- SolidCraft gives a plugin a maximum of 32 entries. Subshape uses 25.
- The OpenFOAM case is tested in openfoam.org 11 only.
- Subshape does not yet do the full surfaced state, the ascent rate, or windows (PVHO-1).

Subshape shares its SolidCraft host layer with the Shipshape plugin (surface craft) through
[marinekit](https://github.com/loganrf/marinekit).

Source, issues, documents and the supported SolidCraft versions:
<https://github.com/loganrf/subshape>.

**Provenance:** an AI model (Claude, from Anthropic, through Claude Code) writes almost all of the
code, tests and documents. Do not use the results for design approval, class, flag or safety
decisions without an independent check.
