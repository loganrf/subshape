# subshape

**Human Note: This is AI slop, full stop. I started this project to assist with my other personal projects, but do not take it as a polished product or trust it implicitly for any use-case.**

**Provenance:** an AI model (Claude, from Anthropic, through Claude Code) writes almost all of the
code, tests and documents in this repository. Logan gives the requirements and the decisions, and
reviews and merges the pull requests. Do not use the results for design approval, class, flag or
safety decisions without an independent check.

Subshape does naval architecture of submerged craft (AUVs, ROVs and small submarines) on the
exact B-rep of a SolidCraft assembly. [Shipshape](https://github.com/loganrf/shipshape) does
surface craft. Both use the shared host layer in [marinekit](https://github.com/loganrf/marinekit).

**Supported SolidCraft versions:** 0.68, 0.75 and 0.79 (Subshape 0.2.0). Subshape supports at least
one SolidCraft version from each of the last 3 weeks, and at most 3 versions at a time. Each
release has one plugin package for each version. See
[docs/solidcraft-versions.md](docs/solidcraft-versions.md).

**Status (21 Dec 2026): release 0.2.0 has phases S1 to S6 and the PDF report. Subshape is on the [SolidCraft Workshop](https://workshop.solidcraft.io) from 0.2.0 ([docs/workshop.md](docs/workshop.md)).** The `subshape` command makes a Myring hull and
fins, and gives the submerged hydrostatics and the buoyancy against depth
([docs/hydrostatics.md](docs/hydrostatics.md)), and the drag, speed, endurance and range with
thrusters and a battery ([docs/performance.md](docs/performance.md)), the 6-DOF model in the
Fossen form for a simulator ([docs/dof.md](docs/dof.md)), and the thrust allocation and tether drag
of an open-frame ROV ([docs/allocation.md](docs/allocation.md)), pressure housing checks by ABS 2025
Section 6 for cylinders, cones, spheres and dished heads ([docs/housing.md](docs/housing.md)), and ballast tanks, the equilibrium polygon, diving GM,
drop weight and flooding with the ABS 2025 stability criteria ([docs/ballast.md](docs/ballast.md)), and a one-phase OpenFOAM case of the hull and fins with the import of its form factor and lift derivatives ([docs/cfd.md](docs/cfd.md)), and one PDF report of all the results ([docs/report.md](docs/report.md)). The plugin has the same
analyses in the entries **Myring hull**, **Fins**, **Sub role**, **Water**, **Sub hydrostatics**,
**Sub depth**, **Battery**, **Thruster**, **Sub drag**, **Sub performance**, **Thrust allocation**, **Tether**, **Pressure housing**, **Weight item**, **Ballast tank**, **Loading condition**,
**Floodable compartment**, **Hatch**, **Equilibrium polygon**, **Diving**, **Emergency**, **Sub report**, **Sub CFD** and **Sub 6-DOF model** (these three write files to
the folder that you approve for the plugin at install). The plan is in the "Subshape: specification" document: S1 submerged
hydrostatics, S2 drag, speed and endurance (release 0.1.0 of the analyses), S3 the 6-DOF model and the one-phase
OpenFOAM case, S4 open-frame ROVs, ballast and diving, and pressure housings.

## Layout

| Path | What it is |
| --- | --- |
| `src/subshape/` | The Python package (`subshape` command) |
| `plugin/subshape/` | The plugin package folder: `plugin.json`, icons, test cases |
| `plugin/subshape-src/` | The Rust crate of the plugin component. It uses `marinekit-host` for the WIT bindings and the host layer. |
| `plugin/hosts.json`, `hosts.py` | The supported SolidCraft versions |
| `plugin/build.sh`, `package.sh` | Build the component; make one package per SolidCraft version (`package.sh --all`) |
| `solidcraft-workshop.json`, `WORKSHOP.md`, `plugin/workshop.py` | The Workshop listing (not listed yet, [docs/workshop.md](docs/workshop.md)) |

## Install (development)

```
pip install -e '.[test]'
rustup target add wasm32-unknown-unknown   # and install wasm-tools
plugin/build.sh 0.79.0
solidcraft plugin test plugin/subshape --require-cases
python -m pytest -q
```

In SolidCraft, open File > Plugins..., click Install plugin... and select a package from a
release (`subshape-plugin-<version>-solidcraft-<major.minor>.zip`).

