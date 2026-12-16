# Subshape

Naval architecture of submerged craft (AUVs, ROVs and small submarines) on the exact B-rep of a
SolidCraft assembly.

![Subshape](docs/img/workshop-cover.png)

**Status: skeleton (0.1.0).** This version has one entry, **About Subshape**. The analyses come
in the next releases, in this order:

1. Submerged hydrostatics: volume, centre of buoyancy, net buoyancy, BG, trim and heel at rest,
   righting moments; buoyancy against depth and water density; a Myring hull generator.
2. Drag of the hull and fins, speed for a power, endurance and range from the battery.
3. A 6-DOF model export and a deep OpenFOAM case.
4. Open-frame ROVs, ballast and diving, and pressure housing checks.

Subshape shares its SolidCraft host layer with the Shipshape plugin (surface craft) through
[marinekit](https://github.com/loganrf/marinekit).

Source, issues and the supported SolidCraft versions: <https://github.com/loganrf/subshape>.

**Provenance:** an AI model (Claude, from Anthropic, through Claude Code) writes almost all of the
code, tests and documents. Do not use the results for design approval, class, flag or safety
decisions without an independent check.
