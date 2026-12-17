"""A one-phase OpenFOAM case for a submerged hull (spec UW-50 to UW-53), and the import of its results.

The case is for openfoam.org 13 (also 11 and 12): the solver module ``incompressibleFluid`` of
``foamRun``, steady (SIMPLE), k-ω SST with wall functions (Spalding's law, as Shipshape found best).
The craft is deep: there is no free surface.

- The case frame is Subshape's ship frame (x forward, y to port, z up) with its origin at the
  centre of buoyancy B. The hull is fixed; the water flows past it.
- A run has a speed V, an angle of attack α and a drift angle β (Fossen's definitions:
  u = V cos α cos β, v = V sin β, w = V sin α cos β in the body frame, z down). The water
  velocity in the case frame is U = V·(−cos α cos β, sin β, sin α cos β): α > 0 is nose up, β > 0
  is the craft going to starboard.
- The domain is a box: 1.5 L ahead of the nose, 4 L astern of the tail, 1.5 L to the sides, above
  and below. All six faces are one patch ``farField`` with free-stream conditions, so the same
  mesh serves every angle. The background mesh has cubes of size h0 = L / n; snappyHexMesh
  refines a box near the hull (level 2), a wake box (level 1) and the hull surface, and adds 3
  layers.
- One mesh for all the runs. The mesh study (UW-53) adds a coarse and a fine mesh (h0 ratio √2,
  as Shipshape CF-09) and runs the design speed at α = β = 0 on them.

Import (UW-52): the forces and moments (about B) of each run, averaged over the last 10 % of the
iterations, in the ship frame and in Fossen's body frame (X, Y, Z, K, M, N), and:

- the form factor (1 + k) = C_T / C_F,ITTC of the runs at α = β = 0 (mean), with C_T on the wetted
  area of the meshed bodies. :class:`subshape.drag.DragModel` takes it (``cfd_form_factor``) in
  place of Hoerner's hull and fin form factors (UW-30);
- the linear lift and moment derivatives Z_uw, M_uw (from the runs with α ≠ 0, β = 0) and Y_uv,
  N_uv (from β ≠ 0, α = 0): a least-squares line through 0 of Z against u·w and so on. They
  replace the body and fin lift of :mod:`subshape.dof` (UW-61, UW-63).

The plugin entry ``sub-cfd`` (step case or import) writes and reads the same files.
Results are not from approved software. Check them before design use.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np
from marinekit.cfd import AVERAGE, fmt, read_forces, stl_ascii, vec, write_case

FORMAT = "subshape-openfoam/1"
#: The mesh study: background cells per length of the coarse and fine meshes, relative to the base.
STUDY = (("coarse", 1 / math.sqrt(2)), ("fine", math.sqrt(2)))
#: The domain, in hull lengths: ahead of the nose, astern of the tail, to each side (y and z).
FWD, AFT, SIDE = 1.5, 4.0, 1.5
#: Free-stream turbulence intensity (a towing tank) and ω = OMEGA_V·V/L (Menter's guide).
INTENSITY = 0.005
OMEGA_V = 10.0
T3 = np.diag([1.0, -1.0, -1.0])


def header(cls: str, obj: str, location: str = "") -> str:
    loc = f"    location    \"{location}\";\n" if location else ""
    return ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
            "  Written by Subshape for openfoam.org 13 (foamRun, incompressibleFluid)\n"
            "\\*---------------------------------------------------------------------------*/\n"
            f"FoamFile\n{{\n    format      ascii;\n    class       {cls};\n{loc}    object      {obj};\n}}\n\n")


SURFACE_FEATURES = (header("dictionary", "surfaceFeaturesDict", "system") +
                    "surfaces (\"hull.stl\");\n\nincludedAngle   150;\n\nsubsetFeatures\n{\n"
                    "    nonManifoldEdges yes;\n    openEdges       yes;\n}\n")


def decompose(n: int) -> str:
    return header("dictionary", "decomposeParDict", "system") + f"numberOfSubdomains {n};\n\nmethod          scotch;\n"


def mesh_control() -> str:
    return (header("dictionary", "controlDict", "system") +
            "solver          incompressibleFluid;\n\nstartFrom       startTime;\n\n"
            "startTime       0;\n\nstopAt          endTime;\n\nendTime         1;\n\ndeltaT          1;\n\n"
            "writeControl    timeStep;\n\nwriteInterval   1;\n\nwriteFormat     ascii;\n\n"
            "writePrecision  8;\n\ntimeFormat      general;\n\nrunTimeModifiable false;\n")


def water_velocity(speed: float, alpha_deg: float, beta_deg: float) -> list[float]:
    """The water velocity (m/s, case frame) for the craft at a speed, angle of attack and drift."""
    a, b = math.radians(alpha_deg), math.radians(beta_deg)
    return [-speed * math.cos(a) * math.cos(b), speed * math.sin(b), speed * math.sin(a) * math.cos(b)]


@dataclass
class Setup:
    """The inputs of the case (m, m², m³, kg/m³, m²/s, m/s, degrees)."""

    name: str
    L: float                    # hull length
    D: float                    # hull diameter
    S: float                    # wetted area of the meshed bodies
    x_nose: float               # case frame (origin at B)
    x_tail: float
    rho: float
    nu: float
    speeds: list[float]
    angles: list[list[float]] = field(default_factory=list)   # [α, β] pairs, at the design speed
    design_speed: float | None = None
    cells: float = 12.0         # background cubes per hull length
    surface_level: list[int] = field(default_factory=lambda: [4, 5])
    layers: int = 3
    iterations: int = 1500
    processors: int = 1
    mesh_study: bool = False
    water: str = ""
    volume: float = 0.0
    bodies: list[str] = field(default_factory=list)

    def check(self) -> None:
        if not (self.L > 0 and self.D > 0 and self.S > 0):
            raise ValueError("the hull needs a length, a diameter and a wetted area above 0")
        if not self.speeds or any(v <= 0 for v in self.speeds):
            raise ValueError("give one or more speeds above 0")
        for a, b in self.angles:
            if not (-30 <= a <= 30 and -30 <= b <= 30):
                raise ValueError("angles of attack and drift must be from -30 to 30 degrees")
        if not 4 <= self.cells <= 100:
            raise ValueError("background cells per length must be from 4 to 100")
        if not 1 <= self.processors <= 1024:
            raise ValueError("processors must be from 1 to 1024")
        if not 50 <= self.iterations <= 100000:
            raise ValueError("iterations must be from 50 to 100000")

    @property
    def v_design(self) -> float:
        return self.design_speed if self.design_speed else max(self.speeds)


@dataclass
class Domain:
    lo: list[float]
    hi: list[float]
    n: list[int]


def domain(s: Setup, cells: float) -> Domain:
    h0 = s.L / cells
    lo = [s.x_tail - AFT * s.L, -SIDE * s.L, -SIDE * s.L]
    hi = [s.x_nose + FWD * s.L, SIDE * s.L, SIDE * s.L]
    n = [max(2, int(math.ceil((hi[k] - lo[k]) / h0))) for k in range(3)]
    return Domain(lo, hi, n)


def block_mesh(d: Domain) -> str:
    (x0, y0, z0), (x1, y1, z1) = d.lo, d.hi
    pts = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0), (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
    return (header("dictionary", "blockMeshDict", "system") + "convertToMeters 1;\n\nvertices\n(\n" +
            "".join(f"    {vec(p)}\n" for p in pts) + ");\n\nblocks\n(\n" +
            f"    hex (0 1 2 3 4 5 6 7) ({d.n[0]} {d.n[1]} {d.n[2]}) simpleGrading (1 1 1)\n);\n\n"
            "boundary\n(\n    farField\n    {\n        type patch;\n        faces\n        (\n"
            "            (0 4 7 3)\n            (1 2 6 5)\n            (0 1 5 4)\n            (3 7 6 2)\n"
            "            (0 3 2 1)\n            (4 5 6 7)\n        );\n    }\n);\n")


def snappy(s: Setup, d: Domain) -> str:
    r = 0.75 * s.D
    near = ([s.x_tail - 0.1 * s.L, -r, -r], [s.x_nose + 0.1 * s.L, r, r])
    wake = ([s.x_tail - 1.0 * s.L, -1.5 * s.D, -1.5 * s.D], [s.x_nose + 0.2 * s.L, 1.5 * s.D, 1.5 * s.D])
    lo, hi = s.surface_level
    # A point in the water: near a corner of the domain.
    inside = [d.lo[k] + 0.37 * (d.hi[k] - d.lo[k]) / d.n[k] * 3 for k in range(3)]
    return (header("dictionary", "snappyHexMeshDict", "system") +
            "castellatedMesh true;\nsnap            true;\naddLayers       true;\n\n"
            "geometry\n{\n    hull\n    {\n        type triSurfaceMesh;\n        file \"hull.stl\";\n    }\n"
            f"    near\n    {{\n        type searchableBox;\n        min {vec(near[0])};\n        max {vec(near[1])};\n    }}\n"
            f"    wake\n    {{\n        type searchableBox;\n        min {vec(wake[0])};\n        max {vec(wake[1])};\n    }}\n}}\n\n"
            "castellatedMeshControls\n{\n    maxLocalCells   2000000;\n    maxGlobalCells  20000000;\n"
            "    minRefinementCells 10;\n    nCellsBetweenLevels 3;\n\n"
            "    features\n    (\n        { file \"hull.eMesh\"; level " + str(hi) + "; }\n    );\n\n"
            f"    refinementSurfaces\n    {{\n        hull\n        {{\n            level ({lo} {hi});\n"
            "            patchInfo { type wall; }\n        }\n    }\n\n    resolveFeatureAngle 30;\n\n"
            "    refinementRegions\n    {\n        near { mode inside; levels ((1e15 2)); }\n"
            "        wake { mode inside; levels ((1e15 1)); }\n    }\n\n"
            f"    insidePoint {vec(inside)};\n    allowFreeStandingZoneFaces true;\n}}\n\n"
            "snapControls\n{\n    nSmoothPatch    3;\n    tolerance       2.0;\n    nSolveIter      100;\n"
            "    nRelaxIter      5;\n    nFeatureSnapIter 10;\n    implicitFeatureSnap false;\n"
            "    explicitFeatureSnap true;\n    multiRegionFeatureSnap false;\n}\n\n"
            "addLayersControls\n{\n    relativeSizes   true;\n    layers\n    {\n"
            f"        hull {{ nSurfaceLayers {s.layers}; }}\n    }}\n    expansionRatio  1.2;\n"
            "    finalLayerThickness 0.4;\n    minThickness    0.05;\n    nGrow           0;\n"
            "    featureAngle    100;\n    nRelaxIter      3;\n    nSmoothSurfaceNormals 1;\n"
            "    nSmoothNormals  3;\n    nSmoothThickness 10;\n    maxFaceThicknessRatio 0.5;\n"
            "    maxThicknessToMedialRatio 0.3;\n    minMedialAxisAngle 90;\n    nBufferCellsNoExtrude 0;\n"
            "    nLayerIter      50;\n}\n\n"
            "meshQualityControls\n{\n    #includeEtc \"caseDicts/mesh/generation/meshQualityDict\"\n}\n\n"
            "mergeTolerance 1e-6;\n")


FV_SCHEMES = (header("dictionary", "fvSchemes", "system") +
              "ddtSchemes\n{\n    default         steadyState;\n}\n\n"
              "gradSchemes\n{\n    default         Gauss linear;\n    limitedGrad     cellLimited Gauss linear 1;\n"
              "    grad(U)         $limitedGrad;\n}\n\n"
              "divSchemes\n{\n    default         none;\n"
              "    div(phi,U)      bounded Gauss linearUpwind limitedGrad;\n"
              "    div(phi,k)      bounded Gauss upwind;\n"
              "    div(phi,omega)  bounded Gauss upwind;\n"
              "    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n}\n\n"
              "laplacianSchemes\n{\n    default         Gauss linear limited corrected 0.33;\n}\n\n"
              "interpolationSchemes\n{\n    default         linear;\n}\n\n"
              "snGradSchemes\n{\n    default         limited corrected 0.33;\n}\n\n"
              "wallDist\n{\n    method meshWave;\n}\n")

FV_SOLUTION = (header("dictionary", "fvSolution", "system") +
               "solvers\n{\n"
               "    p\n    {\n        solver          GAMG;\n        smoother        GaussSeidel;\n"
               "        tolerance       1e-7;\n        relTol          0.05;\n    }\n\n"
               "    \"(U|k|omega)\"\n    {\n        solver          smoothSolver;\n        smoother        GaussSeidel;\n"
               "        nSweeps         2;\n        tolerance       1e-8;\n        relTol          0.1;\n    }\n}\n\n"
               "SIMPLE\n{\n    nNonOrthogonalCorrectors 0;\n    consistent      yes;\n\n"
               "    residualControl\n    {\n        p               1e-5;\n        U               1e-6;\n"
               "        \"(k|omega)\"     1e-6;\n    }\n}\n\n"
               "relaxationFactors\n{\n    equations\n    {\n        U               0.9;\n"
               "        \".*\"            0.7;\n    }\n}\n")


def run_control(s: Setup) -> str:
    write = max(1, s.iterations // 4)
    return (header("dictionary", "controlDict", "system") +
            "solver          incompressibleFluid;\n\nstartFrom       latestTime;\n\n"
            f"startTime       0;\n\nstopAt          endTime;\n\nendTime         {s.iterations};\n\ndeltaT          1;\n\n"
            f"writeControl    timeStep;\n\nwriteInterval   {write};\n\npurgeWrite      2;\n\nwriteFormat     binary;\n\n"
            "writePrecision  8;\n\nwriteCompression off;\n\ntimeFormat      general;\n\ntimePrecision   8;\n\n"
            "runTimeModifiable yes;\n\nfunctions\n{\n"
            "    forces\n    {\n        type            forces;\n        libs            (\"libforces.so\");\n"
            "        patches         (hull);\n        log             on;\n        writeControl    timeStep;\n"
            f"        writeInterval   1;\n        rho             rhoInf;\n        rhoInf          {fmt(s.rho)};\n"
            "        CofR            (0 0 0);\n    }\n}\n")


def fields(s: Setup, u: Sequence[float]) -> dict[str, str]:
    v = float(np.linalg.norm(u))
    k = 1.5 * (INTENSITY * v) ** 2
    om = OMEGA_V * v / s.L
    nut0 = k / om
    def vol(cls, obj, dim, internal, far, hull):
        return (header(cls, obj, "0") + f"dimensions      {dim};\n\ninternalField   {internal};\n\n"
                "boundaryField\n{\n    farField\n    {\n" + far + "    }\n\n    hull\n    {\n" + hull + "    }\n}\n")
    uu = f"uniform {vec(u)}"
    return {
        "0/U": vol("volVectorField", "U", "[0 1 -1 0 0 0 0]", uu,
                   f"        type            freestreamVelocity;\n        freestreamValue {uu};\n",
                   "        type            noSlip;\n"),
        "0/p": vol("volScalarField", "p", "[0 2 -2 0 0 0 0]", "uniform 0",
                   "        type            freestreamPressure;\n        freestreamValue uniform 0;\n",
                   "        type            zeroGradient;\n"),
        "0/k": vol("volScalarField", "k", "[0 2 -2 0 0 0 0]", f"uniform {k:.6e}",
                   f"        type            inletOutlet;\n        inletValue      uniform {k:.6e};\n        value           uniform {k:.6e};\n",
                   f"        type            kqRWallFunction;\n        value           uniform {k:.6e};\n"),
        "0/omega": vol("volScalarField", "omega", "[0 0 -1 0 0 0 0]", f"uniform {om:.6e}",
                       f"        type            inletOutlet;\n        inletValue      uniform {om:.6e};\n        value           uniform {om:.6e};\n",
                       f"        type            omegaWallFunction;\n        value           uniform {om:.6e};\n"),
        "0/nut": vol("volScalarField", "nut", "[0 2 -1 0 0 0 0]", f"uniform {nut0:.6e}",
                     "        type            calculated;\n        value           uniform 0;\n",
                     "        type            nutUSpaldingWallFunction;\n        value           uniform 0;\n"),
    }


def constant(s: Setup) -> dict[str, str]:
    return {
        "constant/physicalProperties": header("dictionary", "physicalProperties", "constant") +
            f"viscosityModel  constant;\n\nnu              [0 2 -1 0 0 0 0] {s.nu:.6e};\n",
        "constant/momentumTransport": header("dictionary", "momentumTransport", "constant") +
            "simulationType  RAS;\n\nRAS\n{\n    model           kOmegaSST;\n    turbulence      on;\n    printCoeffs     on;\n}\n",
    }


ALLMESH = """#!/bin/sh
# Makes the mesh. Run from this folder, with the OpenFOAM environment loaded.
cd "${0%/*}" || exit 1
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"

runApplication surfaceFeatures || exit 1
runApplication blockMesh || exit 1
runApplication snappyHexMesh -overwrite || exit 1
runApplication checkMesh
"""

COPY_FORCES = ("for t in $(ls postProcessing/forces | sort -g); do cat \"postProcessing/forces/$t/forces.dat\"; done > forces.dat\n")
NO_FORCES = "# The forces of this run. Allrun copies them here at its end (from postProcessing/forces).\n"


def allrun_run(mesh: str, np_: int) -> str:
    solve = ("runApplication decomposePar\nrunParallel foamRun\nrunApplication reconstructPar -latestTime\n"
             if np_ > 1 else "runApplication foamRun\n") + COPY_FORCES
    return f"""#!/bin/sh
# Runs one speed and angle. The mesh comes from ../{mesh}. Run from this folder, with the OpenFOAM environment loaded.
cd "${{0%/*}}" || exit 1
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"

[ -f ../{mesh}/constant/polyMesh/faces ] || {{ echo "make the mesh first: ../{mesh}/Allmesh"; exit 1; }}
rm -rf constant/polyMesh
cp -r ../{mesh}/constant/polyMesh constant/
{solve}"""


def allrun_top(meshes: list[str], runs: list[str]) -> str:
    m = "\n".join(f"(cd {d} && ./Allmesh) || exit 1" for d in meshes)
    r = "\n".join(f"(cd {d} && ./Allrun)" for d in runs)
    return f"""#!/bin/sh
# Makes the meshes, then runs each speed and angle. Load the OpenFOAM environment first
# (for example: . /opt/openfoam13/etc/bashrc). Then: subshape cfd-import on this folder.
cd "${{0%/*}}" || exit 1

{m}
{r}
"""


ALLCLEAN = """#!/bin/sh
# Removes the meshes and the results. Keeps the inputs.
cd "${0%/*}" || exit 1
for d in */; do
    (cd "$d" && rm -rf constant/polyMesh constant/extendedFeatureEdgeMesh constant/geometry/*.eMesh \\
        processor* postProcessing log.* [1-9]*)
done
"""


def _tag(v: float) -> str:
    return fmt(v).replace(".", "p").replace("-", "m")


def plan(s: Setup) -> tuple[list[dict], list[dict]]:
    """The meshes and the runs (dir, mesh, speed, alpha, beta, U, Re)."""
    meshes = [{"dir": "mesh", "cells": s.cells}]
    if s.mesh_study:
        meshes += [{"dir": f"mesh-{n}", "cells": s.cells * f} for n, f in STUDY]
    runs = []

    def add(mesh: str, v: float, a: float, b: float, tag: str) -> None:
        d = f"run-{tag}"
        if any(r["dir"] == d for r in runs):
            return
        runs.append({"dir": d, "mesh": mesh, "speed": v, "alpha": a, "beta": b, "U": water_velocity(v, a, b),
                     "Re": v * s.L / s.nu})
    for v in s.speeds:
        add("mesh", v, 0.0, 0.0, f"{_tag(v)}ms")
    for a, b in s.angles:
        add("mesh", s.v_design, a, b, f"{_tag(s.v_design)}ms-a{_tag(a)}-b{_tag(b)}")
    for m in meshes[1:]:
        add(m["dir"], s.v_design, 0.0, 0.0, f"{_tag(s.v_design)}ms-{m['dir']}")
    for m in meshes:
        m["domain"] = asdict(domain(s, m["cells"]))
    return meshes, runs


def readme(s: Setup, meshes: list[dict], runs: list[dict]) -> str:
    lines = [f"# OpenFOAM case: {s.name}", "",
             "Written by Subshape for openfoam.org 13 (foamRun, incompressibleFluid, steady, k-omega SST).",
             "One-phase: the craft is deep. Case frame: x forward, y to port, z up; origin at B.", "",
             "Run: load the OpenFOAM environment, then ./Allrun (meshes, then each run). Then:",
             "`subshape cfd-import <this folder>` or the plugin entry Sub CFD with step import.", "",
             f"Hull: L {s.L:.4f} m, D {s.D:.4f} m, S {s.S:.4f} m2. Water: rho {s.rho:.3f} kg/m3, nu {s.nu:.4e} m2/s.", "",
             "| Mesh | h0 m | cells (background) |", "| --- | --- | --- |"]
    for m in meshes:
        d = m["domain"]
        lines.append(f"| {m['dir']} | {s.L / m['cells']:.4f} | {d['n'][0]} x {d['n'][1]} x {d['n'][2]} |")
    lines += ["", "| Run | mesh | V m/s | alpha deg | beta deg | Re |", "| --- | --- | --- | --- | --- | --- |"]
    for r in runs:
        lines.append(f"| {r['dir']} | {r['mesh']} | {r['speed']:g} | {r['alpha']:g} | {r['beta']:g} | {r['Re']:.3e} |")
    lines += ["", "Results are not from approved software. Check them before design use.", ""]
    return "\n".join(lines)


def case_files(s: Setup, stl: bytes) -> dict[str, str | bytes]:
    """All the files of the case (paths relative to the case folder)."""
    s.check()
    meshes, runs = plan(s)
    files: dict[str, str | bytes] = {}
    for m in meshes:
        d = Domain(**m["domain"])
        p = m["dir"]
        files[f"{p}/constant/geometry/hull.stl"] = stl
        files[f"{p}/system/blockMeshDict"] = block_mesh(d)
        files[f"{p}/system/snappyHexMeshDict"] = snappy(s, d)
        files[f"{p}/system/surfaceFeaturesDict"] = SURFACE_FEATURES
        files[f"{p}/system/controlDict"] = mesh_control()
        files[f"{p}/system/fvSchemes"] = FV_SCHEMES
        files[f"{p}/system/fvSolution"] = FV_SOLUTION
        files[f"{p}/system/decomposeParDict"] = decompose(s.processors)
        files.update({f"{p}/{k}": v for k, v in constant(s).items()})
        files.update({f"{p}/{k}": v for k, v in fields(s, [-1.0, 0.0, 0.0]).items()})
        files[f"{p}/Allmesh"] = ALLMESH
    for r in runs:
        p = r["dir"]
        files[f"{p}/system/controlDict"] = run_control(s)
        files[f"{p}/system/fvSchemes"] = FV_SCHEMES
        files[f"{p}/system/fvSolution"] = FV_SOLUTION
        files[f"{p}/system/decomposeParDict"] = decompose(s.processors)
        files.update({f"{p}/{k}": v for k, v in constant(s).items()})
        files.update({f"{p}/{k}": v for k, v in fields(s, r["U"]).items()})
        files[f"{p}/Allrun"] = allrun_run(r["mesh"], s.processors)
        files[f"{p}/forces.dat"] = NO_FORCES
    files["Allrun"] = allrun_top([m["dir"] for m in meshes], [r["dir"] for r in runs])
    files["Allclean"] = ALLCLEAN
    files["README.md"] = readme(s, meshes, runs)
    files["subshape-cfd.json"] = json.dumps({"format": FORMAT, "setup": asdict(s), "meshes": meshes, "runs": runs}, indent=1) + "\n"
    return files


def setup_from_design(cad, design, water, depth: float, speeds: Sequence[float], angles: Sequence[Sequence[float]] = (),
                      name: str = "subshape", **kw) -> tuple[Setup, bytes]:
    """The setup and the STL (case frame) of the hull and fin bodies of a design."""
    from .dof import hull_mesh
    from .drag import DragModel, kinematic_viscosity
    from .hydro import _centre

    drag = DragModel.from_design(design)
    names = list(drag.hull.names) + [f.name for f in drag.fins]
    pts, tris = hull_mesh(cad, design, names)
    # B: the centre of the buoyant volume (the case needs no masses).
    volume, b = _centre([(v.volume, v.centre) for v in design.volumes])
    if volume <= 0:
        raise ValueError("the design has no buoyant volume: give bodies a role (solid, envelope, foam ...)")
    pts = pts - b
    area = float(sum(0.5 * np.linalg.norm(np.cross(pts[t[1]] - pts[t[0]], pts[t[2]] - pts[t[0]])) for t in tris))
    hull_pts = pts  # the nose and tail of all the meshed bodies
    setup = Setup(name=name, L=drag.hull.length, D=drag.hull.diameter, S=area, x_nose=float(hull_pts[:, 0].max()),
                  x_tail=float(hull_pts[:, 0].min()), rho=water.density(depth), nu=kinematic_viscosity(water, depth),
                  speeds=[float(v) for v in speeds], angles=[[float(a), float(b_)] for a, b_ in angles],
                  water=water.name, volume=volume, bodies=names, **kw)
    return setup, stl_ascii("hull", pts, tris)


# -- import (UW-52, UW-53) -------------------------------------------------------------------------

@dataclass
class RunResult:
    dir: str
    mesh: str
    speed: float
    alpha: float
    beta: float
    iterations: int
    force: list[float]          # N, case frame (x fwd, y port, z up)
    moment: list[float]         # N·m about B, case frame
    fossen: dict                # X, Y, Z, K, M, N (body frame, z down)
    drag: float                 # N, along the flow
    lift: float                 # N, up, normal to the flow in the x-z plane
    CT: float                   # drag / (½ρV²S)
    CF_ittc: float
    form_factor: float          # CT / CF
    spread: float               # %, of the drag over the averaged iterations
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return asdict(self)


def result(setup: dict, run: dict, rows: np.ndarray) -> RunResult:
    s = setup
    n = len(rows)
    tail = rows[max(0, n - max(1, int(round(n * AVERAGE)))):]
    f = tail[:, 1:4] + tail[:, 4:7]
    m = tail[:, 7:10] + tail[:, 10:13]
    fm, mm = f.mean(axis=0), m.mean(axis=0)
    u = np.asarray(run["U"], float)
    v = float(np.linalg.norm(u))
    flow = u / v
    drags = f @ flow
    drag = float(drags.mean())
    up = np.array([0.0, 0.0, 1.0]) - flow * flow[2]
    lift = float(fm @ (up / np.linalg.norm(up))) if np.linalg.norm(up) > 1e-12 else 0.0
    q = 0.5 * s["rho"] * v * v
    re = v * s["L"] / s["nu"]
    cf = 0.075 / (math.log10(re) - 2) ** 2
    ct = drag / (q * s["S"])
    fb, mb = T3 @ fm, T3 @ mm
    spread = float((drags.max() - drags.min()) / abs(drag) * 100) if drag else 0.0
    notes = []
    if n < s["iterations"]:
        notes.append(f"{run['dir']}: {n} of {s['iterations']} iterations (converged early, or not finished)")
    if spread > 2:
        notes.append(f"{run['dir']}: the drag changes {spread:.1f} % over the last {len(tail)} iterations; run longer")
    return RunResult(run["dir"], run["mesh"], run["speed"], run["alpha"], run["beta"], n, fm.tolist(), mm.tolist(),
                     dict(zip(("X", "Y", "Z", "K", "M", "N"), map(float, [*fb, *mb]))), drag, lift, ct, cf, ct / cf,
                     spread, notes)


def _slope(xs: Sequence[float], ys: Sequence[float]) -> float | None:
    """The least-squares slope of a line through 0."""
    x, y = np.asarray(xs, float), np.asarray(ys, float)
    d = float(x @ x)
    return float(x @ y / d) if d > 0 else None


def derivatives(results: Sequence[RunResult]) -> dict:
    """The form factor (α = β = 0, base mesh) and the lift derivatives Z_uw, M_uw, Y_uv, N_uv
    (Fossen body frame, about B)."""
    base = [r for r in results if r.mesh == "mesh" and r.alpha == 0 and r.beta == 0]
    out: dict = {"form_factor": float(np.mean([r.form_factor for r in base])) if base else None,
                 "form_factor_runs": len(base)}
    pitch = [r for r in results if r.mesh == "mesh" and r.alpha != 0 and r.beta == 0]
    yaw = [r for r in results if r.mesh == "mesh" and r.beta != 0 and r.alpha == 0]

    def uvw(r):
        a, b = math.radians(r.alpha), math.radians(r.beta)
        return r.speed * math.cos(a) * math.cos(b), r.speed * math.sin(b), r.speed * math.sin(a) * math.cos(b)
    if pitch:
        uw = [uvw(r)[0] * uvw(r)[2] for r in pitch]
        out["Z_uw"] = _slope(uw, [r.fossen["Z"] for r in pitch])
        out["M_uw"] = _slope(uw, [r.fossen["M"] for r in pitch])
    if yaw:
        uv = [uvw(r)[0] * uvw(r)[1] for r in yaw]
        out["Y_uv"] = _slope(uv, [r.fossen["Y"] for r in yaw])
        out["N_uv"] = _slope(uv, [r.fossen["N"] for r in yaw])
    return out


def read_results(folder: str | Path) -> dict:
    """The case description, the results of the runs that have forces, the derivatives and the
    mesh study."""
    root = Path(folder)
    desc = json.loads((root / "subshape-cfd.json").read_text())
    if desc.get("format") != FORMAT:
        raise ValueError(f"{root}: not a Subshape OpenFOAM case")
    out, notes = [], []
    for r in desc["runs"]:
        own = root / r["dir"] / "forces.dat"
        rows = read_forces(own.read_text()) if own.is_file() else np.zeros((0, 13))
        if not len(rows):
            base = root / r["dir"] / "postProcessing" / "forces"
            files = sorted(base.glob("*/forces.dat"), key=lambda p: float(p.parent.name)) if base.is_dir() else []
            rows = read_forces(files[-1].read_text()) if files else rows
        if not len(rows):
            notes.append(f"{r['dir']}: no forces yet")
            continue
        res = result(desc["setup"], r, rows)
        out.append(res)
        notes += res.notes
    s = desc["setup"]
    v = s["design_speed"] or max(s["speeds"])
    return {"setup": s, "runs": [r.as_dict() for r in out], "derivatives": derivatives(out),
            "mesh_study": mesh_study(out, v), "notes": notes}


def mesh_study(results: Sequence[RunResult], design: float) -> dict | None:
    """The convergence of C_T on the three meshes at the design speed (ITTC 7.5-03-01-01), as Shipshape."""
    at = {r.mesh: r for r in results if abs(r.speed - design) < 1e-9 and r.alpha == 0 and r.beta == 0}
    if not all(m in at for m in ("mesh-fine", "mesh", "mesh-coarse")):
        return None
    s1, s2, s3 = at["mesh-fine"].CT, at["mesh"].CT, at["mesh-coarse"].CT
    e21, e32 = s2 - s1, s3 - s2
    out = {"speed": design, "CT_fine": s1, "CT_medium": s2, "CT_coarse": s3, "R": None, "kind": "",
           "order": None, "error_fine_pct": None, "CT_extrapolated": None}
    if e32 == 0:
        out["kind"] = "no change from coarse to medium"
        return out
    R = e21 / e32
    out["R"] = R
    if 0 < R < 1:
        r = math.sqrt(2)
        p = math.log(1 / R) / math.log(r)
        d = e21 / (r ** p - 1)
        out.update(kind="monotonic convergence", order=p, error_fine_pct=abs(d / s1) * 100, CT_extrapolated=s1 - d)
    elif -1 < R < 0:
        out["kind"] = "oscillating convergence"
    else:
        out["kind"] = "divergence"
    return out


__all__ = ["Setup", "case_files", "write_case", "read_results", "setup_from_design", "water_velocity", "derivatives",
           "mesh_study", "RunResult"]
