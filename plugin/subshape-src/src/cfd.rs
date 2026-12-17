//! The one-phase OpenFOAM case of a deep craft (UW-50, UW-51) and the import of its forces
//! (UW-52, UW-53), as `subshape.cfd`. The dictionaries are the same text as the Python ones; the
//! tests compare the two.

use marinekit_host::cfd::{fmt, read_forces, sci, vec};
use serde_json::{Value, json};

pub const FORMAT: &str = "subshape-openfoam/1";
const STUDY: [(&str, f64); 2] = [("coarse", std::f64::consts::FRAC_1_SQRT_2), ("fine", std::f64::consts::SQRT_2)];
const FWD: f64 = 1.5;
const AFT: f64 = 4.0;
const SIDE: f64 = 1.5;
const INTENSITY: f64 = 0.005;
const OMEGA_V: f64 = 10.0;
/// The mean of the forces over the last part of the run, as marinekit.
const AVERAGE: f64 = 0.1;

pub fn header(cls: &str, obj: &str, location: &str) -> String {
    let loc = if location.is_empty() { String::new() } else { format!("    location    \"{location}\";\n") };
    format!("/*--------------------------------*- C++ -*----------------------------------*\\\n\
             \x20 Written by Subshape for openfoam.org 13 (foamRun, incompressibleFluid)\n\
             \\*---------------------------------------------------------------------------*/\n\
             FoamFile\n{{\n    format      ascii;\n    class       {cls};\n{loc}    object      {obj};\n}}\n\n")
}

fn surface_features() -> String {
    header("dictionary", "surfaceFeaturesDict", "system")
        + "surfaces (\"hull.stl\");\n\nincludedAngle   150;\n\nsubsetFeatures\n{\n    nonManifoldEdges yes;\n    openEdges       yes;\n}\n"
}

fn decompose(n: u32) -> String {
    header("dictionary", "decomposeParDict", "system") + &format!("numberOfSubdomains {n};\n\nmethod          scotch;\n")
}

fn mesh_control() -> String {
    header("dictionary", "controlDict", "system")
        + "solver          incompressibleFluid;\n\nstartFrom       startTime;\n\n\
           startTime       0;\n\nstopAt          endTime;\n\nendTime         1;\n\ndeltaT          1;\n\n\
           writeControl    timeStep;\n\nwriteInterval   1;\n\nwriteFormat     ascii;\n\n\
           writePrecision  8;\n\ntimeFormat      general;\n\nrunTimeModifiable false;\n"
}

/// The water velocity (m/s, case frame) for the craft at a speed, angle of attack and drift (degrees).
pub fn water_velocity(speed: f64, alpha: f64, beta: f64) -> [f64; 3] {
    let (a, b) = (alpha.to_radians(), beta.to_radians());
    [-speed * a.cos() * b.cos(), speed * b.sin(), speed * a.sin() * b.cos()]
}

#[derive(Clone, Debug)]
pub struct Setup {
    pub name: String,
    pub l: f64,
    pub d: f64,
    pub s: f64,
    pub x_nose: f64,
    pub x_tail: f64,
    pub rho: f64,
    pub nu: f64,
    pub speeds: Vec<f64>,
    pub angles: Vec<[f64; 2]>,
    pub design_speed: Option<f64>,
    pub cells: f64,
    pub surface_level: [u32; 2],
    pub layers: u32,
    pub iterations: u32,
    pub processors: u32,
    pub mesh_study: bool,
    pub water: String,
    pub volume: f64,
    pub bodies: Vec<String>,
}

impl Setup {
    pub fn check(&self) -> Result<(), (&'static str, &'static str)> {
        if !(self.l > 0.0 && self.d > 0.0 && self.s > 0.0) {
            return Err(("design", "the hull needs a length, a diameter and a wetted area above 0"));
        }
        if self.speeds.is_empty() || self.speeds.iter().any(|v| !(*v > 0.0)) {
            return Err(("speeds", "give one or more speeds above 0"));
        }
        if self.angles.iter().any(|[a, b]| !((-30.0..=30.0).contains(a) && (-30.0..=30.0).contains(b))) {
            return Err(("angles", "angles of attack and drift must be from -30 to 30 degrees"));
        }
        if !(4.0..=100.0).contains(&self.cells) {
            return Err(("cells", "background cells per length must be from 4 to 100"));
        }
        if !(1..=1024).contains(&self.processors) {
            return Err(("processors", "processors must be from 1 to 1024"));
        }
        if !(50..=100000).contains(&self.iterations) {
            return Err(("iterations", "iterations must be from 50 to 100000"));
        }
        Ok(())
    }

    pub fn v_design(&self) -> f64 {
        self.design_speed.filter(|v| *v > 0.0).unwrap_or_else(|| self.speeds.iter().copied().fold(f64::NEG_INFINITY, f64::max))
    }

    /// The keys and values of the Python `asdict(setup)`.
    pub fn to_json(&self) -> Value {
        json!({"name": self.name, "L": self.l, "D": self.d, "S": self.s, "x_nose": self.x_nose, "x_tail": self.x_tail,
               "rho": self.rho, "nu": self.nu, "speeds": self.speeds, "angles": self.angles, "design_speed": self.design_speed,
               "cells": self.cells, "surface_level": self.surface_level, "layers": self.layers, "iterations": self.iterations,
               "processors": self.processors, "mesh_study": self.mesh_study, "water": self.water, "volume": self.volume,
               "bodies": self.bodies})
    }
}

pub struct Domain {
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    pub n: [u64; 3],
}

pub fn domain(s: &Setup, cells: f64) -> Domain {
    let h0 = s.l / cells;
    let lo = [s.x_tail - AFT * s.l, -SIDE * s.l, -SIDE * s.l];
    let hi = [s.x_nose + FWD * s.l, SIDE * s.l, SIDE * s.l];
    let n = [0, 1, 2].map(|k| (((hi[k] - lo[k]) / h0).ceil() as u64).max(2));
    Domain { lo, hi, n }
}

fn block_mesh(d: &Domain) -> String {
    let ([x0, y0, z0], [x1, y1, z1]) = (d.lo, d.hi);
    let pts = [[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0], [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]];
    let mut t = header("dictionary", "blockMeshDict", "system") + "convertToMeters 1;\n\nvertices\n(\n";
    for p in pts {
        t += &format!("    {}\n", vec(&p));
    }
    t += &format!(");\n\nblocks\n(\n    hex (0 1 2 3 4 5 6 7) ({} {} {}) simpleGrading (1 1 1)\n);\n\n", d.n[0], d.n[1], d.n[2]);
    t + "boundary\n(\n    farField\n    {\n        type patch;\n        faces\n        (\n\
         \x20           (0 4 7 3)\n            (1 2 6 5)\n            (0 1 5 4)\n            (3 7 6 2)\n\
         \x20           (0 3 2 1)\n            (4 5 6 7)\n        );\n    }\n);\n"
}

fn snappy(s: &Setup, d: &Domain) -> String {
    let r = 0.75 * s.d;
    let near = ([s.x_tail - 0.1 * s.l, -r, -r], [s.x_nose + 0.1 * s.l, r, r]);
    let wake = ([s.x_tail - 1.0 * s.l, -1.5 * s.d, -1.5 * s.d], [s.x_nose + 0.2 * s.l, 1.5 * s.d, 1.5 * s.d]);
    let [lo, hi] = s.surface_level;
    let inside = [0, 1, 2].map(|k| d.lo[k] + 0.37 * (d.hi[k] - d.lo[k]) / d.n[k] as f64 * 3.0);
    let mut t = header("dictionary", "snappyHexMeshDict", "system");
    t += "castellatedMesh true;\nsnap            true;\naddLayers       true;\n\n\
          geometry\n{\n    hull\n    {\n        type triSurfaceMesh;\n        file \"hull.stl\";\n    }\n";
    t += &format!("    near\n    {{\n        type searchableBox;\n        min {};\n        max {};\n    }}\n", vec(&near.0), vec(&near.1));
    t += &format!("    wake\n    {{\n        type searchableBox;\n        min {};\n        max {};\n    }}\n}}\n\n", vec(&wake.0), vec(&wake.1));
    t += "castellatedMeshControls\n{\n    maxLocalCells   2000000;\n    maxGlobalCells  20000000;\n\
          \x20   minRefinementCells 10;\n    nCellsBetweenLevels 3;\n\n";
    t += &format!("    features\n    (\n        {{ file \"hull.eMesh\"; level {hi}; }}\n    );\n\n");
    t += &format!("    refinementSurfaces\n    {{\n        hull\n        {{\n            level ({lo} {hi});\n");
    t += "            patchInfo { type wall; }\n        }\n    }\n\n    resolveFeatureAngle 30;\n\n\
          \x20   refinementRegions\n    {\n        near { mode inside; levels ((1e15 2)); }\n\
          \x20       wake { mode inside; levels ((1e15 1)); }\n    }\n\n";
    t += &format!("    insidePoint {};\n    allowFreeStandingZoneFaces true;\n}}\n\n", vec(&inside));
    t += "snapControls\n{\n    nSmoothPatch    3;\n    tolerance       2.0;\n    nSolveIter      100;\n\
          \x20   nRelaxIter      5;\n    nFeatureSnapIter 10;\n    implicitFeatureSnap false;\n\
          \x20   explicitFeatureSnap true;\n    multiRegionFeatureSnap false;\n}\n\n\
          addLayersControls\n{\n    relativeSizes   true;\n    layers\n    {\n";
    t += &format!("        hull {{ nSurfaceLayers {}; }}\n    }}\n    expansionRatio  1.2;\n", s.layers);
    t + "    finalLayerThickness 0.4;\n    minThickness    0.05;\n    nGrow           0;\n\
         \x20   featureAngle    100;\n    nRelaxIter      3;\n    nSmoothSurfaceNormals 1;\n\
         \x20   nSmoothNormals  3;\n    nSmoothThickness 10;\n    maxFaceThicknessRatio 0.5;\n\
         \x20   maxThicknessToMedialRatio 0.3;\n    minMedialAxisAngle 90;\n    nBufferCellsNoExtrude 0;\n\
         \x20   nLayerIter      50;\n}\n\n\
         meshQualityControls\n{\n    #includeEtc \"caseDicts/mesh/generation/meshQualityDict\"\n}\n\n\
         mergeTolerance 1e-6;\n"
}

fn fv_schemes() -> String {
    header("dictionary", "fvSchemes", "system")
        + "ddtSchemes\n{\n    default         steadyState;\n}\n\n\
           gradSchemes\n{\n    default         Gauss linear;\n    limitedGrad     cellLimited Gauss linear 1;\n\
           \x20   grad(U)         $limitedGrad;\n}\n\n\
           divSchemes\n{\n    default         none;\n\
           \x20   div(phi,U)      bounded Gauss linearUpwind limitedGrad;\n\
           \x20   div(phi,k)      bounded Gauss upwind;\n\
           \x20   div(phi,omega)  bounded Gauss upwind;\n\
           \x20   div((nuEff*dev2(T(grad(U))))) Gauss linear;\n}\n\n\
           laplacianSchemes\n{\n    default         Gauss linear limited corrected 0.33;\n}\n\n\
           interpolationSchemes\n{\n    default         linear;\n}\n\n\
           snGradSchemes\n{\n    default         limited corrected 0.33;\n}\n\n\
           wallDist\n{\n    method meshWave;\n}\n"
}

fn fv_solution() -> String {
    header("dictionary", "fvSolution", "system")
        + "solvers\n{\n\
           \x20   p\n    {\n        solver          GAMG;\n        smoother        GaussSeidel;\n\
           \x20       tolerance       1e-7;\n        relTol          0.05;\n    }\n\n\
           \x20   \"(U|k|omega)\"\n    {\n        solver          smoothSolver;\n        smoother        GaussSeidel;\n\
           \x20       nSweeps         2;\n        tolerance       1e-8;\n        relTol          0.1;\n    }\n}\n\n\
           SIMPLE\n{\n    nNonOrthogonalCorrectors 0;\n    consistent      yes;\n\n\
           \x20   residualControl\n    {\n        p               1e-5;\n        U               1e-6;\n\
           \x20       \"(k|omega)\"     1e-6;\n    }\n}\n\n\
           relaxationFactors\n{\n    equations\n    {\n        U               0.9;\n\
           \x20       \".*\"            0.7;\n    }\n}\n"
}

fn run_control(s: &Setup) -> String {
    let write = (s.iterations / 4).max(1);
    header("dictionary", "controlDict", "system")
        + &format!("solver          incompressibleFluid;\n\nstartFrom       latestTime;\n\n\
                    startTime       0;\n\nstopAt          endTime;\n\nendTime         {};\n\ndeltaT          1;\n\n\
                    writeControl    timeStep;\n\nwriteInterval   {write};\n\npurgeWrite      2;\n\nwriteFormat     binary;\n\n\
                    writePrecision  8;\n\nwriteCompression off;\n\ntimeFormat      general;\n\ntimePrecision   8;\n\n\
                    runTimeModifiable yes;\n\nfunctions\n{{\n\
                    \x20   forces\n    {{\n        type            forces;\n        libs            (\"libforces.so\");\n\
                    \x20       patches         (hull);\n        log             on;\n        writeControl    timeStep;\n\
                    \x20       writeInterval   1;\n        rho             rhoInf;\n        rhoInf          {};\n\
                    \x20       CofR            (0 0 0);\n    }}\n}}\n", s.iterations, fmt(s.rho))
}

fn vol(cls: &str, obj: &str, dim: &str, internal: &str, far: &str, hull: &str) -> String {
    header(cls, obj, "0")
        + &format!("dimensions      {dim};\n\ninternalField   {internal};\n\nboundaryField\n{{\n    farField\n    {{\n{far}    }}\n\n    hull\n    {{\n{hull}    }}\n}}\n")
}

fn fields(s: &Setup, u: [f64; 3]) -> Vec<(String, String)> {
    let v = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    let k = 1.5 * (INTENSITY * v).powi(2);
    let om = OMEGA_V * v / s.l;
    let nut0 = k / om;
    let uu = format!("uniform {}", vec(&u));
    let (ks, oms) = (sci(k), sci(om));
    vec![
        ("0/U".into(), vol("volVectorField", "U", "[0 1 -1 0 0 0 0]", &uu,
                           &format!("        type            freestreamVelocity;\n        freestreamValue {uu};\n"),
                           "        type            noSlip;\n")),
        ("0/p".into(), vol("volScalarField", "p", "[0 2 -2 0 0 0 0]", "uniform 0",
                           "        type            freestreamPressure;\n        freestreamValue uniform 0;\n",
                           "        type            zeroGradient;\n")),
        ("0/k".into(), vol("volScalarField", "k", "[0 2 -2 0 0 0 0]", &format!("uniform {ks}"),
                           &format!("        type            inletOutlet;\n        inletValue      uniform {ks};\n        value           uniform {ks};\n"),
                           &format!("        type            kqRWallFunction;\n        value           uniform {ks};\n"))),
        ("0/omega".into(), vol("volScalarField", "omega", "[0 0 -1 0 0 0 0]", &format!("uniform {oms}"),
                               &format!("        type            inletOutlet;\n        inletValue      uniform {oms};\n        value           uniform {oms};\n"),
                               &format!("        type            omegaWallFunction;\n        value           uniform {oms};\n"))),
        ("0/nut".into(), vol("volScalarField", "nut", "[0 2 -1 0 0 0 0]", &format!("uniform {}", sci(nut0)),
                             "        type            calculated;\n        value           uniform 0;\n",
                             "        type            nutUSpaldingWallFunction;\n        value           uniform 0;\n")),
    ]
}

fn constant(s: &Setup) -> Vec<(String, String)> {
    vec![
        ("constant/physicalProperties".into(), header("dictionary", "physicalProperties", "constant")
            + &format!("viscosityModel  constant;\n\nnu              [0 2 -1 0 0 0 0] {};\n", sci(s.nu))),
        ("constant/momentumTransport".into(), header("dictionary", "momentumTransport", "constant")
            + "simulationType  RAS;\n\nRAS\n{\n    model           kOmegaSST;\n    turbulence      on;\n    printCoeffs     on;\n}\n"),
    ]
}

const ALLMESH: &str = "#!/bin/sh
# Makes the mesh. Run from this folder, with the OpenFOAM environment loaded.
cd \"${0%/*}\" || exit 1
. \"$WM_PROJECT_DIR/bin/tools/RunFunctions\"

runApplication surfaceFeatures || exit 1
runApplication blockMesh || exit 1
runApplication snappyHexMesh -overwrite || exit 1
runApplication checkMesh
";

const COPY_FORCES: &str = "for t in $(ls postProcessing/forces | sort -g); do cat \"postProcessing/forces/$t/forces.dat\"; done > forces.dat\n";
pub const NO_FORCES: &str = "# The forces of this run. Allrun copies them here at its end (from postProcessing/forces).\n";

fn allrun_run(mesh: &str, np: u32) -> String {
    let solve = if np > 1 {
        "runApplication decomposePar\nrunParallel foamRun\nrunApplication reconstructPar -latestTime\n"
    } else {
        "runApplication foamRun\n"
    };
    format!("#!/bin/sh
# Runs one speed and angle. The mesh comes from ../{mesh}. Run from this folder, with the OpenFOAM environment loaded.
cd \"${{0%/*}}\" || exit 1
. \"$WM_PROJECT_DIR/bin/tools/RunFunctions\"

[ -f ../{mesh}/constant/polyMesh/faces ] || {{ echo \"make the mesh first: ../{mesh}/Allmesh\"; exit 1; }}
rm -rf constant/polyMesh
cp -r ../{mesh}/constant/polyMesh constant/
{solve}{COPY_FORCES}")
}

fn allrun_top(meshes: &[String], runs: &[String]) -> String {
    let m = meshes.iter().map(|d| format!("(cd {d} && ./Allmesh) || exit 1")).collect::<Vec<_>>().join("\n");
    let r = runs.iter().map(|d| format!("(cd {d} && ./Allrun)")).collect::<Vec<_>>().join("\n");
    format!("#!/bin/sh
# Makes the meshes, then runs each speed and angle. Load the OpenFOAM environment first
# (for example: . /opt/openfoam13/etc/bashrc). Then: subshape cfd-import on this folder.
cd \"${{0%/*}}\" || exit 1

{m}
{r}
")
}

const ALLCLEAN: &str = "#!/bin/sh
# Removes the meshes and the results. Keeps the inputs.
cd \"${0%/*}\" || exit 1
for d in */; do
    (cd \"$d\" && rm -rf constant/polyMesh constant/extendedFeatureEdgeMesh constant/geometry/*.eMesh \\
        processor* postProcessing log.* [1-9]*)
done
";

fn tag(v: f64) -> String {
    fmt(v).replace('.', "p").replace('-', "m")
}

/// Python's `f"{v:.{n}e}"`.
fn sci_n(v: f64, n: usize) -> String {
    let s = format!("{v:.n$e}");
    let (m, e) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = e.parse().unwrap_or(0);
    format!("{m}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
}

/// Python's `f"{v:g}"`.
pub fn g(v: f64) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    let s = format!("{v:.5e}");
    let e: i32 = s.split_once('e').map(|x| x.1.parse().unwrap_or(0)).unwrap_or(0);
    let strip = |t: String| if t.contains('.') { t.trim_end_matches('0').trim_end_matches('.').to_string() } else { t };
    if (-4..6).contains(&e) {
        strip(format!("{v:.*}", (5 - e).max(0) as usize))
    } else {
        let (m, _) = s.split_once('e').unwrap_or((&s, ""));
        format!("{}e{}{:02}", strip(m.to_string()), if e < 0 { '-' } else { '+' }, e.abs())
    }
}

pub struct Plan {
    pub meshes: Vec<Value>,
    pub runs: Vec<Value>,
}

pub fn plan(s: &Setup) -> Plan {
    let mut meshes = vec![json!({"dir": "mesh", "cells": s.cells})];
    if s.mesh_study {
        for (n, f) in STUDY {
            meshes.push(json!({"dir": format!("mesh-{n}"), "cells": s.cells * f}));
        }
    }
    let mut runs: Vec<Value> = vec![];
    let mut add = |mesh: &str, v: f64, a: f64, b: f64, t: String| {
        let d = format!("run-{t}");
        if runs.iter().any(|r| r["dir"] == d.as_str()) {
            return;
        }
        runs.push(json!({"dir": d, "mesh": mesh, "speed": v, "alpha": a, "beta": b, "U": water_velocity(v, a, b),
                         "Re": v * s.l / s.nu}));
    };
    for &v in &s.speeds {
        add("mesh", v, 0.0, 0.0, format!("{}ms", tag(v)));
    }
    let vd = s.v_design();
    for &[a, b] in &s.angles {
        add("mesh", vd, a, b, format!("{}ms-a{}-b{}", tag(vd), tag(a), tag(b)));
    }
    for m in meshes.iter().skip(1) {
        let dir = m["dir"].as_str().unwrap_or("").to_string();
        add(&dir, vd, 0.0, 0.0, format!("{}ms-{dir}", tag(vd)));
    }
    for m in meshes.iter_mut() {
        let d = domain(s, m["cells"].as_f64().unwrap_or(s.cells));
        m["domain"] = json!({"lo": d.lo, "hi": d.hi, "n": d.n});
    }
    Plan { meshes, runs }
}

fn domain_of(m: &Value) -> Domain {
    let a = |k: &str| [0, 1, 2].map(|i| m["domain"][k][i].as_f64().unwrap_or(0.0));
    let n = [0, 1, 2].map(|i| m["domain"]["n"][i].as_u64().unwrap_or(2));
    Domain { lo: a("lo"), hi: a("hi"), n }
}

fn readme(s: &Setup, p: &Plan) -> String {
    let mut l: Vec<String> = vec![
        format!("# OpenFOAM case: {}", s.name), String::new(),
        "Written by Subshape for openfoam.org 13 (foamRun, incompressibleFluid, steady, k-omega SST).".into(),
        "One-phase: the craft is deep. Case frame: x forward, y to port, z up; origin at B.".into(), String::new(),
        "Run: load the OpenFOAM environment, then ./Allrun (meshes, then each run). Then:".into(),
        "`subshape cfd-import <this folder>` or the plugin entry Sub CFD with step import.".into(), String::new(),
        format!("Hull: L {:.4} m, D {:.4} m, S {:.4} m2. Water: rho {:.3} kg/m3, nu {} m2/s.", s.l, s.d, s.s, s.rho, sci_n(s.nu, 4)),
        String::new(), "| Mesh | h0 m | cells (background) |".into(), "| --- | --- | --- |".into(),
    ];
    for m in &p.meshes {
        let d = domain_of(m);
        l.push(format!("| {} | {:.4} | {} x {} x {} |", m["dir"].as_str().unwrap_or(""), s.l / m["cells"].as_f64().unwrap_or(1.0),
                       d.n[0], d.n[1], d.n[2]));
    }
    l.extend([String::new(), "| Run | mesh | V m/s | alpha deg | beta deg | Re |".into(), "| --- | --- | --- | --- | --- | --- |".into()]);
    let n = |v: &Value| v.as_f64().unwrap_or(0.0);
    for r in &p.runs {
        l.push(format!("| {} | {} | {} | {} | {} | {} |", r["dir"].as_str().unwrap_or(""), r["mesh"].as_str().unwrap_or(""),
                       g(n(&r["speed"])), g(n(&r["alpha"])), g(n(&r["beta"])), sci_n(n(&r["Re"]), 3)));
    }
    l.extend([String::new(), "Results are not from approved software. Check them before design use.".into(), String::new()]);
    l.join("\n")
}

/// All the files of the case (paths relative to the case folder), as `cfd.case_files`.
pub fn case_files(s: &Setup, stl: &[u8]) -> Vec<(String, Vec<u8>)> {
    let p = plan(s);
    let mut out: Vec<(String, Vec<u8>)> = vec![];
    let mut put = |k: String, v: String| out.push((k, v.into_bytes()));
    let mut stls = vec![];
    for m in &p.meshes {
        let d = domain_of(m);
        let dir = m["dir"].as_str().unwrap_or("");
        stls.push(format!("{dir}/constant/geometry/hull.stl"));
        put(format!("{dir}/system/blockMeshDict"), block_mesh(&d));
        put(format!("{dir}/system/snappyHexMeshDict"), snappy(s, &d));
        put(format!("{dir}/system/surfaceFeaturesDict"), surface_features());
        put(format!("{dir}/system/controlDict"), mesh_control());
        put(format!("{dir}/system/fvSchemes"), fv_schemes());
        put(format!("{dir}/system/fvSolution"), fv_solution());
        put(format!("{dir}/system/decomposeParDict"), decompose(s.processors));
        for (k, v) in constant(s).into_iter().chain(fields(s, [-1.0, 0.0, 0.0])) {
            put(format!("{dir}/{k}"), v);
        }
        put(format!("{dir}/Allmesh"), ALLMESH.into());
    }
    for r in &p.runs {
        let dir = r["dir"].as_str().unwrap_or("");
        let u = [0, 1, 2].map(|i| r["U"][i].as_f64().unwrap_or(0.0));
        put(format!("{dir}/system/controlDict"), run_control(s));
        put(format!("{dir}/system/fvSchemes"), fv_schemes());
        put(format!("{dir}/system/fvSolution"), fv_solution());
        put(format!("{dir}/system/decomposeParDict"), decompose(s.processors));
        for (k, v) in constant(s).into_iter().chain(fields(s, u)) {
            put(format!("{dir}/{k}"), v);
        }
        put(format!("{dir}/Allrun"), allrun_run(r["mesh"].as_str().unwrap_or("mesh"), s.processors));
        put(format!("{dir}/forces.dat"), NO_FORCES.into());
    }
    let dirs = |v: &[Value]| v.iter().map(|m| m["dir"].as_str().unwrap_or("").to_string()).collect::<Vec<_>>();
    put("Allrun".into(), allrun_top(&dirs(&p.meshes), &dirs(&p.runs)));
    put("Allclean".into(), ALLCLEAN.into());
    put("README.md".into(), readme(s, &p));
    let desc = json!({"format": FORMAT, "setup": s.to_json(), "meshes": p.meshes, "runs": p.runs});
    put("subshape-cfd.json".into(), serde_json::to_string_pretty(&desc).unwrap_or_default() + "\n");
    for path in stls {
        out.push((path, stl.to_vec()));
    }
    out
}

// -- import (UW-52, UW-53) ------------------------------------------------------------------------

fn pyround(x: f64) -> i64 {
    // Python's round(): half to even.
    let r = x.round();
    if (x - x.trunc()).abs() == 0.5 { (2.0 * (x / 2.0).round()) as i64 } else { r as i64 }
}

/// The forces of one run (rows of `read_forces`), as `cfd.result`.
pub fn result(setup: &Value, run: &Value, rows: &[[f64; 13]]) -> Value {
    let num = |v: &Value| v.as_f64().unwrap_or(0.0);
    let n = rows.len();
    let m = pyround(n as f64 * AVERAGE).max(1) as usize;
    let tail = &rows[n.saturating_sub(m)..];
    let c = tail.len() as f64;
    let mut fm = [0.0; 3];
    let mut mm = [0.0; 3];
    for r in tail {
        for k in 0..3 {
            fm[k] += r[1 + k] + r[4 + k];
            mm[k] += r[7 + k] + r[10 + k];
        }
    }
    let (fm, mm) = (fm.map(|x| x / c), mm.map(|x| x / c));
    let u = [0, 1, 2].map(|i| num(&run["U"][i]));
    let v = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
    let flow = u.map(|x| x / v);
    let drags: Vec<f64> = tail.iter().map(|r| (0..3).map(|k| (r[1 + k] + r[4 + k]) * flow[k]).sum()).collect();
    let drag = drags.iter().sum::<f64>() / c;
    let up = [-flow[0] * flow[2], -flow[1] * flow[2], 1.0 - flow[2] * flow[2]];
    let ul = (up[0] * up[0] + up[1] * up[1] + up[2] * up[2]).sqrt();
    let lift = if ul > 1e-12 { (0..3).map(|k| fm[k] * up[k] / ul).sum() } else { 0.0 };
    let q = 0.5 * num(&setup["rho"]) * v * v;
    let re = v * num(&setup["L"]) / num(&setup["nu"]);
    let cf = 0.075 / (re.log10() - 2.0).powi(2);
    let ct = drag / (q * num(&setup["S"]));
    let (lo, hi) = drags.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(*x), b.max(*x)));
    let spread = if drag != 0.0 { (hi - lo) / drag.abs() * 100.0 } else { 0.0 };
    let dir = run["dir"].as_str().unwrap_or("");
    let its = setup["iterations"].as_u64().unwrap_or(0) as usize;
    let mut notes = vec![];
    if n < its {
        notes.push(format!("{dir}: {n} of {its} iterations (converged early, or not finished)"));
    }
    if spread > 2.0 {
        notes.push(format!("{dir}: the drag changes {spread:.1} % over the last {} iterations; run longer", tail.len()));
    }
    // Fossen body frame: x fwd, y stbd, z down.
    let fossen = json!({"X": fm[0], "Y": -fm[1], "Z": -fm[2], "K": mm[0], "M": -mm[1], "N": -mm[2]});
    json!({"dir": dir, "mesh": run["mesh"], "speed": run["speed"], "alpha": run["alpha"], "beta": run["beta"],
           "iterations": n, "force": fm, "moment": mm, "fossen": fossen, "drag": drag, "lift": lift, "CT": ct,
           "CF_ittc": cf, "form_factor": ct / cf, "spread": spread, "notes": notes})
}

fn slope(xs: &[f64], ys: &[f64]) -> Value {
    let d: f64 = xs.iter().map(|x| x * x).sum();
    if d > 0.0 { json!(xs.iter().zip(ys).map(|(x, y)| x * y).sum::<f64>() / d) } else { Value::Null }
}

/// The form factor and the lift derivatives Z_uw, M_uw, Y_uv, N_uv (Fossen, about B), as `cfd.derivatives`.
pub fn derivatives(results: &[Value]) -> Value {
    let num = |v: &Value| v.as_f64().unwrap_or(0.0);
    let on_base = |r: &&Value| r["mesh"] == "mesh";
    let base: Vec<&Value> = results.iter().filter(on_base).filter(|r| num(&r["alpha"]) == 0.0 && num(&r["beta"]) == 0.0).collect();
    let ff = if base.is_empty() { Value::Null } else { json!(base.iter().map(|r| num(&r["form_factor"])).sum::<f64>() / base.len() as f64) };
    let mut out = json!({"form_factor": ff, "form_factor_runs": base.len()});
    let uvw = |r: &Value| {
        let (a, b, v) = (num(&r["alpha"]).to_radians(), num(&r["beta"]).to_radians(), num(&r["speed"]));
        (v * a.cos() * b.cos(), v * b.sin(), v * a.sin() * b.cos())
    };
    let pitch: Vec<&Value> = results.iter().filter(on_base).filter(|r| num(&r["alpha"]) != 0.0 && num(&r["beta"]) == 0.0).collect();
    let yaw: Vec<&Value> = results.iter().filter(on_base).filter(|r| num(&r["beta"]) != 0.0 && num(&r["alpha"]) == 0.0).collect();
    if !pitch.is_empty() {
        let uw: Vec<f64> = pitch.iter().map(|r| { let (u, _, w) = uvw(r); u * w }).collect();
        out["Z_uw"] = slope(&uw, &pitch.iter().map(|r| num(&r["fossen"]["Z"])).collect::<Vec<_>>());
        out["M_uw"] = slope(&uw, &pitch.iter().map(|r| num(&r["fossen"]["M"])).collect::<Vec<_>>());
    }
    if !yaw.is_empty() {
        let uv: Vec<f64> = yaw.iter().map(|r| { let (u, v, _) = uvw(r); u * v }).collect();
        out["Y_uv"] = slope(&uv, &yaw.iter().map(|r| num(&r["fossen"]["Y"])).collect::<Vec<_>>());
        out["N_uv"] = slope(&uv, &yaw.iter().map(|r| num(&r["fossen"]["N"])).collect::<Vec<_>>());
    }
    out
}

/// The convergence of C_T on the three meshes at the design speed, as `cfd.mesh_study`.
pub fn mesh_study(results: &[Value], design: f64) -> Value {
    let num = |v: &Value| v.as_f64().unwrap_or(f64::NAN);
    let at = |m: &str| results.iter().rev()
        .find(|r| r["mesh"] == m && (num(&r["speed"]) - design).abs() < 1e-9 && num(&r["alpha"]) == 0.0 && num(&r["beta"]) == 0.0)
        .map(|r| num(&r["CT"]));
    let (Some(s1), Some(s2), Some(s3)) = (at("mesh-fine"), at("mesh"), at("mesh-coarse")) else { return Value::Null };
    let (e21, e32) = (s2 - s1, s3 - s2);
    let mut out = json!({"speed": design, "CT_fine": s1, "CT_medium": s2, "CT_coarse": s3, "R": null, "kind": "",
                         "order": null, "error_fine_pct": null, "CT_extrapolated": null});
    if e32 == 0.0 {
        out["kind"] = json!("no change from coarse to medium");
        return out;
    }
    let r = e21 / e32;
    out["R"] = json!(r);
    if 0.0 < r && r < 1.0 {
        let ratio = std::f64::consts::SQRT_2;
        let p = (1.0 / r).ln() / ratio.ln();
        let d = e21 / (ratio.powf(p) - 1.0);
        out["kind"] = json!("monotonic convergence");
        out["order"] = json!(p);
        out["error_fine_pct"] = json!((d / s1).abs() * 100.0);
        out["CT_extrapolated"] = json!(s1 - d);
    } else if -1.0 < r && r < 0.0 {
        out["kind"] = json!("oscillating convergence");
    } else {
        out["kind"] = json!("divergence");
    }
    out
}

/// The results of a case: `read` gives the bytes of a file of the case folder. As `cfd.read_results`.
pub fn read_results(read: &dyn Fn(&str) -> Result<Vec<u8>, String>) -> Result<Value, String> {
    let desc: Value = serde_json::from_slice(&read("subshape-cfd.json")?).map_err(|e| e.to_string())?;
    if desc["format"] != FORMAT {
        return Err("not a Subshape OpenFOAM case".into());
    }
    let setup = &desc["setup"];
    let mut res = vec![];
    let mut notes: Vec<Value> = vec![];
    for r in desc["runs"].as_array().into_iter().flatten() {
        let dir = r["dir"].as_str().unwrap_or("");
        let rows = read_forces(&String::from_utf8_lossy(&read(&format!("{dir}/forces.dat"))?));
        if rows.is_empty() {
            notes.push(json!(format!("{dir}: no forces yet")));
            continue;
        }
        let x = result(setup, r, &rows);
        notes.extend(x["notes"].as_array().cloned().unwrap_or_default());
        res.push(x);
    }
    let v = setup["design_speed"].as_f64().filter(|v| *v > 0.0).unwrap_or_else(|| {
        setup["speeds"].as_array().into_iter().flatten().filter_map(Value::as_f64).fold(f64::NEG_INFINITY, f64::max)
    });
    Ok(json!({"setup": setup, "runs": res, "derivatives": derivatives(&res), "mesh_study": mesh_study(&res, v), "notes": notes}))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_g() {
        for (v, s) in [(1.5, "1.5"), (2.0, "2"), (0.0, "0"), (-4.0, "-4"), (1e-5, "1e-05"), (1234567.0, "1.23457e+06"), (0.25, "0.25")] {
            assert_eq!(g(v), s);
        }
        assert_eq!(sci_n(1.1e-6, 4), "1.1000e-06");
    }

    #[test]
    fn slope_through_zero() {
        let rs: Vec<Value> = [-4.0, 4.0].iter().map(|a: &f64| {
            let (u, w) = (a.to_radians().cos(), a.to_radians().sin());
            json!({"mesh": "mesh", "speed": 1.0, "alpha": a, "beta": 0.0, "form_factor": 1.2,
                   "fossen": {"Z": -30.0 * u * w, "M": 5.0 * u * w}})
        }).collect();
        let d = derivatives(&rs);
        assert!((d["Z_uw"].as_f64().unwrap() + 30.0).abs() < 1e-9);
        assert!((d["M_uw"].as_f64().unwrap() - 5.0).abs() < 1e-9);
        assert!(d["form_factor"].is_null());
    }
}
