"""S3a: the one-phase OpenFOAM case (UW-50, UW-51), the import of its forces with the form
factor and the lift derivatives (UW-52), and the mesh study (UW-53). The import is checked with
forces made from known derivatives; V-36 against the SUBOFF data needs a real OpenFOAM run."""

from __future__ import annotations

import json
import math

import numpy as np
import pytest

from subshape import cfd
from subshape.drag import DragModel, Fin, Hull, ittc57, kinematic_viscosity
from subshape.water import FRESH

L, D = 4.356, 0.508            # SUBOFF bare hull (DARPA AFF-1)
NU, RHO = 1.0e-6, 998.0


def _setup(**kw) -> cfd.Setup:
    base = dict(name="suboff", L=L, D=D, S=5.98, x_nose=2.2, x_tail=-2.156, rho=RHO, nu=NU, speeds=[1.0, 2.0],
                angles=[[4.0, 0.0], [8.0, 0.0], [0.0, 4.0], [0.0, 8.0]], design_speed=2.0)
    base.update(kw)
    return cfd.Setup(**base)


def test_water_velocity_frame():
    # α > 0: the nose is up, so the water comes from below and ahead: +z in the case frame.
    u = cfd.water_velocity(2.0, 10.0, 0.0)
    assert u[0] == pytest.approx(-2 * math.cos(math.radians(10))) and u[2] > 0 and u[1] == 0
    # β > 0: the water comes from starboard, which is −y (y to port): the flow goes to +y.
    assert cfd.water_velocity(2.0, 0.0, 5.0)[1] > 0


def test_case_files():
    s = _setup(mesh_study=True, processors=4)
    files = cfd.case_files(s, b"solid hull\nendsolid hull\n")
    desc = json.loads(files["subshape-cfd.json"])
    dirs = [r["dir"] for r in desc["runs"]]
    assert dirs == ["run-1ms", "run-2ms", "run-2ms-a4-b0", "run-2ms-a8-b0", "run-2ms-a0-b4", "run-2ms-a0-b8",
                    "run-2ms-mesh-coarse", "run-2ms-mesh-fine"]
    assert [m["dir"] for m in desc["meshes"]] == ["mesh", "mesh-coarse", "mesh-fine"]
    for m in desc["meshes"]:
        assert f"{m['dir']}/constant/geometry/hull.stl" in files and f"{m['dir']}/Allmesh" in files
    assert "freestreamVelocity" in files["run-2ms-a4-b0/0/U"]
    assert "uniform (-1.995128 0 0.139513)" in files["run-2ms-a4-b0/0/U"]
    assert "nutUSpaldingWallFunction" in files["run-1ms/0/nut"]
    assert "runParallel foamRun" in files["run-1ms/Allrun"] and "../mesh-fine/" in files["run-2ms-mesh-fine/Allrun"]
    assert "numberOfSubdomains 4;" in files["mesh/system/decomposeParDict"]
    assert files["run-1ms/forces.dat"].startswith("#")
    # The domain: 1.5 L ahead, 4 L astern, 1.5 L to each side; cubes of L/12.
    n = desc["meshes"][0]["domain"]["n"]
    assert n == [math.ceil((2.2 + 1.5 * L - (-2.156 - 4 * L)) / (L / 12)), 36, 36]
    assert "Re" in desc["runs"][0] and desc["runs"][1]["Re"] == pytest.approx(2.0 * L / NU)


def test_checks():
    for bad in (dict(speeds=[]), dict(angles=[[40.0, 0.0]]), dict(cells=2.0), dict(iterations=10)):
        with pytest.raises(ValueError):
            cfd.case_files(_setup(**bad), b"")


def _forces(u, f_case, m_case, n=200):
    """A forces.dat whose last rows give f_case and m_case (pressure 70 %, viscous 30 %)."""
    rows = []
    for i in range(n):
        k = 1 + (0.5 if i < n // 2 else 0.0)      # the start of the run is not at the mean
        p, v = 0.7 * k * np.asarray(f_case), 0.3 * k * np.asarray(f_case)
        mp, mv = 0.7 * k * np.asarray(m_case), 0.3 * k * np.asarray(m_case)
        rows.append(f"{i + 1} (({p[0]} {p[1]} {p[2]}) ({v[0]} {v[1]} {v[2]})) (({mp[0]} {mp[1]} {mp[2]}) ({mv[0]} {mv[1]} {mv[2]}))")
    return "# Forces\n" + "\n".join(rows) + "\n"


#: The derivatives of the synthetic runs (Fossen, about B).
TRUE = {"Z_uw": -38.0, "M_uw": 21.0, "Y_uv": -38.0, "N_uv": -21.0, "form_factor": 1.18}


def synthetic_case(folder, s: cfd.Setup):
    """Writes the case and forces from TRUE: an axial force C_F(1+k) q S cos α cos β, plus the lift."""
    cfd.write_case(folder, cfd.case_files(s, b"solid hull\nendsolid hull\n"))
    desc = json.loads((folder / "subshape-cfd.json").read_text())
    for r in desc["runs"]:
        v, a, b = r["speed"], math.radians(r["alpha"]), math.radians(r["beta"])
        u, sv, w = v * math.cos(a) * math.cos(b), v * math.sin(b), v * math.sin(a) * math.cos(b)
        q = 0.5 * s.rho * v * v
        cf = 0.075 / (math.log10(v * s.L / s.nu) - 2) ** 2
        k = {"mesh": 1.0, "mesh-coarse": 1.04, "mesh-fine": 0.99}[r["mesh"]]
        drag = cf * TRUE["form_factor"] * k * q * s.S
        # The axial force only (body x), so the body-frame Y and Z come from TRUE alone.
        f = np.array([drag * r["U"][0] / v, 0.0, 0.0])
        # Fossen (x fwd, y stbd, z down) to the case frame (x fwd, y port, z up): y and z change sign.
        f += np.array([0.0, -TRUE["Y_uv"] * u * sv, -TRUE["Z_uw"] * u * w])
        m = np.array([0.0, -TRUE["M_uw"] * u * w, -TRUE["N_uv"] * u * sv])
        (folder / r["dir"] / "forces.dat").write_text(_forces(r["U"], f, m))
    return desc


def test_import_gives_the_derivatives(tmp_path):
    s = _setup(mesh_study=True)
    synthetic_case(tmp_path, s)
    r = cfd.read_results(tmp_path)
    assert len(r["runs"]) == 8 and not [n for n in r["notes"] if "no forces" in n]
    d = r["derivatives"]
    assert d["form_factor"] == pytest.approx(TRUE["form_factor"], rel=1e-9) and d["form_factor_runs"] == 2
    for k in ("Z_uw", "M_uw", "Y_uv", "N_uv"):
        assert d[k] == pytest.approx(TRUE[k], rel=1e-9), k
    run = next(x for x in r["runs"] if x["dir"] == "run-2ms-a8-b0")
    assert run["lift"] > 0                                     # nose up: the lift is up
    ms = r["mesh_study"]
    assert ms["kind"] == "monotonic convergence" and ms["CT_extrapolated"] < ms["CT_fine"]
    # The first half of the rows is not used (only the last 10 %).
    assert run["spread"] == pytest.approx(0.0, abs=1e-9)


def test_import_with_no_forces(tmp_path):
    s = _setup(angles=[])
    cfd.write_case(tmp_path, cfd.case_files(s, b""))
    r = cfd.read_results(tmp_path)
    assert r["runs"] == [] and r["derivatives"]["form_factor"] is None
    assert r["notes"] == ["run-1ms: no forces yet", "run-2ms: no forces yet"]


def test_drag_with_the_cfd_form_factor():
    hull = Hull(length=L, diameter=D, area=5.98, names=["Hull"])
    fin = Fin(name="F", area=0.1, chord=0.2, tc=0.12, side=0.05, plan=0.05, centre=[0.0, 0.0, 0.0])
    m = DragModel(hull=hull, fins=[fin])
    base = m.at(2.0, FRESH)
    m.cfd_form_factor = 1.2
    r = m.at(2.0, FRESH)
    rho, nu = FRESH.density(0.0), kinematic_viscosity(FRESH, 0.0)
    cf = ittc57(2.0 * L / nu)
    assert r.hull == pytest.approx(0.5 * rho * 4 * cf * 1.2 * (5.98 + 0.1)) and r.fins == 0
    assert r.total != base.total


def test_suboff_geometry():
    """The SUBOFF bare hull of V-36: Groves et al. (1989). L 4.356 m, D 0.508 m, S 5.998 m² (as quoted
    with the hull, Table 1 of the Brodogradnja SUBOFF paper)."""
    from subshape import suboff

    for x in (3.333333, 10.645833, 13.979167):          # the parts meet with no step
        assert suboff.radius_ft(x - 1e-7) == pytest.approx(suboff.radius_ft(x + 1e-7), abs=1e-6)
    p, t = suboff.mesh()
    v0, v1, v2 = p[t[:, 0]], p[t[:, 1]], p[t[:, 2]]
    area = 0.5 * np.linalg.norm(np.cross(v1 - v0, v2 - v0), axis=1).sum()
    assert np.ptp(p[:, 0]) == pytest.approx(4.356, abs=1e-3) and 2 * p[:, 1].max() == pytest.approx(0.508, abs=1e-4)
    assert area == pytest.approx(5.998, rel=0.005)
    assert np.einsum("ij,ij->", v0, np.cross(v1, v2)) > 0


#: DTMB tow-tank resistance of the bare hull (config. 1, model 5470, tripwire at 5 % of length):
#: Liu and Huang (1998), CRDKNSWC/HD-1298-11, Table 14. (knots, N)
TANK_AFF1 = [(5.92, 87.40), (10.00, 242.2), (11.84, 332.9), (13.92, 451.5), (16.00, 576.9), (17.99, 697.0)]
KNOT = 1852 / 3600


def test_v36_suboff_against_the_tank():
    """V-36: the default case in OpenFOAM gives the bare-hull resistance within 10 % of the tank
    (the run is not part of CI: its import is kept in tests/data)."""
    from pathlib import Path

    d = json.loads((Path(__file__).parent / "data" / "v36_suboff_openfoam11.json").read_text())
    runs = {round(r["speed"] / KNOT, 2): r for r in d["runs"]}
    errors = []
    for kn, n in TANK_AFF1:
        r = runs[kn]
        errors.append(r["drag"] / n - 1)
        assert abs(errors[-1]) < 0.10, kn
        assert r["CT"] == pytest.approx(r["drag"] / (0.5 * d["water"]["rho"] * r["speed"] ** 2 * d["S"]), rel=1e-9)
    assert -0.08 < float(np.mean(errors)) < 0.0          # 4.7 % low on average (tripwire, water temperature)
