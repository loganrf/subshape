"""S3b: the plugin entry dof-model against the Python package (same design, same model)."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path

import pytest

from subshape import assembly, dof
from subshape.water import SEAWATER

from conftest import component

PKG = Path(__file__).resolve().parents[1] / "plugin" / "subshape"
if not (PKG / "subshape.wasm").exists():
    pytest.skip("the plugin is not built (plugin/build.sh)", allow_module_level=True)


def entry(cad, which, **params):
    approval = cad.call("plugin.inspect", path=str(PKG))["approval"]
    r = cad.call("plugin.run", path=str(PKG), approval=approval, entry=which, params=params)
    return r.get("result", r)


@pytest.fixture
def auv(cad):
    entry(cad, "myring-hull")
    entry(cad, "fins", span=80, root_chord=100, tip_chord=60, x=150, sweep=20)
    component(cad, "Battery", {"subshape.role": "mass-item", "subshape.mass_kg": "8",
                               "subshape.cg_mm": "700,0,-20"},
              lambda c: c.box("Pack", 200, 60, 60, [600, -30, -50]))
    return cad


@pytest.mark.parametrize("origin", ["cb", "cg"])
def test_dof_model_matches_python(auv, origin):
    r = entry(auv, "dof-model", water="seawater", depth=20, speed=1.5, origin=origin, panels=800,
              write_files=False, note=False)
    py = dof.from_design(auv, assembly.read(auv), SEAWATER, depth=20, speed=1.5, origin=origin,
                         panels=800).as_dict()
    assert r["origin"] == origin
    assert r["mass"] == pytest.approx(py["mass"], rel=1e-6)
    assert r["B"] == pytest.approx(py["B"], rel=1e-4)
    for i in range(6):
        for j in range(6):
            assert r["M_RB"][i][j] == pytest.approx(py["M_RB"][i][j], rel=1e-4, abs=1e-6)
    # Same method; the host meshes may differ a little (tessellation, refinement order).
    c, q = r["coefficients"], py["coefficients"]
    for k in ("X_udot", "Y_vdot", "Z_wdot", "M_qdot", "N_rdot"):
        assert c[k] == pytest.approx(q[k], rel=0.03), k
    for k in ("X_uu", "Y_uv", "Z_uw", "Y_uudr", "Z_uuds", "M_uuds", "N_uudr"):
        assert c[k] == pytest.approx(q[k], rel=1e-3), k
    for k in ("Y_vv", "Z_ww", "M_qq", "N_rr"):
        assert c[k] == pytest.approx(q[k], rel=0.03), k
    doc = auv.call("storage.get", plugin="subshape")["document"]
    assert doc["dof"]["origin"] == origin


@pytest.fixture
def home(tmp_path, monkeypatch):
    """A scratch data folder, so that the test does not change the user's installed plugins."""
    data = tmp_path / "data"
    data.mkdir()
    monkeypatch.setenv("XDG_DATA_HOME", str(data))
    return data


def test_dof_model_files(home, tmp_path):
    """A plugin writes files only in an approved folder: install the package as the app does."""
    from marinekit.cad import Cad

    out = tmp_path / "out"
    out.mkdir()
    package = tmp_path / "subshape.zip"
    with zipfile.ZipFile(package, "w", zipfile.ZIP_DEFLATED) as z:
        for f in [PKG / "plugin.json", PKG / "subshape.wasm", *sorted((PKG / "icons").glob("*.svg"))]:
            z.write(f, f"subshape/{f.relative_to(PKG)}")
    with Cad.headless(allow_paths=[tmp_path, PKG]) as cad:
        dry = cad.call("plugin.install", path=str(package), dry_run=True)
        assert dry["permissions"]["files"] == [{"name": "exports", "read": True, "write": True}]
        cad.call("plugin.install", path=str(package), approval=dry["approval"], archive=dry["archive"], replace=True,
                 approve={"folders": [{"name": "exports", "path": str(out), "read": True, "write": True}]})
        folder = dry["folder"]
        approval = cad.call("plugin.inspect", path=folder)["approval"]

        def run(which, **params):
            r = cad.call("plugin.run", path=folder, approval=approval, entry=which, params=params)
            return r.get("result", r)

        run("myring-hull")
        run("fins")
        r = run("dof-model", panels=400, name="auv-model", note=True)
        assert r["files"] == ["auv-model.json", "auv-model.yaml"]
        js = json.loads((out / "auv-model.json").read_text())
        assert js["coefficients"]["Z_wdot"] == pytest.approx(r["coefficients"]["Z_wdot"])
        yml = (out / "auv-model.yaml").read_text()
        assert "Z_wdot:" in yml and "M_RB:" in yml
        with pytest.raises(Exception, match="file name"):
            run("dof-model", panels=400, name="bad/name")
