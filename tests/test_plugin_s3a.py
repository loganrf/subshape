"""S3a: the plugin entry sub-cfd against the Python package: the same case files, the same import,
and the kept CFD values in sub-drag and dof-model."""

from __future__ import annotations

import json
import re
import zipfile
from pathlib import Path

import pytest

from subshape import assembly, cfd
from subshape.water import SEAWATER

from test_v36_cfd import TRUE, synthetic_case

PKG = Path(__file__).resolve().parents[1] / "plugin" / "subshape"
if not (PKG / "subshape.wasm").exists():
    pytest.skip("the plugin is not built (plugin/build.sh)", allow_module_level=True)

SPEEDS, ANGLES = [1.0, 1.5], [[4.0, 0.0], [0.0, 4.0]]


@pytest.fixture
def home(tmp_path, monkeypatch):
    data = tmp_path / "data"
    data.mkdir()
    monkeypatch.setenv("XDG_DATA_HOME", str(data))
    return data


def _numbers_close(a, b):
    if isinstance(a, dict):
        assert set(a) == set(b), (set(a) ^ set(b))
        for k in a:
            _numbers_close(a[k], b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            _numbers_close(x, y)
    elif isinstance(a, float) or isinstance(b, float):
        assert a == pytest.approx(b, rel=1e-4, abs=1e-9)
    else:
        assert a == b


def _text_close(a: str, b: str, rel: str):
    """The same text; numbers may differ in the last digits (the plugin's water table gives ν to
    about 1e-5 of gsw)."""
    if a == b:
        return
    ta, tb = re.split(r"([-+0-9.eE]+)", a), re.split(r"([-+0-9.eE]+)", b)
    assert len(ta) == len(tb), rel
    for x, y in zip(ta, tb):
        if x != y:
            assert float(x) == pytest.approx(float(y), rel=1e-4), rel


def test_sub_cfd_case_and_import(home, tmp_path):
    from marinekit.cad import Cad

    out = tmp_path / "out"
    out.mkdir()
    package = tmp_path / "subshape.zip"
    with zipfile.ZipFile(package, "w", zipfile.ZIP_DEFLATED) as z:
        for f in [PKG / "plugin.json", PKG / "subshape.wasm", *sorted((PKG / "icons").glob("*.svg"))]:
            z.write(f, f"subshape/{f.relative_to(PKG)}")
    with Cad.headless(allow_paths=[tmp_path, PKG]) as cad:
        dry = cad.call("plugin.install", path=str(package), dry_run=True)
        cad.call("plugin.install", path=str(package), approval=dry["approval"], archive=dry["archive"], replace=True,
                 approve={"folders": [{"name": "exports", "path": str(out), "read": True, "write": True}]})
        folder = dry["folder"]
        approval = cad.call("plugin.inspect", path=folder)["approval"]

        def run(which, **params):
            r = cad.call("plugin.run", path=folder, approval=approval, entry=which, params=params)
            return r.get("result", r)

        run("myring-hull")
        run("fins")
        r = run("sub-cfd", step="case", name="auv-cfd", speeds="1, 1.5", angles="4,0; 0,4", note=True)
        assert r["written"] and r["runs"][0]["dir"] == "run-1ms"
        s, stl = cfd.setup_from_design(cad, assembly.read(cad), SEAWATER, 0.0, SPEEDS, ANGLES, name="auv-cfd")
        py = cfd.case_files(s, stl)
        case = out / "auv-cfd"
        written = sorted(str(p.relative_to(case)) for p in case.rglob("*") if p.is_file())
        assert written == sorted(py)
        for rel, data in py.items():
            got = (case / rel).read_bytes()
            if rel.endswith(".stl"):
                assert got[:5] != b"solid" and len(got) == 84 + 50 * int.from_bytes(got[80:84], "little")
            elif rel == "subshape-cfd.json":
                _numbers_close(json.loads(got), json.loads(data))
            else:
                _text_close(got.decode(), data, rel)

        # Forces from known derivatives, then the import.
        synthetic_case(tmp_path / "py", s)
        for d in (tmp_path / "py").glob("run-*/forces.dat"):
            (case / d.parent.name / "forces.dat").write_bytes(d.read_bytes())
        imp = run("sub-cfd", step="import", name="auv-cfd", note=True)
        ref = cfd.read_results(case)
        _numbers_close(imp["derivatives"], ref["derivatives"])
        for a, b in zip(imp["runs"], ref["runs"]):
            _numbers_close(a, b)
        assert imp["derivatives"]["Z_uw"] == pytest.approx(TRUE["Z_uw"], rel=1e-9)
        assert imp["derivatives"]["form_factor"] == pytest.approx(TRUE["form_factor"], rel=1e-4)

        # The kept values go into drag and the 6-DOF model; use_cfd off gives the empirical model.
        dr = run("sub-drag", speeds="1.5", note=False, draw=False)
        base = run("sub-drag", speeds="1.5", note=False, draw=False, use_cfd=False)
        row, row0 = dr["rows"][0], base["rows"][0]
        assert row["fins"] == 0 and row0["fins"] > 0
        assert row["cd_hull"] == pytest.approx(row["cf"] * imp["derivatives"]["form_factor"], rel=1e-9)
        m = run("dof-model", panels=400, write_files=False, note=False)
        c = m["coefficients"]
        assert c["Z_uw"] == pytest.approx(TRUE["Z_uw"]) and c["M_uw"] == pytest.approx(TRUE["M_uw"])   # origin at B
        assert m["lift"]["cfd"]["Y_uv"] == pytest.approx(TRUE["Y_uv"])
        with pytest.raises(Exception, match="no-case"):
            run("sub-cfd", step="import", name="no-case")
