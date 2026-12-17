"""UW-89: the entry sub-report writes one PDF of all the results (box submarine of V-39 with its
loading data, and the AUV of S1 to S4)."""

from __future__ import annotations

import os
import zipfile
from pathlib import Path
import pathlib

import pytest

from test_v39_ballast import CONDS, ITEMS, TANKS, _box_sub

PKG = Path(__file__).resolve().parents[1] / "plugin" / "subshape"
if not (PKG / "subshape.wasm").exists():
    pytest.skip("the plugin is not built (plugin/build.sh)", allow_module_level=True)


@pytest.fixture
def installed(tmp_path, monkeypatch):
    """The plugin installed as the app does, with an approved export folder."""
    from marinekit.cad import Cad

    data = tmp_path / "data"
    data.mkdir()
    monkeypatch.setenv("XDG_DATA_HOME", str(data))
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

        yield cad, run, out


def _pages(pdf: bytes) -> int:
    return pdf.count(b"/Type /Page") - pdf.count(b"/Type /Pages")


def test_report_of_the_box_submarine(installed):
    cad, run, out = installed
    _box_sub(cad, drop=True)
    for i in ITEMS:
        run("weight-item", name=i["name"], mass_kg=i["mass"] * 1000, x_m=i["lcg"], y_m=i["tcg"], z_m=i["vcg"])
    for t in TANKS:
        b = t["box"]
        run("tank", name=t["name"], kind=t["kind"],
            **{f"box_{k}_{e}_m": b[k][j] for k in "xyz" for j, e in enumerate(("from", "to"))})
    for c in CONDS:
        run("condition", name=c["name"], items=",".join(c["items"]) or "none")
    run("hatch", name="Hatch", x_m=2.0, y_m=0.0, z_m=1.0)
    r = run("sub-report", name="box-report", water="fresh", speeds="0.5:2:0.5", criteria="abs-submersible", note=True)
    pdf = (out / "box-report.pdf").read_bytes()
    assert pdf.startswith(b"%PDF") and r["written"] and r["bytes"] == len(pdf)
    assert r["pages"] == len(r["parts"]) == _pages(pdf)
    for part in ("Cover and summary", "Submerged state", "Buoyancy against depth", "Equilibrium polygon"):
        assert part in r["parts"], (part, r["parts"], r["skipped"])
    # All three conditions; the Payload condition is nearly awash at 90 % main tank fill, and that
    # failed cut search must not spoil the next analyses in the same run.
    for c in CONDS:
        assert f"Diving: {c['name']}" in r["parts"], (r["parts"], r["skipped"])
    items = {s["item"]: s for s in r["summary"]}
    crit = [s for k, s in items.items() if "abs-submersible" in k or "ABS" in k]
    assert "Mass" in items and crit, list(items)
    assert all(s["value"] in ("PASS", "FAIL") for s in crit), crit
    if os.environ.get("SUBSHAPE_REPORT_COPY"):
        (pathlib.Path(os.environ["SUBSHAPE_REPORT_COPY"]) / "box-submarine-report.pdf").write_bytes(pdf)
    assert any(s.startswith("Thruster layout") for s in r["skipped"]) or "Thruster layout" not in r["parts"]


def test_report_of_the_auv(installed):
    cad, run, out = installed
    run("myring-hull")
    run("fins")
    r = run("sub-report", name="auv-report", note=False)
    pdf = (out / "auv-report.pdf").read_bytes()
    assert r["pages"] == _pages(pdf) >= 4
    assert any("no conditions" in s for s in r["skipped"])
    with pytest.raises(Exception, match="file name"):
        run("sub-report", name="bad/name")
