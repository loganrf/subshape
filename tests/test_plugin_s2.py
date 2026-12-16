"""S2b: the plugin entries battery, thruster, sub-drag and sub-performance against the Python
package (same design, same numbers)."""

from __future__ import annotations

import math
from pathlib import Path

import pytest
from marinekit.energy import Battery

from subshape import assembly
from subshape.drag import DragModel
from subshape.performance import performance, t200
from subshape.water import SEAWATER, Water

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
    component(cad, "Sonar", {"subshape.role": "solid", "subshape.cd_area_m2": "0.002"},
              lambda c: c.box("Sonar dome", 40, 20, 20, [700, -10, 95]))
    return cad


def test_sub_drag_matches_python(auv):
    r = entry(auv, "sub-drag", speeds="0.5,1,2", margin_pct=8, water="seawater", depth=50, draw=False)
    m = DragModel.from_design(assembly.read(auv), margin_pct=8)
    assert r["model"]["hull"]["area"] == pytest.approx(m.hull.area, rel=1e-9)
    assert [f["tc"] for f in r["model"]["fins"]] == [0.12] * 4
    assert r["model"]["appendages"] == [{"name": "Sonar", "cd_area": 0.002}]
    for row in r["rows"]:
        p = m.at(row["speed"], SEAWATER, 50)
        # The plugin's density table against gsw: 3e-5.
        assert row["total"] == pytest.approx(p.total, rel=1e-4)
        assert row["cd_frontal"] == pytest.approx(p.cd_frontal, rel=1e-4)
    py = m.cross_flow(0.5, SEAWATER, 50)
    pl = r["cross_flow"][1]
    assert pl["sway"] == pytest.approx(py["sway"], rel=1e-4)
    assert pl["heave"] == pytest.approx(py["heave"], rel=1e-4)
    doc = auv.call("storage.get", plugin="subshape")["document"]
    assert doc["drag"]["margin_pct"] == 8


def test_sub_performance_matches_python(auv):
    entry(auv, "battery", energy_kwh=0.6, voltage=14.8, chemistry="nmc", reserve=5)
    entry(auv, "thruster", source="t200-16", count=1)
    entry(auv, "sub-drag", speeds="1", margin_pct=10, draw=False, note=False)
    r = entry(auv, "sub-performance", speeds="0.5:2.5:0.25", hotel_w=12, thrust_deduction=0.05, water="seawater",
              draw=True)
    assert r["drawing"]
    m = DragModel.from_design(assembly.read(auv), margin_pct=10)
    py = performance(m, t200(16), Battery(energy=0.6, voltage=14.8, chemistry="nmc", reserve=5), SEAWATER,
                     [0.5 + 0.25 * k for k in range(9)], hotel_w=12, t=0.05)
    assert len(r["rows"]) == len(py.rows)
    for a, b in zip(r["rows"], py.rows):
        assert a["drag"] == pytest.approx(b.drag, rel=1e-4)
        if b.power is None:
            assert a["power"] is None
            continue
        assert a["p_draw"] == pytest.approx(b.p_draw, rel=1e-3)
        assert a["endurance_h"] == pytest.approx(b.endurance_h, rel=1e-3)
    assert r["best"]["speed"] == pytest.approx(py.best["speed"], rel=1e-3)
    for a, b in zip(r["levels"], py.levels):
        assert a["speed"] == pytest.approx(b.speed, rel=1e-4)


def test_thruster_csv_and_no_battery(cad):
    entry(cad, "myring-hull")
    t = entry(cad, "thruster", source="csv", csv="power_w,thrust_n;0,0;50,10;150,25;300,40", v_max=6, count=2)
    assert t["thruster"]["count"] == 2 and t["max_thrust"] == pytest.approx(40)
    r = entry(cad, "sub-performance", speeds="0.5,1", draw=False)
    assert r["rows"][0]["endurance_h"] is None
    assert any("no battery" in w for w in r["warnings"])
    with pytest.raises(Exception):
        entry(cad, "thruster", source="csv", csv="")
    with pytest.raises(Exception):
        entry(cad, "battery", energy_kwh=1, chemistry="nmc", dod=5)
