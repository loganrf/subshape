"""S4: the plugin entries thrust-allocation and tether against the Python package."""

from __future__ import annotations

from pathlib import Path

import pytest

from subshape import allocation as al
from subshape import assembly
from subshape.allocation import Tether
from subshape.drag import DragModel
from subshape.water import SEAWATER

from conftest import component

PKG = Path(__file__).resolve().parents[1] / "plugin" / "subshape"
if not (PKG / "subshape.wasm").exists():
    pytest.skip("the plugin is not built (plugin/build.sh)", allow_module_level=True)


def entry(cad, which, **params):
    approval = cad.call("plugin.inspect", path=str(PKG))["approval"]
    r = cad.call("plugin.run", path=str(PKG), approval=approval, entry=which, params=params)
    return r.get("result", r)


def rov(cad):
    """A small vectored frame: 4 horizontal thrusters at 45° and 2 vertical ones."""
    component(cad, "Frame", {"subshape.role": "envelope"}, lambda c: c.box("Frame", 450, 330, 250, [-225, -165, -125]))
    component(cad, "Electronics", {"subshape.role": "mass-item", "shipshape.mass_kg": "9", "shipshape.cg_mm": "0,0,-40"})
    for name, x, y, ax in (("FP", 200, 140, "1,-1,0"), ("FS", 200, -180, "1,1,0"),
                           ("AP", -240, 140, "1,1,0"), ("AS", -240, -180, "1,-1,0")):
        component(cad, f"Thr {name}", {"subshape.role": "thruster", "subshape.thrust_axis": ax},
                  lambda c, n=name, x=x, y=y: c.box(n, 40, 40, 40, [x, y, -20]))
    for name, y in (("VP", 120), ("VS", -150)):
        component(cad, f"Thr {name}", {"subshape.role": "thruster", "subshape.thruster": "t200-16"},
                  lambda c, n=name, y=y: c.box(n, 30, 30, 90, [-15, y, 130]))
    return cad


def test_allocation_matches_python(cad):
    rov(cad)
    entry(cad, "thruster", source="t200-20")
    r = entry(cad, "thrust-allocation", water="seawater", depth=10, origin="cg", draw=True, note=True)
    assert r["drawing"]
    from subshape.performance import t200
    py = al.from_design(cad, assembly.read(cad), SEAWATER, depth=10, origin="cg", thruster=t200(20),
                        thruster_source="t200-20")
    assert [u["name"] for u in r["units"]] == [u.name for u in py.units]
    for a, b in zip(r["units"], py.units):
        assert a["axis"] == pytest.approx(b.axis, abs=1e-9)
        assert a["forward"] == pytest.approx(b.forward, rel=1e-9)
        assert a["reverse"] == pytest.approx(b.reverse, rel=1e-9)
        assert a["source"] == b.source
    assert r["origin_ship_m"] == pytest.approx(py.origin_ship_m, abs=1e-9)
    for a, b in zip(r["limits"], py.limits):
        assert (a["dof"], a["sign"]) == (b["dof"], b["sign"])
        assert a["value"] == pytest.approx(b["value"], rel=1e-7, abs=1e-9)
    assert len(r["speeds"]) == len(py.speeds) == 6
    for a, b in zip(r["speeds"], py.speeds):
        assert a["speed"] == pytest.approx(b["speed"], rel=1e-4, abs=1e-6)
    # The vertical thrusters: axis from the body, with a warning.
    assert sum("thrust axis from the body" in w for w in r["warnings"]) == 2


def test_tether_matches_python(cad):
    rov(cad)
    r = entry(cad, "tether", diameter_mm=8, length_m=120, current=0.6, water="seawater", note=True)
    d = assembly.read(cad)
    te = Tether(0.008, 120.0)
    assert r["drag"]["drag"] == pytest.approx(te.drag(0.6, SEAWATER)["drag"], rel=1e-4)
    a = al.from_design(cad, d, SEAWATER)
    h = al.hold_current(a, te, DragModel.from_design(d), SEAWATER)
    assert r["hold"]["current"] == pytest.approx(h["current"], rel=1e-4)
    doc = cad.call("storage.get", plugin="subshape")["document"]
    assert doc["tether"]["length_m"] == 120
