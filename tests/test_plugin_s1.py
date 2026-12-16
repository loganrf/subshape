"""S1b: the plugin entries against the Python package (same design, same numbers)."""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import pytest

from subshape import assembly
from subshape.hydro import depth_budget, submerged
from subshape.myring import REMUS, Fins, Myring, make_fins, make_hull
from subshape.water import FRESH, SEAWATER

from conftest import component

PKG = Path(__file__).resolve().parents[1] / "plugin" / "subshape"
if not (PKG / "subshape.wasm").exists():
    pytest.skip("the plugin is not built (plugin/build.sh)", allow_module_level=True)


def entry(cad, which, **params):
    approval = cad.call("plugin.inspect", path=str(PKG))["approval"]
    r = cad.call("plugin.run", path=str(PKG), approval=approval, entry=which, params=params)
    return r.get("result", r)


def _contents(cad):
    """A battery forward and low, and lead aft, so that the craft is stable and nearly level."""
    component(cad, "Battery", {"subshape.role": "mass-item", "shipshape.mass_kg": 14.0, "shipshape.cg_mm": "820,0,-40"})
    component(cad, "Electronics", {"subshape.role": "mass-item", "shipshape.mass_kg": 12.5, "shipshape.cg_mm": "600,4,-25"})
    component(cad, "Nose", {"subshape.role": "mass-item", "shipshape.mass_kg": 4.0, "shipshape.cg_mm": "1150,0,-10"})


def test_myring_and_fins_match_python(cad, workdir):
    h = entry(cad, "myring-hull")
    assert h["body"] == "Hull"
    ref = Myring(**{**REMUS, "theta": math.radians(25.0)}).integrals()
    assert h["volume"] == pytest.approx(ref["volume"], rel=1e-6)
    assert h["lcb"] == pytest.approx(ref["lcb"], rel=1e-6)
    m = cad.measure(["Hull"])["Hull"]
    assert m.volume * 1e-9 == pytest.approx(ref["volume"], rel=1e-3)
    f = entry(cad, "fins", span=80, root_chord=100, tip_chord=60, x=150, sweep=20)
    assert f["bodies"] == ["Fin 1", "Fin 2", "Fin 3", "Fin 4"]
    plugin_fin = cad.measure(["Fin 1"])["Fin 1"].volume
    # The same fins from Python in a new design.
    from marinekit.cad import Cad

    with Cad.headless() as c2:
        hull = Myring(**{**REMUS, "theta": math.radians(25.0)})
        make_hull(c2, hull)
        make_fins(c2, Fins(span=80, root_chord=100, tip_chord=60, x=150, sweep=20), radius_at_x=hull.radius_at_x)
        assert c2.measure(["Fin 1"])["Fin 1"].volume == pytest.approx(plugin_fin, rel=1e-6)
    d = assembly.read(cad)
    assert sorted(b.role for b in d.bodies) == ["envelope"] + ["fin"] * 4


def test_sub_role_sets_properties(cad):
    component(cad, "Foam", {}, lambda c: c.box("Foam block", 100, 50, 40, [0, -25, 0]))
    r = entry(cad, "sub-role", component="Foam", role="foam", foam_bulk_modulus_mpa="2500", foam_uptake_pct="1.5")
    props = r["properties"]
    assert props["subshape.role"] == "foam" and props["subshape.foam_bulk_modulus_mpa"] == "2500"
    d = assembly.read(cad)
    assert d.volumes[0].bulk_modulus == pytest.approx(2.5e9)
    # An empty value takes the property out.
    r = entry(cad, "sub-role", component="Foam", role="foam", foam_uptake_pct="")
    assert "subshape.foam_uptake_pct" not in r["properties"]
    with pytest.raises(Exception):
        entry(cad, "sub-role", component="Foam", role="ballast")


def test_water_entry(cad):
    r = entry(cad, "water", preset="custom", name="lake", salinity=0.5, temperature=6.0)
    assert r["water"]["name"] == "lake"
    doc = cad.call("storage.get", plugin="subshape")["document"]
    assert doc["water"]["temperature"] == 6.0
    from subshape.water import Water

    w = Water("lake", 0.5, 6.0)
    for row in r["rows"]:
        assert row["density"] == pytest.approx(w.density(row["depth"]), rel=3e-5)
        assert row["pressure"] == pytest.approx(w.pressure(row["depth"]), rel=3e-5)


def test_sub_hydro_and_depth_match_python(cad):
    entry(cad, "myring-hull")
    _contents(cad)
    component(cad, "Trim foam", {"subshape.role": "foam", "subshape.foam_bulk_modulus_mpa": 2500,
                                 "subshape.foam_uptake_pct": 1.0},
              lambda c: c.box("Trim foam", 120, 60, 30, [400, -30, 96]))
    d = assembly.read(cad)
    py = submerged(d.volumes, d.masses, SEAWATER.density(0.0))
    pl = entry(cad, "sub-hydro", water="seawater", note=True)
    for k in ("volume", "mass", "net", "net_kg", "net_pct", "bg", "heel", "trim", "righting"):
        assert pl[k] == pytest.approx(getattr(py, k), rel=1e-4, abs=1e-9), k
    assert pl["centre_of_buoyancy"] == pytest.approx(py.centre_of_buoyancy, abs=1e-6)
    assert pl["advice"]["ballast_kg"] == pytest.approx(py.advice["ballast_kg"], rel=1e-4, abs=1e-9)
    notes = [n["text"] for n in cad.call("note.list")["notes"]]
    assert any(t.startswith("Subshape: submerged state") for t in notes)

    rows = entry(cad, "sub-depth", depths="0,100,1000", note=True)["rows"]
    want = [("fresh water", r) for r in depth_budget(d.volumes, d.masses, FRESH, [0, 100, 1000])] + \
           [("seawater", r) for r in depth_budget(d.volumes, d.masses, SEAWATER, [0, 100, 1000])]
    assert len(rows) == len(want)
    for got, (name, r) in zip(rows, want):
        assert got["water"] == name
        # The plugin's density table is within 2e-5 of gsw: compare with the buoyancy as the scale.
        fb = r.density * 9.80665 * r.volume
        assert got["net"] == pytest.approx(r.net, abs=3e-5 * fb)
        assert got["uptake"] == pytest.approx(r.uptake, rel=1e-4, abs=1e-9)
        assert got["trim"] == pytest.approx(r.trim, abs=1e-3)


def test_sub_hydro_unstable_and_empty(cad):
    with pytest.raises(Exception):
        entry(cad, "sub-hydro")          # no bodies
    entry(cad, "myring-hull")
    component(cad, "Top weight", {"subshape.role": "mass-item", "shipshape.mass_kg": 30.0, "shipshape.cg_mm": "700,0,90"})
    r = entry(cad, "sub-hydro", note=False)
    assert r["stable"] is False and r["heel"] is None


def test_drawings(cad):
    """S1c: each analysis makes its drawing; a second run replaces it."""
    entry(cad, "myring-hull")
    _contents(cad)
    h = entry(cad, "sub-hydro", note=False)
    assert h["drawing"]["name"] == "Subshape submerged state"
    entry(cad, "sub-hydro", note=False)
    d = entry(cad, "sub-depth", depths="0:200:100", note=False)
    assert d["drawing"]["name"] == "Subshape buoyancy against depth"
    names = [x["name"] for x in cad.call("drawing.list")["drawings"]]
    assert names.count("Subshape submerged state") == 1 and names.count("Subshape buoyancy against depth") == 1
    assert entry(cad, "sub-depth", depths="0,10", note=False, draw=False)["drawing"] is None
