"""S5: the plugin entries of the loading data, equilibrium-polygon, diving and emergency against
the Python package (V-39 box submarine)."""

from __future__ import annotations

from pathlib import Path

import pytest

from subshape import assembly, ballast

from test_v39_ballast import CONDS, ITEMS, RHO, TANKS, _box_sub, _hand

PKG = Path(__file__).resolve().parents[1] / "plugin" / "subshape"
if not (PKG / "subshape.wasm").exists():
    pytest.skip("the plugin is not built (plugin/build.sh)", allow_module_level=True)

WATER = {"water": "fresh"}


def entry(cad, which, **params):
    approval = cad.call("plugin.inspect", path=str(PKG))["approval"]
    r = cad.call("plugin.run", path=str(PKG), approval=approval, entry=which, params=params)
    return r.get("result", r)


def _fill_data(cad, extra=True):
    for i in ITEMS:
        entry(cad, "weight-item", name=i["name"], mass_kg=i["mass"] * 1000, x_m=i["lcg"], y_m=i["tcg"], z_m=i["vcg"])
    for t in TANKS:
        b = t["box"]
        entry(cad, "tank", name=t["name"], kind=t["kind"],
              **{f"box_{k}_{e}_m": b[k][j] for k in "xyz" for j, e in enumerate(("from", "to"))})
    for c in CONDS:
        entry(cad, "condition", name=c["name"], items=",".join(c["items"]) or "none")
    if extra:
        entry(cad, "compartment", name="Bow", box_x_from_m=3.0, box_x_to_m=3.5)
        entry(cad, "hatch", name="Hatch", x_m=2.0, y_m=0.0, z_m=1.0)
    return cad.call("storage.get", plugin="subshape")["document"]


def test_polygon_entry_matches_hand_and_python(cad):
    d = _box_sub(cad)
    doc = _fill_data(cad, extra=False)
    assert doc["items"][0]["mass"] == pytest.approx(0.08) and doc["tanks"][3]["kind"] == "main"
    r = entry(cad, "equilibrium-polygon", x_ref_m=2.0, note=True, draw=True, **WATER)
    rho = r["states"][0]["density"]
    hand = _hand(rho)
    for p in r["polygon"]["points"]:
        assert p["ballast"] == pytest.approx(hand[p["name"]][0], abs=1e-6)
        assert p["moment"] == pytest.approx(hand[p["name"]][1], abs=1e-6)
    py = ballast.equilibrium_polygon(cad, assembly.read(cad), doc, rho, x_ref=2.0)
    assert [p["inside"] for p in r["polygon"]["points"]] == [p["inside"] for p in py["polygon"]["points"]]
    for a, b in zip(r["polygon"]["corners"], py["polygon"]["corners"]):
        assert a == pytest.approx(b, abs=1e-6)
    for a, b in zip(r["states"], py["states"]):
        assert a["gb_roll"] == pytest.approx(b["gb_roll"], abs=1e-9)
    assert "drawing" in r


def test_body_tank_entry(cad):
    _box_sub(cad, tank_body=True)
    entry(cad, "tank", name="CompB", kind="compensating", body=[{"name": "CompBody"}], density_kg_m3=RHO)
    entry(cad, "condition", name="Half", items="none", fills="CompB 37.5")
    r = entry(cad, "equilibrium-polygon", note=False, draw=False, **WATER)
    t = next(x for x in r["states"][0]["tanks"] if x["name"] == "CompB")
    b = ballast.box_fill("Comp", TANKS[2]["box"], 0.375, RHO, "compensating")   # volume and i do not depend on ρ
    assert t["volume"] == pytest.approx(b.volume, rel=1e-6) and t["it"] == pytest.approx(b.it, rel=1e-4)
    assert t["il"] is None and r["states"][0]["notes"]


def test_diving_and_emergency_match_python(cad):
    _box_sub(cad, drop=True)
    doc = _fill_data(cad)
    d = assembly.read(cad)
    r = entry(cad, "diving", condition="Light", steps=2, roll_deg=10, note=True, draw=True, **WATER)
    RHO = r["water"]["density"] if "density" in r["water"] else None
    RHO = entry(cad, "equilibrium-polygon", note=False, draw=False, **WATER)["states"][0]["density"]
    py = ballast.diving(cad, d, doc, "Light", RHO, steps=2)
    for a, b in zip(r["rows"], py["rows"]):
        assert a["gm"] == pytest.approx(b["gm"], abs=1e-6)
    hatch = r["surface"]["heights"]["Hatch"]
    assert hatch == pytest.approx(ballast.surface(cad, d, doc, "Light", RHO)["heights"]["Hatch"], abs=1e-6)
    e = entry(cad, "emergency", condition="Light", criteria="abs-submersible", people=2, cabin_m=1.5, roll_deg=10, **WATER)
    pe = ballast.emergency_design(cad, d, doc, "Light", RHO)
    assert e["emergency"]["drop"]["net_kg"] == pytest.approx(pe["drop"]["net_kg"], abs=1e-9)
    assert e["emergency"]["flooded"][0]["water_kg"] == pytest.approx(pe["flooded"][0]["water_kg"], rel=1e-9)
    res = {"states": ballast.equilibrium_polygon(cad, d, doc, RHO)["states"], "emergency": pe,
           "surface": ballast.surface(cad, d, doc, "Light", RHO, roll_deg=10)}
    pa = ballast.assess("abs-submersible", res, people=2, cabin_length=1.5, roll_deg=10)
    assert [c["result"] for c in e["criteria"]["checks"]] == [c["result"] for c in pa["checks"]]
    # The hatch is 0.1 m above the water: less than 2.5 ft.
    assert next(c for c in e["criteria"]["checks"] if c["id"] == "11/31.7 coaming")["result"] == "FAIL"


def test_bad_inputs(cad):
    _box_sub(cad)
    with pytest.raises(Exception, match="kind"):
        entry(cad, "tank", name="X", kind="sideways", box_x_from_m=0, box_x_to_m=1, box_y_from_m=0, box_y_to_m=1,
              box_z_from_m=0, box_z_to_m=1)
    with pytest.raises(Exception, match="x, y and z"):
        entry(cad, "tank", name="X", box_x_from_m=0, box_x_to_m=1)
    with pytest.raises(Exception, match="no main ballast"):
        entry(cad, "condition", name="C")
        entry(cad, "diving", condition="C", **WATER)
