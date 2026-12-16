"""V-39: equilibrium polygon of a box submarine with three conditions (UW-70 to UW-76).

Hand calculation, exact to 1e-6: a box envelope 4 x 1 x 1 m, a lightship mass item, box tanks
(two trim, one compensating, one main). For each condition the ballast b = ρ∇ − m and the
moment M = ρ∇(x_B − x_r) − m(x_G − x_r); the polygon is the sum of the tank segments."""

from __future__ import annotations

import math

import numpy as np
import pytest
from marinekit.frame import AxisMap

from subshape import assembly, ballast
from subshape.ballast import (Mass, Volume, abs_gb_min, assess, balance, box_fill, emergency, polygon, state,
                              zonotope)

from conftest import component

RHO = 1025.0
L, B, H = 4.0, 1.0, 1.0                     # m, the envelope box
LIGHT, LIGHT_G = 3700.0, (1.99, 0.0, 0.35)  # kg, m
TANKS = [
    {"name": "Trim aft", "kind": "trim", "box": {"x": [0.2, 0.6], "y": [-0.2, 0.2], "z": [0.1, 0.4]}},
    {"name": "Trim fwd", "kind": "trim", "box": {"x": [3.4, 3.8], "y": [-0.2, 0.2], "z": [0.1, 0.4]}},
    {"name": "Comp", "kind": "compensating", "box": {"x": [1.8, 2.2], "y": [-0.3, 0.3], "z": [0.1, 0.5]}},
    {"name": "MBT", "kind": "main", "box": {"x": [1.5, 2.5], "y": [-0.4, 0.4], "z": [0.6, 0.9]}},
]
ITEMS = [
    {"name": "Payload", "mass": 0.08, "lcg": 3.0, "tcg": 0.0, "vcg": 0.3},
    {"name": "Heavy", "mass": 0.2, "lcg": 1.0, "tcg": 0.0, "vcg": 0.3},
]
CONDS = [
    {"name": "Light", "items": []},
    {"name": "Payload", "items": ["Payload"]},
    {"name": "Heavy", "items": ["Heavy"]},
]
DATA = {"items": ITEMS, "tanks": TANKS, "conditions": CONDS}


def _vol(bx):
    return math.prod(bx[k][1] - bx[k][0] for k in "xyz")


def _hand(rho=RHO):
    """b, M for each condition about x_r = x_B = 2 (main tank full, variable tanks empty)."""
    mbt = TANKS[3]["box"]
    m_mbt = rho * _vol(mbt)
    rho_v = rho * L * B * H
    out = {}
    for c in CONDS:
        ms = [(LIGHT, LIGHT_G[0]), (m_mbt, 2.0)] + [(i["mass"] * 1000, i["lcg"]) for i in ITEMS if i["name"] in c["items"]]
        m = sum(a for a, _ in ms)
        out[c["name"]] = (rho_v - m, rho_v * (2.0 - 2.0) - sum(a * (x - 2.0) for a, x in ms))
    return out


def _pure_states(variable=False):
    vols = [Volume("Envelope", "envelope", L * B * H, [L / 2, 0.0, H / 2])]
    out = []
    for c in CONDS:
        masses = [Mass("Lightship", "mass-item", LIGHT, LIGHT_G)] + ballast.items_of(DATA, c)
        fills = [box_fill(t["name"], t["box"], 1.0, RHO, t["kind"]) for t in TANKS if t["kind"] == "main" or variable]
        out.append(state(c["name"], vols, masses, fills, RHO))
    return out


def test_box_fill_is_exact():
    f = box_fill("t", {"x": [1, 3], "y": [-0.5, 0.5], "z": [0, 2]}, 0.25, 1000.0)
    assert f.volume == pytest.approx(1.0, abs=1e-12) and f.mass == pytest.approx(1000.0)
    assert f.centre == pytest.approx([2.0, 0.0, 0.25])
    assert f.it == pytest.approx(2.0 * 1.0 ** 3 / 12) and f.il == pytest.approx(1.0 * 2.0 ** 3 / 12)
    assert box_fill("t", {"x": [1, 3], "y": [-0.5, 0.5], "z": [0, 2]}, 1.0, 1000.0).it == 0.0


def test_v39_polygon_exact():
    hand = _hand()
    full = [box_fill(t["name"], t["box"], 1.0, RHO, t["kind"]) for t in TANKS]
    poly = polygon(_pure_states(), full, x_ref=2.0)
    by = {p["name"]: p for p in poly.points}
    for name, (b, m) in hand.items():
        assert by[name]["ballast"] == pytest.approx(b, abs=1e-6)
        assert by[name]["moment"] == pytest.approx(m, abs=1e-6)
    # The corners: generators c(1, x − 2) of the three variable tanks.
    ca, cc = RHO * 0.048, RHO * 0.096
    expect = [(0, 0), (ca, -1.6 * ca), (ca + cc, -1.6 * ca), (2 * ca + cc, 0), (ca + cc, 1.6 * ca), (ca, 1.6 * ca)]
    got = {tuple(round(v, 6) for v in c) for c in poly.corners}
    assert got == {tuple(round(v, 6) for v in c) for c in expect}
    # Light and Payload can be balanced; Heavy needs less than no water.
    assert by["Light"]["inside"] and by["Payload"]["inside"] and not by["Heavy"]["inside"]
    assert by["Light"]["margin"] > 0 > by["Heavy"]["margin"]
    # The fills balance the condition exactly.
    for name in ("Light", "Payload"):
        f = by[name]["fills"]
        tot = sum(RHO * _vol(t["box"]) * f[t["name"]] / 100 for t in TANKS[:3])
        mom = sum(RHO * _vol(t["box"]) * f[t["name"]] / 100 * (np.mean(t["box"]["x"]) - 2.0) for t in TANKS[:3])
        assert tot == pytest.approx(hand[name][0], abs=1e-6) and mom == pytest.approx(hand[name][1], abs=1e-6)


def test_zonotope_parallel_and_balance_limits():
    c = zonotope([(10, 0), (5, 0)])
    assert len(c) == 2 and {tuple(x) for x in c} == {(0.0, 0.0), (15.0, 0.0)}
    t = [{"capacity_kg": 100, "x": -1}, {"capacity_kg": 100, "x": 1}]
    assert balance(t, 100, 0, 0) == pytest.approx([0.5, 0.5])
    assert balance(t, 250, 0, 0) is None


def test_free_surface_lowers_bg():
    vols = [Volume("E", "envelope", 4.0, [2, 0, 0.5])]
    masses = [Mass("L", "x", 3900.0, [2, 0, 0.3])]
    half = box_fill("Comp", TANKS[2]["box"], 0.5, RHO, "compensating")
    s = state("c", vols, masses, [half], RHO)
    assert s.gb_roll == pytest.approx(s.sub.bg - RHO * 0.4 * 0.6 ** 3 / 12 / s.sub.mass)
    assert s.gb_pitch == pytest.approx(s.sub.bg - RHO * 0.6 * 0.4 ** 3 / 12 / s.sub.mass)


def test_emergency_pure():
    vols = [Volume("E", "envelope", 4.0, [2, 0, 0.5]), Volume("Drop", "drop-weight", 0.002, [2, 0, -0.05])]
    masses = [Mass("L", "x", 4080.0, [2, 0, 0.3]), Mass("Drop", "material", 30.0, [2, 0, -0.05])]
    e = emergency(vols, masses, RHO, ["Drop"], [("Bow", 0.5 * 0.95, [3.25, 0, 0.5])])
    net0 = RHO * 4.002 - 4110.0
    assert e["intact"]["net_kg"] == pytest.approx(net0)
    assert e["drop"]["net_kg"] == pytest.approx(net0 + 30.0 - RHO * 0.002)
    fl = e["flooded"][0]
    assert fl["water_kg"] == pytest.approx(RHO * 0.475)
    assert fl["net_kg"] == pytest.approx(net0 - RHO * 0.475)
    assert fl["trim"] > 0           # the bow floods: bow down
    assert not fl["after_drop"]["goes_up"]


def test_abs_gb_formula_and_assess():
    # 11/31.9 with 3 people, 2.5 m cabin, 8 t: 0.1·79.5·3·2.5/(8000·tan 25°) = 0.0016 m < 51 mm.
    assert abs_gb_min(3, 2.5, 8000.0) == pytest.approx(0.051)
    v = 0.1 * 79.5 * 40 * 6.0 / (20000.0 * math.tan(math.radians(25)))
    assert abs_gb_min(40, 6.0, 20000.0) == pytest.approx(max(0.051, v))
    res = {"states": [{"name": "a", "gb_roll": 0.06, "gb_pitch": 0.07, "mass": 8000.0}],
           "emergency": {"events": [{"name": "x", "bg": 0.03}], "drop": {"net_kg": 5.0},
                         "flooded": [{"after_drop": {"name": "f", "net_kg": -1.0}}]},
           "surface": {"gm": 0.1, "heights": {"Hatch": 0.8}, "flooding": {"Hatch": None}}}
    r = assess("abs-submersible", res, people=3, cabin_length=2.5, roll_deg=20)
    by = {c["id"]: c["result"] for c in r["checks"]}
    assert by == {"11/31.9": "pass", "11/31.11": "pass", "11/31.5 i)": "FAIL", "11/31.7 coaming": "pass",
                  "11/31.7 roll": "pass"}
    assert not r["ok"]
    r2 = assess("abs-auv", res)
    assert r2["ok"] and [c["result"] for c in r2["checks"]] == ["pass", "pass", "pass"]
    assert assess("abs-auv", {})["checks"][0]["result"] == "n/a"
    with pytest.raises(ValueError):
        ballast.load_set({"checks": [{"kind": "nope"}]})


# -- with the design -----------------------------------------------------------------------------

def _box_sub(cad, drop=False, tank_body=False):
    component(cad, "Envelope", {"subshape.role": "envelope"},
              lambda c: c.call("solid.box", length=L * 1000, width=B * 1000, height=H * 1000, corner=[0, -500, 0],
                               body_name="Envelope"))
    component(cad, "Lightship", {"subshape.role": "mass-item", "shipshape.mass_kg": LIGHT,
                                 "shipshape.cg_mm": ",".join(str(v * 1000) for v in LIGHT_G)})
    if tank_body:
        component(cad, "Tank", {"subshape.role": "tank"},
                  lambda c: c.call("solid.box", length=400, width=600, height=400, corner=[1800, -300, 100],
                                   body_name="CompBody"))
    if drop:
        component(cad, "Drop", {"subshape.role": "drop-weight"},
                  lambda c: c.call("solid.box", length=200, width=100, height=100, corner=[1900, -50, -100],
                                   body_name="Drop"))
    return assembly.read(cad, frame=AxisMap())


def test_v39_from_the_design(cad):
    d = _box_sub(cad)
    r = ballast.equilibrium_polygon(cad, d, DATA, RHO, x_ref=2.0)
    hand = _hand()
    for p in r["polygon"]["points"]:
        assert p["ballast"] == pytest.approx(hand[p["name"]][0], abs=1e-6)
        assert p["moment"] == pytest.approx(hand[p["name"]][1], abs=1e-6)
    assert any("Heavy" in w for w in r["warnings"])


def test_body_tank_matches_box(cad):
    d = _box_sub(cad, tank_body=True)
    assert all(v.name != "CompBody" for v in d.volumes)      # a tank is not buoyant volume
    t = ballast.tank_fill(cad, d, {"name": "Comp", "kind": "compensating", "body": "CompBody"}, 37.5, RHO)
    b = box_fill("Comp", TANKS[2]["box"], 0.375, RHO, "compensating")
    assert t.volume == pytest.approx(b.volume, rel=1e-6)
    assert t.centre == pytest.approx(b.centre, abs=1e-6)
    assert t.it == pytest.approx(b.it, rel=1e-4) and t.il == pytest.approx(b.il, rel=1e-4)
    assert t.full_centre == pytest.approx(b.full_centre, abs=1e-6)


def test_emergency_and_surface_from_the_design(cad):
    d = _box_sub(cad, drop=True)
    data = dict(DATA, compartments=[{"name": "Bow", "box": {"x": [3.0, 3.5]}, "permeability": 0.95}],
                downflooding={"Hatch": [2.0, 0.0, 1.0]})
    e = ballast.emergency_design(cad, d, data, "Light", RHO)
    fl = e["flooded"][0]
    assert fl["water_kg"] == pytest.approx(RHO * 0.95 * 0.5 * B * H, rel=1e-6)
    assert e["drop"]["released_kg"] > 0
    # On the surface with the main tank empty: a box floats level; GM = KB + BM − KG.
    s = ballast.surface(cad, d, data, "Light", RHO, main=0.0, roll_deg=10.0)
    m = s["mass"]
    vol = m / RHO
    T = None
    # the drop weight hangs below the box: solve the draft by hand with its volume
    vd = 0.2 * 0.1 * 0.1
    T = (vol - vd) / (L * B)
    kb = ((vol - vd) * T / 2 + vd * -0.05) / vol
    bm = (L * B ** 3 / 12) / vol
    assert s["gm"] == pytest.approx(kb + bm - s["centre_of_gravity"][2], abs=2e-4)
    assert s["heights"]["Hatch"] == pytest.approx(1.0 - T, abs=2e-4)
    assert s["flooding"]["Hatch"] is None


def test_diving_gm_with_free_surface(cad):
    d = _box_sub(cad)
    r = ballast.diving(cad, d, DATA, "Light", RHO, steps=4)
    assert len(r["rows"]) == 5 and not r["warnings"]
    mbt = TANKS[3]["box"]
    for row in r["rows"]:
        f = row["main_pct"] / 100
        w = RHO * _vol(mbt) * f
        m = LIGHT + w
        vol = m / RHO
        T = vol / (L * B)
        kg = (LIGHT * LIGHT_G[2] + w * (0.6 + 0.3 * f / 2)) / m
        fs = RHO * (1.0 * 0.8 ** 3 / 12) / m if 0 < f < 1 else 0.0
        assert row["gm"] == pytest.approx(T / 2 + (L * B ** 3 / 12) / vol - kg - fs, abs=2e-4)
    assert r["rows"][2]["gm"] < r["rows"][4]["gm"]     # the free surface at half fill
