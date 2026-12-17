"""S6: cones (ABS 2025 6/10) and dished heads (6/11.5, 6/11.7, 6/11.9, 6/11.11) against hand
calculations (V-40: the rule has no worked example), and the measurement of cones and heads on
the body (UW-84)."""

from __future__ import annotations

import math

import pytest

from subshape import housing
from subshape.housing import Housing, Material, check, from_body
from subshape.water import FRESH

AL = Material("al6061-t6", 276e6, 68.9e9, 0.33)
FRAME = {"spacing": 0.05, "web": 0.004, "depth": 0.012, "side": "internal"}


def _pc(pm, py):
    k = pm / py
    return pm / 2 if k <= 1 else py * (1 - py / (2 * pm)) if k <= 3 else 5 / 6 * py


def test_cone_of_zero_angle_is_a_cylinder():
    """With α → 0 every cone formula of 6/10 becomes the cylinder formula of 6/9."""
    cyl = Housing("c", "cylinder", 0.1, 0.005, 0.4, 0.4, material=AL, compartment=0.4)
    con = Housing("k", "cone", 0.1, 0.005, 0.4, 0.4, material=AL, compartment=0.4, small_radius=0.1 - 1e-9)
    assert housing.abs_cone(con, 1e6)[0][0]["limit"] == pytest.approx(housing.abs_cylinder(cyl, 1e6)[0][0]["limit"],
                                                                      rel=1e-6)
    cyl.frame, con.frame = dict(FRAME), dict(FRAME)
    (mc, rc), (mk, rk) = housing.abs_cylinder(cyl, 1e6), housing.abs_cone(con, 1e6)
    assert len(mk) == len(mc) == 4
    for a, b in zip(mc, mk):
        assert b["limit"] == pytest.approx(a["limit"], rel=1e-6), (a["mode"], b["mode"])
    for a, b in zip(rc, rk[1:]):
        assert b["value"] == pytest.approx(a["value"], rel=1e-6) and b["limit"] == pytest.approx(a["limit"], rel=1e-6)


def test_unstiffened_cone_by_hand():
    """6/10.9: F = 0, L = the axial length, R_1 and R_2 the mean radii at the ends."""
    r1o, r2o, la, t = 0.05, 0.1, 0.15, 0.004
    h = Housing("k", "cone", r2o, t, la, la, material=AL, compartment=la, small_radius=r1o)
    a = math.atan((r2o - r1o) / la)
    ca = math.cos(a)
    r1, r2 = r1o - t / (2 * ca), r2o - t / (2 * ca)
    s, tc = r1 + r2, t * ca
    pm = 2.42 * 68.9e9 * (tc / s) ** 2.5 / ((1 - 0.33 ** 2) ** 0.75 * (la / s - 0.45 * math.sqrt(tc / s)))
    py = 276e6 * tc / r2
    r = check(h, FRESH, 100.0)
    (m,) = r["modes"]
    assert m["clause"] == "6/10.9" and m["eta"] == 0.72
    assert m["limit"] == pytest.approx(_pc(pm, py), rel=1e-12)
    assert r["allowable"] == pytest.approx(0.72 * _pc(pm, py), rel=1e-12)
    (req,) = r["requirements"]
    assert req["clause"] == "6/10.5" and req["value"] == pytest.approx(math.degrees(a)) and req["ok"]
    steep = Housing("k", "cone", 0.2, t, 0.05, 0.05, material=AL, compartment=0.05, small_radius=0.05)
    assert not check(steep, FRESH, 1.0)["requirements"][0]["ok"]      # α = 71.6° > 60°


def test_stiffened_cone_bays_by_hand():
    """6/10.7: each bay from the small end; the inter-stiffener mode gives its least bay."""
    r1o, r2o, la, t = 0.06, 0.1, 0.2, 0.004
    h = Housing("k", "cone", r2o, t, la, 0.05, material=AL, compartment=la, small_radius=r1o, frame=dict(FRAME))
    modes, reqs = housing.abs_cone(h, 1e6)
    assert [m["clause"] for m in modes] == ["6/10.7.1", "6/10.7.2", "6/10.15", "6/10.17.1(a)"]
    assert modes[0]["bays"] == 4
    ca = math.cos(h.alpha)
    tc = t * ca
    # Bay 4 (the large end) by hand.
    r1, r2 = h.cone_mean(0.15), h.cone_mean(0.2)
    rb = (r1 + r2) / 2
    le = min(1.5 * math.sqrt(rb * tc), 0.75 * 0.05)
    fs = housing.frame_at(FRAME, rb, t, le)
    sp = housing.shell_parameters(rb, tc, 0.05, 0.33)
    assert sp["M"] == pytest.approx(0.05 / math.sqrt(rb * tc))
    den = fs["A"] + 0.004 * tc + 2 * sp["N"] * tc * 0.05 / sp["theta"]
    f = fs["A"] * (1 - 0.165) * sp["G"] / den
    gam = fs["A"] * (1 - 0.165) / den
    pm = 2.42 * 68.9e9 * (tc / (r1 + r2)) ** 2.5 / ((1 - 0.33 ** 2) ** 0.75 * (0.05 / (r1 + r2) - 0.45 * math.sqrt(tc / (r1 + r2))))
    py = 276e6 * tc / (r2 * (1 - f))
    b4 = housing._cone_bay(h, 0.15, 0.2, 0.05)
    assert b4["Pco"] == pytest.approx(_pc(pm, py), rel=1e-12)
    assert b4["Plo"] == pytest.approx(2 * 276e6 * tc / rb / (1 + math.sqrt(12 / (1 - 0.33 ** 2)) * gam * sp["H"]), rel=1e-12)
    bays = [housing._cone_bay(h, i * 0.05, (i + 1) * 0.05, 0.05) for i in range(4)]
    assert modes[0]["limit"] == pytest.approx(min(b["Pco"] for b in bays), rel=1e-12)
    assert modes[1]["limit"] == pytest.approx(min(b["Plo"] for b in bays), rel=1e-12)
    # 6/10.15 overall buckling, R_c from the end radii, λ = π R_c cos α/L_c.
    rh1, rh2 = h.cone_mean(0.0), h.cone_mean(la)
    rc = (rh1 + rh2) / 2
    fc = housing.frame_at(FRAME, rc, t, min(1.5 * math.sqrt(rc * tc), 0.75 * 0.05))
    lam = math.pi * rc * ca / la
    pn = min(68.9e9 * tc / rc * lam ** 4 / ((n * n - 1 + lam * lam / 2) * (n * n + lam * lam) ** 2)
             + 68.9e9 * fc["I"] * (n * n - 1) / (0.05 * rh2 ** 3) for n in range(2, 31))
    assert modes[2]["limit"] == pytest.approx(pn, rel=1e-12)
    assert [r["clause"] for r in reqs] == ["6/10.5", "6/10.17.1(b)", "6/10.17.1(c)", "6/10.17.1(d)"]
    # Inertia requirement (6/10.17.1(d)) of the bay that the check gives, by hand.
    b = bays[reqs[3]["bay"] - 1]
    i_req = 1e6 * (2 * b["Rb"] + t) * 0.05 * b["frame"]["Rs"] ** 2 / (6 * 68.9e9 * 0.5 * ca)
    assert reqs[3]["limit"] == pytest.approx(i_req, rel=1e-12) and reqs[3]["value"] == pytest.approx(b["frame"]["I"])


def test_heads_by_hand():
    """6/11.5 hemisphere = sphere at R_o; 6/11.7 ellipsoid at R_e = D_o D_i/4h; 6/11.9 at the
    crown radius; the shape limits of 6/11.11."""
    hs = Housing("s", "sphere", 0.1, 0.005, material=AL)
    hh = Housing("h", "hemisphere", 0.1, 0.005, material=AL, height=0.12, flange=0.02)
    rs, rh = check(hs, FRESH, 10.0), check(hh, FRESH, 10.0)
    assert rh["modes"][0]["clause"] == "6/11.5"
    assert rh["allowable"] == pytest.approx(rs["allowable"], rel=1e-12)
    # 2:1 ellipsoid: h = D_i/4.
    do, t, fl = 0.2, 0.004, 0.01
    di = do - 2 * t
    e = Housing("e", "ellipsoidal", do / 2, t, material=AL, height=di / 4 + t + fl, flange=fl)
    r = check(e, FRESH, 10.0)
    re = do * di / (4 * di / 4)
    assert r["modes"][0]["Ro"] == pytest.approx(re, rel=1e-12)
    assert r["modes"][0]["limit"] == pytest.approx(housing.sphere_limit(AL, re, t)["Pcs"], rel=1e-12)
    assert r["modes"][0]["eta"] == 0.67 and all(q["ok"] for q in r["requirements"])
    # A flange shorter than 2t, and a flat ellipsoid (h < 0.18 D), fail the shape limits.
    short = Housing("e", "ellipsoidal", do / 2, t, material=AL, height=di / 4 + t + 0.005, flange=0.005)
    bad = {q["check"] for q in check(short, FRESH, 10.0)["requirements"] if not q["ok"]}
    assert bad == {"ℓ_h ≥ 2t (straight flange)"}
    flat = Housing("e", "ellipsoidal", do / 2, t, material=AL, height=0.03 + t + fl, flange=fl)
    assert {q["check"] for q in check(flat, FRESH, 10.0)["requirements"] if not q["ok"]} == {"h ≥ 0.18 D"}
    # Torispherical: R_o = the crown radius; knuckle limits.
    tor = Housing("t", "torispherical", do / 2, t, material=AL, height=0.06, flange=0.01, crown=0.18, knuckle=0.02)
    r = check(tor, FRESH, 10.0)
    assert r["modes"][0]["clause"] == "6/11.9" and r["modes"][0]["Ro"] == 0.18
    assert r["modes"][0]["limit"] == pytest.approx(housing.sphere_limit(AL, 0.18, t)["Pcs"], rel=1e-12)
    assert len(r["requirements"]) == 6
    tor.knuckle = 0.006
    bad = {q["check"] for q in check(tor, FRESH, 10.0)["requirements"] if not q["ok"]}
    assert bad == {"r ≥ 0.06 D", "r ≥ 2t"}


def test_measure_cone_and_heads():
    """UW-84: the wall of a cone and of a head from the volume; the axis from the box."""
    r1, r2, la, t = 0.05, 0.1, 0.15, 0.004
    ca = math.cos(math.atan((r2 - r1) / la))
    w = t / ca
    vol = math.pi * la / 3 * (r2 * r2 + r1 * r2 + r1 * r1 - ((r2 - w) ** 2 + (r2 - w) * (r1 - w) + (r1 - w) ** 2))
    props = {"subshape.material": "al6061-t6", "subshape.small_diameter_mm": "100"}
    h, warn = from_body("k", "cone", [-r2, -r2, 0], [r2, r2, la], vol, 0.0, props)   # axis along z
    assert h.kind == "cone" and h.length == pytest.approx(la) and h.radius == pytest.approx(r2)
    assert h.small_radius == pytest.approx(r1) and h.wall == pytest.approx(t, rel=1e-9) and not warn
    with pytest.raises(ValueError, match="small_diameter_mm"):
        from_body("k", "cone", [-r2, -r2, 0], [r2, r2, la], vol, 0.0, {"subshape.material": "al6061-t6"})
    ro = 0.1
    hv = 2 / 3 * math.pi * (ro ** 3 - (ro - t) ** 3)
    h, warn = from_body("h", "hemisphere", [0, -ro, -ro], [ro, ro, ro], hv, 0.0, {"subshape.material": "al6061-t6"})
    assert h.wall == pytest.approx(t, rel=1e-9) and h.flange == pytest.approx(0.0) and not warn
    c, fl = 0.05, 0.01
    ev = 2 / 3 * math.pi * (ro * ro * c - (ro - t) ** 2 * (c - t)) + math.pi * fl * (ro * ro - (ro - t) ** 2)
    h, _ = from_body("e", "ellipsoidal", [-ro, 0, -ro], [ro, c + fl, ro], ev, 0.0,
                     {"subshape.material": "al6061-t6", "subshape.flange_mm": "10"})
    assert h.wall == pytest.approx(t, rel=1e-9) and h.height == pytest.approx(c + fl)
    with pytest.raises(ValueError, match="crown_radius_mm"):
        from_body("t", "torispherical", [-ro, 0, -ro], [ro, 0.06, ro], ev, 0.0, {"subshape.material": "al6061-t6"})
    with pytest.raises(ValueError, match="wall_mm"):
        from_body("t", "torispherical", [-ro, 0, -ro], [ro, 0.06, ro], ev, 0.0,
                  {"subshape.material": "al6061-t6", "subshape.crown_radius_mm": "180", "subshape.knuckle_radius_mm": "20"})


def test_body_keeps_all_housing_keys():
    """The assembly reader keeps every housing property on the body (Python and plugin)."""
    from pathlib import Path

    from subshape import assembly

    assert set(housing.KEYS) == set(assembly.HOUSING_KEYS)
    rs = (Path(__file__).resolve().parents[1] / "plugin" / "subshape-src" / "src" / "design.rs").read_text()
    for k in housing.KEYS:
        assert f'"{k}"' in rs, k
