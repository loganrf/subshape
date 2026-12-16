"""S6: pressure housing checks by ABS 2025 Section 6 against hand calculations (V-40: the rule has
no worked example, so each step of 6/9 is computed here by hand), and the measurement of the
housing on the body (UW-84)."""

from __future__ import annotations

import math

import pytest

from subshape import assembly, housing
from subshape.housing import Housing, Material, check, from_body
from subshape.water import FRESH, SEAWATER

from conftest import component

AL = Material("al6061-t6", 276e6, 68.9e9, 0.33)


def test_unstiffened_cylinder_by_hand():
    """6/9.7: F = 0, L = L_c; P_m/P_y between 1 and 3."""
    h = Housing("t", "cylinder", 0.05, 0.005, 0.3, 0.3, material=AL, compartment=0.3)
    r = check(h, SEAWATER, 100.0)
    rm, t, d = 0.0475, 0.005, 0.095
    pm = 2.42 * 68.9e9 * (t / d) ** 2.5 / ((1 - 0.33 ** 2) ** 0.75 * (0.3 / d - 0.45 * math.sqrt(t / d)))
    py = 276e6 * t / rm
    assert 1 < pm / py <= 3
    pc = py * (1 - py / (2 * pm))
    (mode,) = r["modes"]
    assert mode["limit"] == pytest.approx(pc, rel=1e-12)
    assert r["allowable"] == pytest.approx(0.8 * pc, rel=1e-12)
    assert SEAWATER.pressure(r["allowable_depth"]) == pytest.approx(0.8 * pc, rel=1e-9)
    assert r["ok"] is True


def test_ring_stiffened_cylinder_by_hand():
    """V-40 (the rule has no worked example): a ring-stiffened cylinder, each step of 6/9 by hand."""
    ro, t, ls, tw, hd, lc = 0.1, 0.004, 0.1, 0.006, 0.012, 0.6
    h = Housing("t", "cylinder", ro, t, lc, ls, material=AL,
                frame={"spacing": ls, "web": tw, "depth": hd, "side": "internal"}, compartment=lc)
    p_design = SEAWATER.pressure(300.0)
    r = check(h, SEAWATER, 300.0)
    nu, e, sy = 0.33, 68.9e9, 276e6
    R = ro - t / 2                                    # 0.098
    # Frame: flat bar inside; effective shell L_e = min(1.5 √(Rt), 0.75 L_s).
    le = min(1.5 * math.sqrt(R * t), 0.75 * ls)
    a_s = tw * hd
    d = t / 2 + hd / 2
    rs = R - d
    rf = R - t / 2 - hd
    A = a_s * R / rs                                  # internal framing
    yc = a_s * d / (a_s + le * t)
    I = le * t ** 3 / 12 + le * t * yc ** 2 + tw * hd ** 3 / 12 + a_s * (d - yc) ** 2
    c = d + hd / 2 - yc
    # Shell parameters with L = L_s.
    M = ls / math.sqrt(R * t)
    th = (3 * (1 - nu ** 2)) ** 0.25 * M
    Q = th / 2
    s2, c2, sn2, cs2 = math.sinh(2 * Q), math.cosh(2 * Q), math.sin(2 * Q), math.cos(2 * Q)
    N = (c2 - cs2) / (s2 + sn2)
    G = 2 * (math.sinh(Q) * math.cos(Q) + math.cosh(Q) * math.sin(Q)) / (s2 + sn2)
    H = (s2 - sn2) / (s2 + sn2)
    den = A + tw * t + 2 * N * t * ls / th
    F = A * (1 - nu / 2) * G / den
    gam = A * (1 - nu / 2) / den
    pm = 2.42 * e * (t / (2 * R)) ** 2.5 / ((1 - nu ** 2) ** 0.75 * (ls / (2 * R) - 0.45 * math.sqrt(t / (2 * R))))
    py = sy * t / R / (1 - F)
    k = pm / py
    pc = pm / 2 if k <= 1 else (py * (1 - py / (2 * pm)) if k <= 3 else 5 / 6 * py)
    pl = 2 * sy * t / R / (1 + math.sqrt(12 / (1 - nu ** 2)) * gam * H)
    lam = math.pi * R / lc
    pns = [(e * t / R * lam ** 4 / ((n * n - 1 + lam ** 2 / 2) * (n * n + lam ** 2) ** 2)
            + e * I * (n * n - 1) / (ls * R ** 3), n) for n in range(2, 31)]
    pn, n = min(pns)
    pyf = sy * t * rf / (R ** 2 * (1 - nu / 2 - gam))
    kk = e * c * 0.005 * R * (n * n - 1) / R ** 2
    # P_t: the root of σy = P σy/P_yf + kk P/(P_n − P) below min(P_yf, P_n): a quadratic.
    # σy (P_n − P) = P σy (P_n − P)/P_yf + kk P  →  (σy/P_yf) P² − (σy + σy P_n/P_yf + kk) P + σy P_n = 0
    qa, qb, qc = sy / pyf, -(sy + sy * pn / pyf + kk), sy * pn
    pt = (-qb - math.sqrt(qb * qb - 4 * qa * qc)) / (2 * qa)
    got = {m["clause"]: m for m in r["modes"]}
    assert got["6/9.5.1"]["limit"] == pytest.approx(pc, rel=1e-12)
    assert got["6/9.5.2"]["limit"] == pytest.approx(pl, rel=1e-12)
    assert got["6/9.13"]["limit"] == pytest.approx(pn, rel=1e-12) and got["6/9.13"]["n"] == n
    assert got["6/9.15.1(a)"]["limit"] == pytest.approx(pt, rel=1e-9)
    etas = {"6/9.5.1": 0.80, "6/9.5.2": 0.67, "6/9.13": 0.50, "6/9.15.1(a)": 0.50}
    p_all = min(got[c]["limit"] * etas[c] for c in etas)
    assert r["allowable"] == pytest.approx(p_all, rel=1e-9)
    req = {x["clause"]: x for x in r["requirements"]}
    assert req["6/9.15.1(b)"]["value"] == pytest.approx(e * hd * tw ** 3 / 12 / (a_s * R * hd / 2))
    assert req["6/9.15.1(c)"]["limit"] == pytest.approx(0.3 * math.sqrt(e / sy))
    assert req["6/9.15.1(d)"]["limit"] == pytest.approx(p_design * 2 * ro * ls * rs ** 2 / (6 * e * 0.5))
    assert req["6/9.15.1(d)"]["value"] == pytest.approx(I)


def test_sphere_and_plate_by_hand():
    s = Housing("s", "sphere", 0.1, 0.004, material=AL)
    r = check(s, FRESH, 50.0)
    pys = 2 * 276e6 * 0.004 / 0.1
    pes = 2 / math.sqrt(3 * (1 - 0.33 ** 2)) * 68.9e9 * (0.004 / 0.1) ** 2
    assert pes / pys > 1
    pcs = pys * 0.7391 / math.sqrt(1 + (pys / (0.3 * pes)) ** 2)
    assert r["modes"][0]["limit"] == pytest.approx(pcs, rel=1e-12)
    assert r["allowable"] == pytest.approx(0.67 * pcs, rel=1e-12)
    thin = Housing("s", "sphere", 0.5, 0.001, material=Material("x", 900e6, 70e9, 0.3))
    m = check(thin, FRESH, 1.0)["modes"][0]
    assert m["Pes"] / m["Pys"] <= 1
    assert m["limit"] == pytest.approx(0.2124 * m["Pes"], rel=1e-12)
    p = Housing("p", "plate", 0.05, 0.01, edge="clamped", material=AL)
    assert housing.plate_yield(p) == pytest.approx(276e6 * 1e-4 / (0.75 * 0.0025))
    assert check(p, FRESH, 10.0, safety=2.0)["allowable"] == pytest.approx(housing.plate_yield(p) / 2)
    p.edge = "simple"
    assert housing.plate_yield(p) == pytest.approx(276e6 * 1e-4 / (3 * 3.33 / 8 * 0.0025))


def test_classical_functions():
    """The classical values stay as functions for comparison."""
    h = Housing("t", "cylinder", 0.05, 0.002, 100.0, 100.0, material=AL)
    pb = 68.9e9 / (4 * (1 - 0.33 ** 2)) * (0.002 / 0.049) ** 3
    assert housing.cylinder_bay_buckling(h) == pytest.approx(pb, rel=1e-12)


def test_measure_open_tube():
    """An open tube: the wall from the volume, and the area agrees (UW-84)."""
    ro, ri, length = 0.05, 0.046, 0.3
    vol = math.pi * length * (ro ** 2 - ri ** 2)
    area = 2 * math.pi * length * (ro + ri) + 2 * math.pi * (ro ** 2 - ri ** 2)
    h, w = from_body("t", "cylinder", [0, -ro, -ro], [length, ro, ro], vol, area,
                     {"subshape.material": "al6061-t6", "subshape.frame_spacing_mm": "100"})
    assert h.wall == pytest.approx(0.004, rel=1e-12)
    # Frame spacing with no frame size: the frames are heavy supports, L_c = the spacing.
    assert h.bay == pytest.approx(0.1) and h.frame is None and h.compartment == pytest.approx(0.1)
    assert len(w) == 1 and "heavy supports" in w[0]
    with pytest.raises(ValueError, match="wall_mm"):
        from_body("e", "cylinder", [0, -ro, -ro], [length, ro, ro], math.pi * ro * ro * length, 1.0,
                  {"subshape.material": "al6061-t6"})
    with pytest.raises(ValueError, match="material"):
        from_body("t", "cylinder", [0, -ro, -ro], [length, ro, ro], vol, area, {})


def test_design(cad):
    """An envelope housing with its wall and frames given; radius and length from the body."""
    component(cad, "Shell", {"subshape.role": "envelope", "subshape.housing": "cylinder", "subshape.wall_mm": "6",
                             "subshape.material": "al6061-t6", "subshape.frame_spacing_mm": "150",
                             "subshape.frame_web_mm": "6", "subshape.frame_depth_mm": "10"},
              lambda c: c.box("Can", 300, 120, 120, [0, -60, -60]))
    d = assembly.read(cad)
    r = housing.from_design(d, SEAWATER, 200.0)
    (x,) = r["housings"]
    assert x["housing"]["wall"] == pytest.approx(0.006)
    assert x["housing"]["radius"] == pytest.approx(0.06)
    assert x["housing"]["bay"] == pytest.approx(0.15)
    assert x["housing"]["frame"]["side"] == "internal" and x["housing"]["compartment"] == pytest.approx(0.3)
    assert len(x["modes"]) == 4 and r["governing"] == "Can"
