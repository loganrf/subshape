"""S6: pressure housing checks (classical formulas) against hand calculations, and the
measurement of the housing on the body (UW-84). V-40 (a worked example of the ABS rule) waits for
the rule text."""

from __future__ import annotations

import math

import pytest

from subshape import assembly, housing
from subshape.housing import Housing, Material, check, from_body
from subshape.water import FRESH, SEAWATER

from conftest import component

AL = Material("al6061-t6", 276e6, 68.9e9, 0.33)


def test_cylinder_by_hand():
    h = Housing("t", "cylinder", 0.05, 0.005, 0.3, 0.3, material=AL)
    r = check(h, SEAWATER, 100.0)
    rm = 0.0475
    py = 276e6 * 0.005 / rm
    d = 2 * rm
    pc = 2.42 * 68.9e9 * (0.005 / d) ** 2.5 / ((1 - 0.33 ** 2) ** 0.75 * (0.3 / d - 0.45 * math.sqrt(0.005 / d)))
    assert r["modes"][0]["pressure"] == pytest.approx(py, rel=1e-12)
    assert r["modes"][1]["pressure"] == pytest.approx(pc, rel=1e-12)
    assert r["collapse"] == pytest.approx(min(py, pc))
    assert r["allowable"] == pytest.approx(min(py, pc) / 1.5)
    assert SEAWATER.pressure(r["allowable_depth"]) == pytest.approx(r["allowable"], rel=1e-9)
    assert r["ok"] is True


def test_long_tube_floor():
    """A very long bay: not less than the Bresse value."""
    h = Housing("t", "cylinder", 0.05, 0.002, 10.0, 10.0, material=AL)
    pb = 68.9e9 / (4 * (1 - 0.33 ** 2)) * (0.002 / 0.049) ** 3
    assert housing.cylinder_bay_buckling(h) >= pb - 1e-6
    h2 = Housing("t", "cylinder", 0.05, 0.002, 100.0, 100.0, material=AL)
    assert housing.cylinder_bay_buckling(h2) == pytest.approx(pb, rel=1e-12)


def test_sphere_and_plate_by_hand():
    s = Housing("s", "sphere", 0.1, 0.004, material=AL)
    r = check(s, FRESH, 50.0, knockdown=0.25)
    rm = 0.098
    assert r["modes"][0]["pressure"] == pytest.approx(2 * 276e6 * 0.004 / rm)
    zo = 2 * 68.9e9 * (0.004 / rm) ** 2 / math.sqrt(3 * (1 - 0.33 ** 2))
    assert r["modes"][1]["pressure"] == pytest.approx(0.25 * zo)
    p = Housing("p", "plate", 0.05, 0.01, edge="clamped", material=AL)
    assert housing.plate_yield(p) == pytest.approx(276e6 * 1e-4 / (0.75 * 0.0025))
    p.edge = "simple"
    assert housing.plate_yield(p) == pytest.approx(276e6 * 1e-4 / (3 * 3.33 / 8 * 0.0025))


def test_measure_open_tube():
    """An open tube: the wall from the volume, and the area agrees (UW-84)."""
    ro, ri, length = 0.05, 0.046, 0.3
    vol = math.pi * length * (ro ** 2 - ri ** 2)
    area = 2 * math.pi * length * (ro + ri) + 2 * math.pi * (ro ** 2 - ri ** 2)
    h, w = from_body("t", "cylinder", [0, -ro, -ro], [length, ro, ro], vol, area,
                     {"subshape.material": "al6061-t6", "subshape.frame_spacing_mm": "100"})
    assert h.wall == pytest.approx(0.004, rel=1e-12)
    assert h.bay == pytest.approx(0.1) and not w
    with pytest.raises(ValueError, match="wall_mm"):
        from_body("e", "cylinder", [0, -ro, -ro], [length, ro, ro], math.pi * ro * ro * length, 1.0,
                  {"subshape.material": "al6061-t6"})
    with pytest.raises(ValueError, match="material"):
        from_body("t", "cylinder", [0, -ro, -ro], [length, ro, ro], vol, area, {})


def test_design(cad):
    """An envelope housing with its wall given; radius and length from the body."""
    component(cad, "Shell", {"subshape.role": "envelope", "subshape.housing": "cylinder", "subshape.wall_mm": "6",
                             "subshape.material": "al6061-t6", "subshape.frame_spacing_mm": "150"},
              lambda c: c.box("Can", 300, 120, 120, [0, -60, -60]))
    d = assembly.read(cad)
    r = housing.from_design(d, SEAWATER, 200.0)
    (x,) = r["housings"]
    assert x["housing"]["wall"] == pytest.approx(0.006)
    assert x["housing"]["radius"] == pytest.approx(0.06)
    assert x["housing"]["bay"] == pytest.approx(0.15)
    assert r["governing"] == "Can"
