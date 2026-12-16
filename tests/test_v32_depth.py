"""V-32: a foam block and a steel housing at 100 m and 1000 m against a hand calculation with
TEOS-10 density from gsw (UW-20 to UW-23). Limit: 0.05 % on net buoyancy."""

from __future__ import annotations

import gsw
import numpy as np
import pytest

from subshape import assembly
from subshape.hydro import Mass, Volume, depth_budget
from subshape.water import FRESH, G, SEAWATER, Water, water

from conftest import component

# The housing: a steel cylinder 150 mm diameter, 600 mm long, with a compliance of 40 mm³/MPa.
# The foam: a block 300 x 120 x 60 mm, K = 2500 MPa, water uptake 1.5 % at the rated depth.
HOUSING_V = np.pi * 75.0 ** 2 * 600.0 * 1e-9      # m³
HOUSING_C = 40.0 * 1e-9 / 1e6                      # m³/Pa
FOAM_V = 300 * 120 * 60 * 1e-9
FOAM_K = 2500e6
FOAM_U = 1.5
STEEL_MASS = 8.2                                   # kg (shell and contents as one mass item)
FOAM_DENSITY = 420.0                               # kg/m³
RATED = 1000.0


def _hand_pressure(w: Water, depth: float, steps: int = 20000) -> float:
    """p (Pa) at a depth by the trapezoid rule on dp = ρ(p)·g·dh with gsw (predictor-corrector)."""
    p, dh = 0.0, depth / steps
    for _ in range(steps):
        r0 = gsw.rho(w.salinity, gsw.CT_from_t(w.salinity, w.temperature, p / 1e4), p / 1e4)
        pp = p + r0 * G * dh
        r1 = gsw.rho(w.salinity, gsw.CT_from_t(w.salinity, w.temperature, pp / 1e4), pp / 1e4)
        p += (r0 + r1) / 2 * G * dh
    return p


def _hand_net(w: Water, depth: float) -> float:
    p = _hand_pressure(w, depth)
    pr = _hand_pressure(w, RATED)
    rho = gsw.rho(w.salinity, gsw.CT_from_t(w.salinity, w.temperature, p / 1e4), p / 1e4)
    v = HOUSING_V - HOUSING_C * p + FOAM_V * (1 - p / FOAM_K)
    m = STEEL_MASS + FOAM_V * FOAM_DENSITY + rho * FOAM_V * FOAM_U / 100 * p / pr
    return rho * G * v - G * m


def test_surface_density_matches_ittc():
    # ITTC 7.5-02-01-03 (2011): fresh water 999.10 kg/m³ and seawater 1026.02 kg/m³ at 15 °C.
    # The seawater preset is SA 35.16504 g/kg; the ITTC table is near it.
    assert FRESH.density(0) == pytest.approx(999.10, abs=0.02)
    assert SEAWATER.density(0) == pytest.approx(1026.0, abs=0.1)
    assert water("fresh") is FRESH
    with pytest.raises(ValueError):
        Water("x", 50.0, 10.0)


@pytest.mark.parametrize("w", [FRESH, SEAWATER], ids=["fresh", "seawater"])
def test_pressure_by_hand(w):
    for h in (100.0, 1000.0):
        assert w.pressure(h) == pytest.approx(_hand_pressure(w, h), rel=1e-6)


@pytest.mark.parametrize("w", [FRESH, SEAWATER], ids=["fresh", "seawater"])
def test_v32_python(w):
    vols = [Volume("housing", "envelope", HOUSING_V, [0.3, 0, 0.075], compliance=HOUSING_C),
            Volume("foam", "foam", FOAM_V, [0.3, 0, 0.18], bulk_modulus=FOAM_K, uptake_pct=FOAM_U)]
    masses = [Mass("steel", "mass-item", STEEL_MASS, [0.3, 0, 0.06]),
              Mass("foam", "material", FOAM_V * FOAM_DENSITY, [0.3, 0, 0.18])]
    rows = depth_budget(vols, masses, w, [0.0, 100.0, 1000.0], rated_depth=RATED)
    for r in rows[1:]:
        assert r.net == pytest.approx(_hand_net(w, r.depth), rel=5e-4)
    # The foam loses volume and takes up water: the net buoyancy goes down with depth here.
    assert rows[2].uptake > rows[1].uptake > 0


def test_v32_from_the_design(cad):
    def housing(c):
        c.call("solid.cylinder", base=[0, 0, 75], axis=[1, 0, 0], radius=75, height=600, body_name="Housing")

    def foam(c):
        c.call("solid.box", length=300, width=120, height=60, corner=[150, -60, 150], body_name="Foam")

    component(cad, "Housing", {"subshape.role": "envelope", "subshape.housing_mm3_per_mpa": 40}, housing)
    component(cad, "Foam", {"subshape.role": "foam", "subshape.foam_bulk_modulus_mpa": 2500,
                            "subshape.foam_uptake_pct": FOAM_U}, foam)
    component(cad, "Contents", {"subshape.role": "mass-item", "shipshape.mass_kg": STEEL_MASS,
                                "shipshape.cg_mm": "300,0,60"})
    d = assembly.read(cad)
    foam_body = next(v for v in d.volumes if v.name == "Foam")
    assert foam_body.bulk_modulus == pytest.approx(FOAM_K)
    assert foam_body.uptake_pct == pytest.approx(FOAM_U)
    housing_body = next(v for v in d.volumes if v.name == "Housing")
    assert housing_body.compliance == pytest.approx(HOUSING_C)
    # The foam has SolidCraft's Default material; give it the foam density by hand for the check.
    masses = [m for m in d.masses if m.name != "Foam"] + [Mass("Foam", "material", FOAM_V * FOAM_DENSITY, foam_body.centre)]
    rows = depth_budget(d.volumes, masses, SEAWATER, [100.0, 1000.0], rated_depth=RATED)
    for r in rows:
        assert r.net == pytest.approx(_hand_net(SEAWATER, r.depth), rel=5e-4)
