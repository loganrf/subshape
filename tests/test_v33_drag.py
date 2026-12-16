"""V-33: REMUS bare hull and fins, axial drag (UW-30, UW-31), against Prestero 2001.

Source: T. Prestero, "Verification of a six-degree of freedom simulation model for the REMUS
autonomous underwater vehicle", MS thesis, MIT and WHOI, 2001 (sections 4.2.1 and 5.4, tables 2.1,
2.2 and 2.7):

- The empirical estimates of the axial drag coefficient of the hull (Bottaccini, Hoerner,
  Triantafyllou) are C_D = 0.11 to 0.13 on the frontal area A_f = 0.0285 m², at Re ≈ 1.3e6.
- The URI tow tank (full-scale vehicle, fresh water ρ = 999.1 kg/m³, 0 to 1.5 m/s) measured
  C_D = 0.267, with the fins, the sonar transponder and the nose pockets.

The limit comes from the source: the Hoerner estimate of the bare hull must be in the band of
the source's own empirical estimates (0.11 to 0.13). The hull with fins must stay below the
tow-tank value, and the difference is the drag area of the parts that the model does not have
(UW-32), which the test reports.
"""

from __future__ import annotations

import math

import pytest

from subshape.drag import DragModel, Fin, Hull, fin_form_factor, hull_form_factor, ittc57, kinematic_viscosity
from subshape.myring import REMUS, Myring
from subshape.water import FRESH, SEAWATER, Water

AF = 0.0285           # m², Prestero table 2.7
CD_EMPIRICAL = (0.11, 0.13)
CD_TOW_TANK = 0.267
FIN_PLANFORM = 6.65e-3   # m², one fin (table 2.2)
FIN_CHORD = 0.0747       # m, mean chord
FIN_TC = 0.12            # NACA 0012


def remus(with_fins: bool = True) -> DragModel:
    h = Myring(**REMUS)
    i = h.integrals()
    fins = [Fin(f"fin {k}", 2 * (1 + 0.2 * FIN_TC) * FIN_PLANFORM, FIN_CHORD, FIN_TC) for k in range(4)] if with_fins else []
    return DragModel(Hull(i["length"], h.d * 1e-3, i["area"]), fins)


def tank() -> Water:
    # The tow-tank water: fresh, ρ 999.1 kg/m³ (about 15 °C).
    assert FRESH.density() == pytest.approx(999.1, abs=0.1)
    return FRESH


@pytest.mark.parametrize("speed", [1.0, 1.5])
def test_bare_hull_in_the_empirical_band(speed):
    p = remus(with_fins=False).at(speed, tank())
    cd = p.total / (0.5 * tank().density() * speed ** 2 * AF)
    assert CD_EMPIRICAL[0] <= cd <= CD_EMPIRICAL[1], cd


def test_hull_and_fins_below_the_tow_tank():
    w = tank()
    p = remus().at(1.5, w)
    cd = p.total / (0.5 * w.density() * 1.5 ** 2 * AF)
    assert 0.11 < cd < CD_TOW_TANK
    # The drag area of the transponder, the nose pockets and the other small parts that the
    # model does not have (the UW-32 input that gives the tow-tank value).
    extra = (CD_TOW_TANK - cd) * AF
    assert 0.002 < extra < 0.006


def test_friction_line_and_form_factors():
    assert ittc57(1e6) == pytest.approx(0.075 / 16)
    assert hull_form_factor(0.1) == pytest.approx(1 + 1.5 * 0.1 ** 1.5 + 7e-3)
    assert fin_form_factor(0.12) == pytest.approx(1 + 0.24 + 60 * 0.12 ** 4)
    with pytest.raises(ValueError):
        ittc57(50)


def test_viscosity_against_ittc():
    # ITTC 7.5-02-01-03 (2011): fresh water 15 °C 1.1386e-6, 20 °C 1.0034e-6;
    # seawater (S 35.16504 g/kg) 15 °C 1.1883e-6 m²/s.
    assert kinematic_viscosity(FRESH) == pytest.approx(1.1386e-6, rel=2e-3)
    assert kinematic_viscosity(Water("f20", 0, 20)) == pytest.approx(1.0034e-6, rel=2e-3)
    assert kinematic_viscosity(SEAWATER) == pytest.approx(1.1883e-6, rel=2e-3)


def test_drag_scales_and_margin():
    m = remus()
    a, b = m.at(1.0, SEAWATER), m.at(2.0, SEAWATER)
    # Turbulent friction: R grows a little slower than V².
    assert 3.4 < b.total / a.total < 4.0
    m.margin_pct = 10
    assert m.at(1.0, SEAWATER).total == pytest.approx(1.1 * a.total)
    assert m.at(1.0, SEAWATER).power == pytest.approx(1.1 * a.total * 1.0)


def test_cross_flow():
    m = remus()
    for f in m.fins[:2]:
        f.side = f.planform
    for f in m.fins[2:]:
        f.plan = f.planform
    c = m.cross_flow(0.5, SEAWATER)
    rho = SEAWATER.density()
    side = 1.1 * m.hull.area / math.pi + 0.56 * 2 * m.fins[0].planform
    assert c["sway"] == pytest.approx(0.5 * rho * 0.25 * side)
    assert c["heave"] == pytest.approx(c["sway"])
    assert m.cross_flow(-0.5, SEAWATER)["sway"] == pytest.approx(-c["sway"])
    # S/π against ∫2r dx for the REMUS profile: within 2 %.
    h = Myring(**REMUS)
    import numpy as np
    x = np.linspace(0, h.length, 20001)
    exact = np.trapezoid(2 * h.radius(x), x) * 1e-6
    assert m.hull.projected == pytest.approx(exact, rel=0.02)
