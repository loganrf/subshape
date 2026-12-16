"""V-37: REMUS 6-DOF coefficients against Prestero 2001 (UW-60 to UW-64). Limit: 20 % for the
empirical terms (spec), 1 % for the fin lift slope formula.

Source values (Prestero, MS thesis, MIT/WHOI 2001): table 4.2 (Y_vv = Z_ww = −131 kg/m), table 4.3
(M_qq = N_rr = −9.40 kg·m²/rad²), table 9.3 (Z_ẇ = −35.5 kg, X_u̇ = −0.93 kg), table 2.2 (fin
C_Lα = 3.12 at an effective aspect ratio of 2.21).

Prestero's X_u̇ is that of a prolate spheroid of the same length (1.33 m) and diameter. The panel
method on the Myring hull gives about 1.5 kg: the Myring hull is fuller than a spheroid
(its volume is 25 % larger). The test checks the spheroid formula against Prestero's value, and
reports the panel value.
"""

from __future__ import annotations

import numpy as np
import pytest

from subshape.dof import combine, dof_model, fin_lift_slope, spheroid
from subshape.drag import DragModel, Fin, Hull
from subshape.myring import REMUS, Myring, revolution_mesh

RHO = 1030.0
NU = 1.19e-6
S_FIN, CHORD, TC, SPAN = 6.65e-3, 0.0747, 0.12, 0.0857


@pytest.fixture(scope="module")
def remus():
    h = Myring(**REMUS)
    i = h.integrals()
    pts, tris = revolution_mesh(h, 50, 32)
    xcb = i["lcb"]
    x_fin = xcb - 0.638
    r = 0.0955 + SPAN / 2
    fins = []
    for k, (dy, dz) in enumerate(((0, 1), (1, 0), (0, -1), (-1, 0))):
        f = Fin(f"fin {k}", 2 * (1 + 0.2 * TC) * S_FIN, CHORD, TC, centre=[x_fin, dy * r, dz * r])
        f.side, f.plan = (S_FIN, 0.0) if dz else (0.0, S_FIN)
        fins.append(f)
    drag = DragModel(Hull(i["length"], 0.191, i["area"]), fins)
    rb = combine([(30.5, [xcb, 0, -0.0196], np.diag([0.177, 3.45, 3.45]))])
    return dof_model(pts, tris, drag, rb, i["volume"], [xcb, 0, 0], RHO, 1.5, NU)


def test_added_mass(remus):
    c = remus.coefficients
    assert c["Z_wdot"] == pytest.approx(-35.5, rel=0.2)
    assert c["Y_vdot"] == pytest.approx(c["Z_wdot"], rel=1e-3)
    # Prestero's X_u̇: the spheroid of the same length and diameter.
    assert -spheroid(1.33 / 2, 0.191 / 2, RHO)["surge"] == pytest.approx(-0.93, rel=0.05)
    assert -2.0 < c["X_udot"] < -0.93


def test_cross_flow_drag(remus):
    c = remus.coefficients
    assert c["Y_vv"] == pytest.approx(-131, rel=0.2)
    assert c["Z_ww"] == pytest.approx(-131, rel=0.2)
    assert c["M_qq"] == pytest.approx(-9.40, rel=0.2)
    assert c["N_rr"] == pytest.approx(-9.40, rel=0.2)


def test_fin_lift(remus):
    assert fin_lift_slope(1.105) == pytest.approx(3.12, rel=0.01)
    f = remus.lift["fins"]
    # Rudder and stern planes: ρ C_Lα S (Prestero eq. 4.29), here from the fin's own aspect ratio.
    assert remus.coefficients["Y_uudr"] == pytest.approx(RHO * f["C_Lalpha"] * S_FIN, rel=1e-9)
    assert remus.coefficients["M_uuds"] == pytest.approx(RHO * f["C_Lalpha"] * S_FIN * f["x_plan"], rel=1e-9)
    assert remus.coefficients["Y_uudr"] == pytest.approx(21.4, rel=0.1)


def test_rigid_body_and_export(remus):
    m = remus.M_RB
    assert m[0, 0] == pytest.approx(30.5)
    # G is 19.6 mm below B: z_g = +0.0196 in the body frame (z down).
    assert remus.r_g[2] == pytest.approx(0.0196)
    assert m[0, 4] == pytest.approx(30.5 * 0.0196)
    assert np.allclose(m, m.T)
    assert np.allclose(remus.M_A, remus.M_A.T)
    y = remus.to_yaml()
    assert "M_A:" in y and "frame:" in y
    d = remus.as_dict()
    assert len(d["M"]) == 6 and d["units"]["mass"] == "kg"
