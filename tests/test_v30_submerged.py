"""V-30: sphere and capped cylinder with G offset by a known amount (UW-10 to UW-15).

Closed forms: ∇ and B of the shape; heel and trim at rest from r = B − G; righting moment
F_B·|r|·sin α. Limits: 0.1 % on ∇ and B, 0.01° on the angles."""

from __future__ import annotations

import math

import numpy as np
import pytest

from subshape import assembly
from subshape.hydro import Mass, Volume, rest_angles, submerged
from subshape.water import G, SEAWATER

from conftest import component

R = 100.0             # mm, sphere radius
CR, CL = 50.0, 400.0  # mm, capped cylinder radius and length of the straight part
OFFSET = (-6.0, 4.0, -25.0)   # mm, G from the centre of the shape


def _rot_x(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def _rot_y(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def test_rest_angles_put_g_below_b():
    """The rest heel then trim turn r = B − G to the vertical, with the signs of the docs."""
    for r in ([0.0, 0.0, 1.0], [0.1, -0.2, 0.5], [-0.3, 0.2, 0.4], [0.02, 0.0, 0.03]):
        phi, theta = (math.radians(a) for a in rest_angles(r))
        v = _rot_y(theta) @ _rot_x(phi) @ np.asarray(r)
        assert abs(v[0]) < 1e-12 and abs(v[1]) < 1e-12 and v[2] > 0
    # G to port of B: the craft heels to port (negative); G forward of B: bow down (positive).
    assert rest_angles([0, -0.01, 0.05])[0] < 0
    assert rest_angles([-0.01, 0, 0.05])[1] > 0


def test_unstable_is_a_failure():
    s = submerged([Volume("v", "solid", 1e-3, [0, 0, 0])], [Mass("m", "x", 0.9, [0, 0, 0.01])], 1000.0)
    assert not s.stable and math.isnan(s.heel)
    assert any("not stable" in w for w in s.warnings)


def test_advice_brings_g_below_b_and_net_to_target():
    vols = [Volume("hull", "envelope", 0.02, [0.5, 0.0, 0.1])]
    masses = [Mass("a", "x", 19.0, [0.45, 0.01, 0.07])]
    s = submerged(vols, masses, 1025.0)
    a = s.advice
    m2 = masses + [Mass("ballast", "x", a["ballast_kg"], [*a["ballast_at"], 0.05])]
    s2 = submerged(vols, m2, 1025.0)
    assert s2.net_pct == pytest.approx(a["target_pct"], abs=1e-9)
    assert abs(s2.heel) < 1e-9 and abs(s2.trim) < 1e-9
    # Too heavy: the foam volume brings the net buoyancy to the target.
    heavy = [Mass("a", "x", 21.5, [0.5, 0.0, 0.07])]
    h = submerged(vols, heavy, 1025.0)
    vf = h.advice["foam_volume"]
    assert vf > 0
    h2 = submerged(vols + [Volume("foam", "foam", vf, [0.5, 0, 0.1])],
                   heavy + [Mass("foam", "x", vf * h.advice["foam_density"], [0.5, 0, 0.1])], 1025.0)
    assert h2.net_pct == pytest.approx(h.advice["target_pct"], abs=1e-9)


def _check(cad, volume_mm3, centre_mm, mass_kg):
    """Read the design and check it against the closed forms. ``centre_mm``: the centre of the
    shape in the model."""
    d = assembly.read(cad)
    rho = SEAWATER.density(0.0)
    s = submerged(d.volumes, d.masses, rho)
    b_ship = (np.asarray(centre_mm) - np.asarray(d.frame.origin)) * 1e-3
    g_ship = b_ship + np.asarray(OFFSET) * 1e-3
    assert s.volume == pytest.approx(volume_mm3 * 1e-9, rel=1e-3)
    size = max(d.extents["x"][1] - d.extents["x"][0], d.extents["z"][1] - d.extents["z"][0])
    assert np.max(np.abs(np.asarray(s.centre_of_buoyancy) - b_ship)) < 1e-3 * size
    assert np.allclose(s.centre_of_gravity, g_ship, atol=1e-9)
    r = -np.asarray(OFFSET)
    heel = math.degrees(math.atan2(r[1], r[2]))
    trim = math.degrees(math.atan2(-r[0], math.hypot(r[1], r[2])))
    assert s.heel == pytest.approx(heel, abs=0.01)
    assert s.trim == pytest.approx(trim, abs=0.01)
    assert s.bg == pytest.approx(-OFFSET[2] * 1e-3, abs=1e-3 * size)
    fb = rho * G * volume_mm3 * 1e-9
    assert s.net == pytest.approx(fb - G * mass_kg, rel=1e-3)
    for a in (30.0, 90.0, 150.0):
        assert s.moment(a) == pytest.approx(fb * np.linalg.norm(r) * 1e-3 * math.sin(math.radians(a)), rel=2e-3)
    return d, s


def test_v30_sphere(cad):
    centre = [300.0, 0.0, 200.0]
    component(cad, "Shell", {"subshape.role": "envelope"},
              lambda c: c.call("solid.sphere", center=centre, radius=R, body_name="Sphere"))
    mass = 4.0
    component(cad, "Ballast", {"subshape.role": "mass-item", "shipshape.mass_kg": mass,
                               "shipshape.cg_mm": ",".join(str(centre[i] + OFFSET[i]) for i in range(3))})
    d, s = _check(cad, 4 / 3 * math.pi * R ** 3, centre, mass)
    assert d.frame.origin == pytest.approx([centre[0] - R, 0.0, centre[2] - R])
    assert d.axis_z == pytest.approx(R * 1e-3)


def test_v30_capped_cylinder(cad):
    def make(c):
        c.call("solid.cylinder", base=[0, 0, 0], axis=[1, 0, 0], radius=CR, height=CL, body_name="Can")
        c.call("solid.sphere", center=[0, 0, 0], radius=CR, operation="join", targets=["Can"])
        c.call("solid.sphere", center=[CL, 0, 0], radius=CR, operation="join", targets=["Can"])

    component(cad, "Housing", {"shipshape.role": "envelope"}, make)   # a Shipshape role works too
    centre = [CL / 2, 0.0, 0.0]
    mass = 3.0
    component(cad, "Battery", {"subshape.role": "mass-item", "shipshape.mass_kg": mass,
                               "shipshape.cg_mm": ",".join(str(centre[i] + OFFSET[i]) for i in range(3))})
    assert cad.body_names() == ["Can"]
    _check(cad, math.pi * CR ** 2 * CL + 4 / 3 * math.pi * CR ** 3, centre, mass)
