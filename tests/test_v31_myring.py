"""V-31: Myring hull from the REMUS parameters against a numerical integral of the profile
(UW-01, UW-02, UW-03). Limit: 0.1 % on ∇ and LCB."""

from __future__ import annotations

import math

import numpy as np
import pytest

from subshape import assembly
from subshape.myring import REMUS, Fins, Myring, make_fins, make_hull, naca


def _simpson(h: Myring, n: int = 20000) -> tuple[float, float]:
    """∇ (mm³) and LCB (mm from the aft end) by Simpson's rule on each part (independent of the
    Gauss-Legendre sum in the module)."""
    v = m = 0.0
    for lo, hi in ((0, h.a), (h.a, h.a + h.b), (h.a + h.b, h.length)):
        s = np.linspace(lo, hi, n + 1)
        a = math.pi * h.radius(s) ** 2
        w = np.ones(n + 1)
        w[1:-1:2], w[2:-1:2] = 4, 2
        dv = (hi - lo) / n / 3
        v += dv * np.sum(w * a)
        m += dv * np.sum(w * a * (h.length - s))
    return v, m / v


def test_profile_ends():
    h = Myring(**REMUS)
    assert h.radius(0.0)[0] == pytest.approx(0.0)
    assert h.radius(h.a)[0] == pytest.approx(h.d / 2)
    assert h.radius(h.length)[0] == pytest.approx(0.0, abs=1e-9)
    # The tail slope at its end is tan θ.
    eps = 1e-4
    slope = (h.radius(h.length - eps)[0] - h.radius(h.length)[0]) / eps
    assert slope == pytest.approx(math.tan(h.theta), rel=1e-3)
    with pytest.raises(ValueError):
        Myring(a=100, b=0, c=200, d=200, theta=1.0)


def test_integrals_agree():
    h = Myring(**REMUS)
    v, lcb = _simpson(h)
    i = h.integrals()
    assert i["volume"] == pytest.approx(v * 1e-9, rel=1e-5)
    assert i["lcb"] == pytest.approx(lcb * 1e-3, rel=1e-5)


def test_v31_remus_hull(cad):
    h = Myring(**REMUS)
    r = make_hull(cad, h)
    v, lcb = _simpson(h)
    body = cad.measure([r["body"]])[r["body"]]
    assert body.closed
    assert body.volume == pytest.approx(v, rel=1e-3)
    assert body.center[0] == pytest.approx(lcb, abs=1e-3 * h.length)
    assert body.bbox_max[0] == pytest.approx(h.length, abs=0.01)
    # UW-02: a parameter change updates the hull with no re-run.
    cad.call("parameters.change", name="myring_b", expression="800 mm")
    h2 = Myring(**{**REMUS, "b": 800.0})
    v2, _ = _simpson(h2)
    assert cad.measure([r["body"]])[r["body"]].volume == pytest.approx(v2, rel=1e-3)
    # The role comes from the component.
    d = assembly.read(cad)
    assert [(b.name, b.role) for b in d.bodies] == [("Hull", "envelope")]


@pytest.mark.parametrize("layout", ["cruciform", "x"])
def test_fins(cad, layout):
    h = Myring(**REMUS)
    make_hull(cad, h)
    f = Fins(span=80, root_chord=100, tip_chord=60, x=150, sweep=20, thickness=0.12, layout=layout)
    r = make_fins(cad, f, radius_at_x=h.radius_at_x)
    m = cad.measure()
    fins = [m[b] for b in r["bodies"]]
    assert len(fins) == 4 and all(b.closed for b in fins)
    vols = [b.volume for b in fins]
    assert max(vols) == pytest.approx(min(vols), rel=1e-6)
    # The fin outside the hull: about the section area times the span (NACA 00xx area ≈ 0.685·t·c²).
    sec = lambda c: 0.685 * f.thickness * c * c   # noqa: E731
    approx = f.span * (sec(f.root_chord) + sec(f.tip_chord) + 4 * sec((f.root_chord + f.tip_chord) / 2)) / 6
    assert vols[0] == pytest.approx(approx, rel=0.15)
    # Turned 45° for x: no fin centre on the y = 0 or z = 0 planes.
    ys = [abs(b.center[1]) for b in fins]
    if layout == "x":
        assert min(ys) > 10
    else:
        assert min(ys) < 1e-6
    d = assembly.read(cad)
    assert sorted(b.role for b in d.bodies) == ["envelope"] + ["fin"] * 4
    assert r["area"] == pytest.approx(f.span * 80 * 1e-6)


def test_naca_section():
    lines = naca(0.12).splitlines()
    pts = np.array([[float(v) for v in ln.split()] for ln in lines[1:]])
    assert pts[0] == pytest.approx([1, 0], abs=1e-6) and pts[-1] == pytest.approx([1, 0], abs=1e-6)
    assert pts[:, 1].max() == pytest.approx(0.06, rel=0.01)
