"""V-38: a six-thruster vectored frame against a hand calculation (UW-44), and tether drag (UW-35)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from subshape import allocation as al
from subshape import assembly
from subshape.allocation import Tether, Unit, bounded_lp, limits, matrix
from subshape.water import FRESH, SEAWATER

from conftest import component

F, R = 40.0, 30.0             # N, forward and reverse thrust of each thruster
A, B, C, H = 0.2, 0.15, 0.1, 0.05
S = math.sqrt(0.5)


def frame(f=F, r=R):
    """Four horizontal thrusters at 45° at (±A, ±B, 0) and two vertical at (0, ±C, H), ship frame."""
    return [Unit("fp", [A, B, 0], [S, -S, 0], f, r, "x"), Unit("fs", [A, -B, 0], [S, S, 0], f, r, "x"),
            Unit("ap", [-A, B, 0], [S, S, 0], f, r, "x"), Unit("as", [-A, -B, 0], [S, -S, 0], f, r, "x"),
            Unit("vp", [0, C, H], [0, 0, 1], f, r, "x"), Unit("vs", [0, -C, H], [0, 0, 1], f, r, "x")]


def test_matrix_by_hand():
    b = matrix(frame(), [0, 0, 0])
    # fp: d = (S, -S, 0) ship = (S, S, 0) body; r = (A, B, 0) ship = (A, -B, 0) body.
    # r × d = (0, 0, A·S + B·S).
    assert b[:, 0] == pytest.approx([S, S, 0, 0, 0, (A + B) * S], abs=1e-12)
    # vp: d = (0, 0, -1) body at r = (0, -C, -H): r × d = (C, 0, 0).
    assert b[:, 4] == pytest.approx([0, 0, -1, C, 0, 0], abs=1e-12)
    # About a point 0.1 m forward, the vertical thrusters give pitch: M = −(−0.1)·(−1)... r = (−0.1, −C, −H).
    b2 = matrix(frame(), [0.1, 0, 0])
    assert b2[:, 4] == pytest.approx([0, 0, -1, C, -0.1, 0], abs=1e-12)


def test_pure_limits_by_hand():
    lim = {(x["dof"], x["sign"]): x["value"] for x in limits(frame(), [0, 0, 0])}
    # Surge: all four horizontal thrusters; each pair must cancel sway and yaw. Forward: fp and
    # fs forward (F), ap and as... all four push +x with the same magnitude, limited by reverse? No:
    # fp (S,-S) and fs (S,S) forward give +x; ap (S,S) and as (S,-S) forward give +x too. So 4·F·S.
    assert lim[("X", 1)] == pytest.approx(4 * F * S, abs=1e-9)
    assert lim[("X", -1)] == pytest.approx(4 * R * S, abs=1e-9)
    # Sway (body +y = starboard = ship −y): fp and as forward, fs and ap in reverse. The x parts
    # cancel only with the same thrust on each, so each gives R: 4·R·S. Both ways.
    assert lim[("Y", 1)] == pytest.approx(4 * R * S, abs=1e-9)
    assert lim[("Y", -1)] == pytest.approx(4 * R * S, abs=1e-9)
    # Heave (body +z = down): both vertical in reverse; up: both forward.
    assert lim[("Z", 1)] == pytest.approx(2 * R, abs=1e-9)
    assert lim[("Z", -1)] == pytest.approx(2 * F, abs=1e-9)
    # Roll: one up, one down, with no heave: the smaller of F and R on each, lever C.
    assert lim[("K", 1)] == pytest.approx(2 * R * C, abs=1e-9)
    assert lim[("K", -1)] == pytest.approx(2 * R * C, abs=1e-9)
    # Pitch: no thruster gives it about the origin.
    assert lim[("M", 1)] == 0.0 and lim[("M", -1)] == 0.0
    # Yaw: fp forward with as in reverse, and fs in reverse with ap forward (or all the other way):
    # the forces of each pair cancel only with the same thrust, so R each, lever (A + B)·S.
    assert lim[("N", 1)] == pytest.approx(4 * R * (A + B) * S, abs=1e-9)
    assert lim[("N", -1)] == pytest.approx(4 * R * (A + B) * S, abs=1e-9)


def test_lp_against_enumeration():
    """The simplex against all the vertices of a small random problem."""
    rng = np.random.default_rng(3)
    for _ in range(20):
        n = 4
        a = rng.normal(size=(2, n))
        c = rng.normal(size=n)
        lo, hi = -rng.uniform(0.5, 2, n), rng.uniform(0.5, 2, n)
        u = bounded_lp(c, a, np.zeros(2), lo, hi)
        assert np.allclose(a @ u, 0, atol=1e-9)
        assert np.all(u >= lo - 1e-9) and np.all(u <= hi + 1e-9)
        best = -np.inf          # vertices: n − 2 variables at a bound, solve for the other 2
        import itertools
        for free in itertools.combinations(range(n), 2):
            fixed = [j for j in range(n) if j not in free]
            for bnd in itertools.product(*[(lo[j], hi[j]) for j in fixed]):
                x = np.zeros(n)
                x[fixed] = bnd
                m = a[:, free]
                if abs(np.linalg.det(m)) < 1e-12:
                    continue
                x[list(free)] = np.linalg.solve(m, -a[:, fixed] @ np.array(bnd))
                if np.all(x >= lo - 1e-9) and np.all(x <= hi + 1e-9):
                    best = max(best, c @ x)
        assert c @ u == pytest.approx(best, abs=1e-9)


def test_speeds_with_cd_area():
    units = frame()
    a = al.allocate(units, [0, 0, 0], drag=None, water=FRESH, cd_area={"surge": 0.05, "sway": 0.08, "heave": 0.1})
    rho = FRESH.density(0)
    sp = {(s["direction"], s["sign"]): s for s in a.speeds}
    # No thrust drop data (no marinekit thruster): speed from F = ½ρ C_D·A V².
    assert sp[("surge", 1)]["speed"] == pytest.approx(math.sqrt(2 * 4 * F * S / (rho * 0.05)), rel=1e-9)
    assert sp[("heave", -1)]["speed"] == pytest.approx(math.sqrt(2 * 2 * F / (rho * 0.1)), rel=1e-9)


def test_tether():
    t = Tether(0.008, 100.0)
    d = t.drag(0.5, SEAWATER)
    rho = SEAWATER.density(0)
    assert d["drag"] == pytest.approx(0.5 * rho * 1.2 * 0.008 * 100 * 0.25)
    assert d["load_at_craft"] == pytest.approx(d["drag"] / 2)


def test_design(cad):
    """Thrusters read from a design: axis from the property or from the body."""
    from subshape.performance import t200

    component(cad, "Frame", {"subshape.role": "envelope"}, lambda c: c.box("Frame", 500, 300, 200, [-250, -150, -100]))
    component(cad, "Fwd port", {"subshape.role": "thruster", "subshape.thrust_axis": "1,-1,0", "subshape.thruster": "t200-16"},
              lambda c: c.box("T1", 40, 40, 40, [180, 130, -20]))
    component(cad, "Vert", {"subshape.role": "thruster", "subshape.reverse_pct": "50"},
              lambda c: c.box("T2", 30, 30, 90, [-15, -15, 110]))
    d = assembly.read(cad)
    units, warnings = al.units_from_design(cad, d)
    by = {u.name: u for u in units}
    assert by["T1"].axis == pytest.approx([S, -S, 0])
    assert by["T1"].axis_from == "property"
    assert by["T1"].reverse == pytest.approx(by["T1"].forward * al.T200_REVERSE[16])
    assert by["T2"].axis == pytest.approx([0, 0, 1], abs=1e-9)
    assert by["T2"].axis_from == "body" and any("T2" in w for w in warnings)
    assert by["T2"].reverse == pytest.approx(0.5 * by["T2"].forward)
    assert by["T1"].forward == pytest.approx(t200(16).t0(t200(16).max_power))
    a = al.from_design(cad, d, SEAWATER, origin="cb")
    o = np.asarray(a.origin_ship_m)
    j = [u.name for u in a.units].index("T2")
    r = al.T3 @ (np.asarray(by["T2"].position) - o)
    dd = al.T3 @ np.array([0.0, 0.0, 1.0])
    assert np.array(a.matrix)[:, j] == pytest.approx(np.concatenate([dd, np.cross(r, dd)]), abs=1e-12)
    # Roll and pitch free (default, dofs=4): up is the forward thrust of T2, and τ has the pitch
    # and roll moments of T2 about B. With all six pure, T2 off B cannot give a pure heave force.
    assert a.limit("Z", -1) == pytest.approx(by["T2"].forward, rel=1e-9)
    up = next(x for x in a.limits if x["dof"] == "Z" and x["sign"] == -1)
    assert up["tau"][:3] == pytest.approx([0, 0, -by["T2"].forward], abs=1e-9) and up["tau"][5] == pytest.approx(0, abs=1e-9)
    a6 = al.from_design(cad, d, SEAWATER, origin="cb", dofs=6)
    assert a6.limit("Z", -1) == 0.0
    assert {s["direction"] for s in a.speeds} == {"surge", "sway", "heave"}
