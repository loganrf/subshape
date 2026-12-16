"""V-34: endurance of T200 thrusters at a fixed command on a known battery (UW-41 to UW-43),
against a hand calculation from the T200 table. Limit 0.5 %.

Hand calculation: the 16 V row at 1700 µs gives the electrical power P of one thruster (read
here with the csv module, not with marinekit). Two thrusters and a 12 W hotel load draw
P_draw = (2 P + 12) / η_bus from a battery of E = 0.5 kWh (NMC, DoD 100 %, no reserve, Peukert
k = 1, η_bus 0.98). Endurance t = E / P_draw.

At a fixed command the thruster model keeps the power of the bollard row at the same rpm
(marinekit, on the safe side), so the endurance does not depend on the speed.
"""

from __future__ import annotations

import csv
import io

import pytest
from marinekit.energy import Battery

from subshape.drag import DragModel, Hull
from subshape.performance import performance, speed_at_power, t200, t200_csv
from subshape.water import SEAWATER


def row(pwm: int, volts: int = 16) -> dict:
    for r in csv.DictReader(io.StringIO(t200_csv(volts))):
        if int(float(r["pwm_us"])) == pwm:
            return {k: float(v) for k, v in r.items()}
    raise KeyError(pwm)


def battery() -> Battery:
    return Battery(energy=0.5, voltage=14.8, chemistry="nmc", dod=100, reserve=0, peukert=1.0, eta_bus=0.98)


def model() -> DragModel:
    # A small torpedo AUV: L 1.2 m, D 0.15 m, S 0.5 m².
    return DragModel(Hull(1.2, 0.15, 0.5))


def test_endurance_at_fixed_command():
    p = row(1700)["power_w"]
    th = t200(16, count=2)
    hand = 0.5 * 1000 / ((2 * p + 12) / 0.98)
    pf = performance(model(), th, battery(), SEAWATER, [1.0], hotel_w=12, levels=[100 * p / th.max_power])
    lv = pf.levels[0]
    assert lv.power == pytest.approx(p, rel=1e-12)
    assert lv.endurance_h == pytest.approx(hand, rel=5e-3)
    # The speed is where 2 T(V) = R(V), and the range is t·V.
    assert 2 * th.thrust_at(lv.speed, p) == pytest.approx(model().at(lv.speed, SEAWATER).total, rel=1e-6)
    assert lv.range_km == pytest.approx(hand * lv.speed * 3.6, rel=5e-3)


def test_bollard_thrust_is_the_table():
    r = row(1900)
    th = t200(16)
    assert th.t0(r["power_w"]) == pytest.approx(r["thrust_kgf"] * 9.80665, rel=0.02)


def test_speed_table_and_best_range():
    th = t200(16, count=1)
    speeds = [0.2 * k for k in range(1, 16)]
    pf = performance(model(), th, battery(), SEAWATER, speeds, hotel_w=12)
    rows = [r for r in pf.rows if r.power is not None]
    assert len(rows) >= 10
    for r in rows:
        # Thrust of the one thruster at the row's power and speed is the drag.
        assert th.thrust_at(r.speed, r.power) == pytest.approx(r.drag, rel=1e-5, abs=1e-6)
        assert r.p_draw == pytest.approx((r.p_elec + 12) / 0.98, rel=1e-9)
        assert r.endurance_h == pytest.approx(0.5 * 1000 / r.p_draw, rel=1e-9)
        assert r.range_km == pytest.approx(r.endurance_h * r.speed * 3.6, rel=1e-6)
    # With a hotel load the least energy per km is at a speed above the slowest.
    b = pf.best
    assert b is not None and speeds[0] < b["speed"] < speeds[-1]
    assert b["wh_per_km"] <= min(r.wh_per_km for r in rows) + 1e-9
    # The speed rises with the power level.
    v = [lv.speed for lv in pf.levels]
    assert v == sorted(v) and v[0] > 0


def test_no_power_no_speed():
    assert speed_at_power(model(), t200(16), 0.0, SEAWATER) == 0.0
