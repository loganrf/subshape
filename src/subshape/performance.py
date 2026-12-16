"""Speed, power and endurance of a submerged craft (spec UW-40 to UW-45).

The thrusters and the battery come from marinekit (the shared energy module, EL1 and EL2):
:class:`marinekit.thruster.Thruster` and :class:`marinekit.energy.Battery`.

Method
------
- UW-40, speed for a power: the speed V where the thrust of all thrusters, less the thrust
  deduction, is equal to the drag: n · T(V (1 − w), P) · (1 − t) = R(V). T falls linearly with the
  advance speed to zero at the pitch speed (marinekit). Bisection on V.
- At each speed of a table: the thrust for R (one thruster: R / (n (1 − t))), the electrical power
  for it (marinekit ``power_for``), then the battery (marinekit ``battery_range`` with
  ``Drive(electrical=True)``): the power from the battery with the hotel load, the endurance, the
  range and the energy per distance (UW-43).
- UW-45: the speed of the least energy per distance (marinekit, a parabola through the three
  smallest rows).
- UW-42: the T200 data of Blue Robotics (16 V and 20 V) is built in: :func:`t200`.

The drag margin (UW-33) is in R, so the marinekit sea margin is 0 here.

Units: m/s and kn, N, W, h, km (marinekit gives kn, kW and nm; this module converts).
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from importlib import resources
from typing import Sequence

from marinekit.energy import Battery, Drive, battery_range
from marinekit.thruster import KNOT, Thruster, thruster_points

from .drag import DragModel
from .water import Water

NM = 1.852            # km per nautical mile
T200_VOLTS = (16, 20)
#: kn: the advance speed of zero thrust of the T200 at full power (marinekit docs/thruster.md:
#: "For the T200, 7 to 8 kn is a fair value").
T200_V_MAX = 7.5
LEVELS = (10.0, 25.0, 50.0, 75.0, 100.0)


def t200_csv(voltage: int = 16) -> str:
    """The CSV text of the built-in T200 table."""
    if voltage not in T200_VOLTS:
        raise ValueError(f"T200 data is built in for {' and '.join(map(str, T200_VOLTS))} V")
    return resources.files("subshape").joinpath(f"data/t200-{voltage}v.csv").read_text()


def t200(voltage: int = 16, count: int = 1, v_max: float = T200_V_MAX) -> Thruster:
    """The built-in T200 thruster (Blue Robotics data, September 2019)."""
    return Thruster.from_csv(t200_csv(voltage), v_max=v_max, count=count, voltage=float(voltage))


def thrust_net(th: Thruster, speed: float, power: float, w: float, t: float) -> float:
    """N, all thrusters less the thrust deduction, at ``speed`` (m/s) and ``power`` (W, each)."""
    return th.count * th.thrust_at(speed * (1 - w), power) * (1 - t)


def speed_at_power(model: DragModel, th: Thruster, power: float, water: Water, depth: float = 0.0,
                   w: float = 0.0, t: float = 0.0) -> float:
    """m/s where the net thrust at ``power`` (W, each thruster) is equal to the drag (UW-40)."""
    if power <= 0 or th.t0(power) <= 0:
        return 0.0
    hi = th.vmax_at(power) / max(1 - w, 1e-9)
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if thrust_net(th, mid, power, w, t) > model.at(mid, water, depth).total:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-9:
            break
    return 0.5 * (lo + hi)


@dataclass
class Level:
    pct: float           # % of the maximum power of a thruster
    power: float         # W, each thruster
    speed: float         # m/s
    drag: float          # N
    p_draw: float        # W from the battery (thrusters + hotel, after the bus losses)
    endurance_h: float
    range_km: float


@dataclass
class Row:
    speed: float         # m/s
    speed_kn: float
    drag: float          # N
    pe: float            # W, R·V
    thrust: float        # N, one thruster
    power: float | None  # W, one thruster (electrical); None: the thrusters cannot give the thrust
    p_elec: float | None # W, all thrusters
    load_pct: float | None
    p_draw: float | None # W from the battery
    endurance_h: float | None
    range_km: float | None
    wh_per_km: float | None
    notes: list[str] = field(default_factory=list)


@dataclass
class Performance:
    rows: list[Row]
    levels: list[Level]
    best: dict | None            # speed (m/s, kn), range (km), Wh/km at the least energy per km
    battery: dict
    thruster: dict
    hotel_w: float
    w: float
    t: float
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"rows": [asdict(r) for r in self.rows], "levels": [asdict(v) for v in self.levels],
                "best": self.best, "battery": self.battery, "thruster": self.thruster, "hotel_w": self.hotel_w,
                "w": self.w, "t": self.t, "notes": list(self.notes)}


def performance(model: DragModel, th: Thruster, battery: Battery, water: Water, speeds: Sequence[float],
                depth: float = 0.0, hotel_w: float = 0.0, w: float = 0.0, t: float = 0.0,
                levels: Sequence[float] = LEVELS) -> Performance:
    """The drag, the thruster power and the battery at each speed (m/s), the speed at each power
    level (% of the maximum power of a thruster) and the speed of the least energy per km."""
    if not 0 <= w < 1 or not 0 <= t < 1:
        raise ValueError("wake fraction w and thrust deduction t: 0 to below 1")
    if hotel_w < 0:
        raise ValueError("the hotel load must not be below 0")
    drive = Drive(hotel=hotel_w / 1000, margin=0.0, electrical=True)
    speeds = sorted(v for v in speeds if v > 0)
    drags = [model.at(v, water, depth) for v in speeds]
    tp = thruster_points([{"speed": v / KNOT, "rt": d.total / 1000, "pe": d.power / 1000} for v, d in zip(speeds, drags)],
                         th, w=w, t=t, margin=0.0)
    en = battery_range(tp, battery, drive)
    by_speed = {round(p.speed, 9): p for p in en.points}
    rows = []
    for v, d, q in zip(speeds, drags, tp):
        e = by_speed.get(round(q.speed, 9))
        rows.append(Row(v, v / KNOT, d.total, d.power, q.thrust * 1000, q.power_w,
                        None if q.pb_kw is None else q.pb_kw * 1000, q.load_pct,
                        None if e is None else e.p_draw_kw * 1000, None if e is None else e.endurance_h,
                        None if e is None else e.range_nm * NM, None if e is None else e.energy_per_nm * 1000 / NM,
                        list(q.notes) + ([] if e is None else list(e.notes))))
    best = None
    if en.best_range:
        b = en.best_range
        best = {"speed": b["speed_kn"] * KNOT, "speed_kn": b["speed_kn"], "range_km": b["range_nm"] * NM,
                "wh_per_km": b["energy_per_nm"] * 1000 / NM, "from_fit": b["from_fit"]}
    lv = []
    for pct in levels:
        p = th.max_power * pct / 100
        v = speed_at_power(model, th, p, water, depth, w, t)
        p_draw = (th.count * p + hotel_w) / battery.eta_bus
        hours = battery.endurance(p_draw / 1000)
        lv.append(Level(pct, p, v, model.at(v, water, depth).total if v > 0 else 0.0, p_draw, hours,
                        hours * v * 3.6))
    return Performance(rows, lv, best, battery.as_dict(), th.as_dict() | {"max_power": th.max_power,
                       "max_thrust": th.max_thrust}, hotel_w, w, t, list(en.notes))
