"""Ballast, diving and emergency (spec UW-70 to UW-76).

Tanks and conditions
--------------------
The data is a marinekit loading file (``items``, ``tanks``, ``conditions``, ``compartments``,
``downflooding``), as in Shipshape. Units there: t, m, m³, t/m³. Subshape adds:

- ``kind`` of a tank: ``main`` (main ballast tank), ``trim``, ``compensating`` or ``other``
  (default ``other``);
- a tank can be a ``box`` of ship planes. In Subshape a box tank is the box itself (a prism), not
  the hull cut by the box. A ``body`` tank is a closed body of the design (role ``tank``).

A tank holds water of the case's density unless it gives a ``density``. A tank must be inside a
buoyant body (an ``envelope`` or ``solid``): the tank's water is a weight, and the volume of
the tank is part of the buoyant volume. A saddle tank outside the pressure hull is in the
envelope of the outer hull.

The design's own masses (materials and mass items) are always on board. The items of a condition
(payload, crew) are added to them. Tanks of kind ``main`` are full in the submerged analyses,
unless the condition gives their fill.

Equilibrium polygon (UW-71)
---------------------------
Submerged, the craft is neutral when

    m + Σ bᵢ = ρ∇                       (force)
    m·(x_G − x_r) + Σ bᵢ·(xᵢ − x_r) = ρ∇·(x_B − x_r)     (longitudinal moment)

with bᵢ the water in the trim and compensating tanks and x_r a reference station. So a condition
needs the ballast b = ρ∇ − m and the moment M = ρ∇·(x_B − x_r) − m·(x_G − x_r). Tank i, from
empty to full, gives the segment cᵢ·(1, xᵢ − x_r) (cᵢ its capacity in kg, xᵢ the x of its full
centroid). The set of all (b, M) that the tanks can give is the sum of these segments: a convex
polygon (a zonotope) with at most 2n corners. A condition can be balanced when its point is in
the polygon; the fills come from a linear programme (the least water that balances it). The
x of a tank's water is taken as the x of its full centroid: this is exact for a tank with level
fill and vertical ends, such as a box.

Free surface (UW-72)
--------------------
A part-full tank has a free surface. Its effect on a righting arm is a rise of G of
ρ_t·i/m, with i the fill plane's second moment about its own centroid line: i_t (for roll, about a
longitudinal line) and i_l (for pitch). Under water, the effective BG in roll is
BG − Σρ_t·i_t/m and in pitch BG − Σρ_t·i_l/m. On the surface, GM in roll is the floating GM less
Σρ_t·i_t/Δ.

Diving and surfacing (UW-72)
----------------------------
From a condition with the main ballast tanks empty, the main tanks fill together in steps. At each
step the craft floats (marinekit equilibrium, free trim and heel) and GM comes from the waterplane;
when the mass is more than ρ∇ the craft is under water and the righting arm comes from BG.

Emergency (UW-73, UW-74)
------------------------
- Drop weight: the bodies with role ``drop-weight`` go (their mass and their volume).
- One compartment flooded (each in turn): the water that fills it (permeability μ) is a weight at
  the centroid of the flooded volume; the envelope keeps its volume (added-weight method). A box
  compartment is the buoyant hull cut by the box (as marinekit damage); a body compartment is
  that body.
- The result gives the net buoyancy, BG and the rest trim and heel after each event, and whether
  the craft goes up (net buoyancy more than 0) and is not upside down (BG more than 0).

Criteria (UW-75, UW-76)
-----------------------
A criteria set is JSON: ``{"name": ..., "checks": [{"id", "text", "kind", ...}]}``. The kinds:

- ``gb``: the least effective BG (m) under water in all the conditions; ``min`` (m) and, for the
  ABS manned formula, ``abs_people`` (see :func:`abs_gb_min`);
- ``gb_emergency``: the least BG after a drop or a flooded compartment; ``factor`` of the ``gb``
  requirement (ABS 11/31.11: one half); BG must also be more than 0 (no inverted surfacing);
- ``surface_after_drop``: net buoyancy (kg) after the drop weight goes, at least ``min``;
- ``surface_flooded``: with each compartment flooded and the drop weight gone, the net buoyancy
  is at least ``min`` (kg);
- ``gm_surface``: GM (m) on the surface (main tanks empty) at least ``min``;
- ``coaming``: the height (m) of each downflooding point above the water, upright on the surface,
  at least ``min`` (ABS 11/31.7: 2.5 ft = 0.762 m);
- ``roll``: no downflooding point goes under at the heel ``roll_deg`` (the roll that the user
  expects in the design sea state; ABS 11/31.7 gives the sea states, not the angle).

The sets ``abs-submersible`` (ABS 2025, 11/31.7, 11/31.9, 11/31.11) and ``abs-auv`` (19/19,
19/21) are built in. The rule text 19/19 gives no number: the set asks for BG and GM more
than 0 with the maximum payload, and positive buoyancy after the drop weight goes (19/21).

Units: kg, m, N in results (t in the loading file).
"""

from __future__ import annotations

import copy
import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Sequence

import numpy as np

from .allocation import bounded_lp
from .hydro import Mass, Submerged, Volume, submerged
from .water import G

KINDS = ("main", "trim", "compensating", "other")
#: Kinds that the equilibrium polygon uses.
VARIABLE = ("trim", "compensating")
#: A fill this close to 0 or 1 has no free surface.
FULL = 1e-6
#: ABS 11/31.9 (2025): the least BG (m), and the default inputs of the formula.
ABS_GB_MIN = 0.051
ABS_N = 0.1
ABS_W_PERSON = 79.5
ABS_W_PASSENGER = 72.5
ABS_ALPHA = 25.0
#: ABS 11/31.7: the least hatch coaming height above the water, upright (2.5 ft).
ABS_COAMING = 0.762

SETS: dict[str, dict] = {
    "abs-submersible": {
        "name": "ABS UWVS 2025, submersibles (11/31.7, 11/31.9, 11/31.11)",
        "checks": [
            {"id": "11/31.9", "kind": "gb", "min": ABS_GB_MIN, "abs_people": True,
             "text": "BG under water, all conditions: at least the greater of 51 mm and n·w·N·d/(W·tan α)"},
            {"id": "11/31.11", "kind": "gb_emergency", "factor": 0.5,
             "text": "BG after a drop or flooding: at least one half of 11/31.9, not inverted"},
            {"id": "11/31.5 i)", "kind": "surface_flooded", "min": 0.0,
             "text": "largest floodable volume flooded and the drop weight gone: the craft goes up"},
            {"id": "11/31.7 coaming", "kind": "coaming", "min": ABS_COAMING,
             "text": "hatch coaming top above the water, upright on the surface: at least 2.5 ft (0.762 m)"},
            {"id": "11/31.7 roll", "kind": "roll",
             "text": "no hatch goes under at the roll of the design sea state (give roll_deg)"},
        ],
    },
    "abs-auv": {
        "name": "ABS UWVS 2025, AUV and HAUV (19/19, 19/21)",
        "checks": [
            {"id": "19/19 under water", "kind": "gb", "min": 0.0,
             "text": "stable under water with the maximum payload (BG more than 0; the rule gives no number)"},
            {"id": "19/19 surface", "kind": "gm_surface", "min": 0.0,
             "text": "stable on the surface with the maximum payload (GM more than 0; the rule gives no number)"},
            {"id": "19/21", "kind": "surface_after_drop", "min": 0.0,
             "text": "emergency surfacing system, or inherently positively buoyant"},
        ],
    },
}


# -- tanks -----------------------------------------------------------------------------------------

@dataclass
class TankFill:
    """One tank at one fill (m, m³, kg)."""

    name: str
    kind: str
    capacity: float           # m³
    volume: float             # m³
    density: float            # kg/m³
    centre: list[float]       # m, ship frame (of the water; of the tank when empty)
    full_centre: list[float]  # m, of the full tank
    it: float                 # m⁴, fill plane about its own longitudinal centre line (roll)
    il: float                 # m⁴, fill plane about its own transverse centre line (pitch)

    @property
    def mass(self) -> float:
        return self.density * self.volume

    @property
    def percent(self) -> float:
        return 100.0 * self.volume / self.capacity if self.capacity > 0 else 0.0

    def as_dict(self) -> dict:
        return asdict(self) | {"mass": self.mass, "percent": self.percent}


def kind_of(tank: dict) -> str:
    k = str(tank.get("kind") or "other").strip().lower()
    if k not in KINDS:
        raise ValueError(f"tank {tank.get('name')}: kind {k!r}; the kinds are {', '.join(KINDS)}")
    return k


def box_fill(name: str, box: dict, fraction: float, density: float, kind: str = "other") -> TankFill:
    """A box tank (ship-frame box in m) at a fill fraction: level fill, exact."""
    (x0, x1), (y0, y1), (z0, z1) = (sorted(map(float, box[k])) for k in ("x", "y", "z"))
    L, B, H = x1 - x0, y1 - y0, z1 - z0
    if min(L, B, H) <= 0:
        raise ValueError(f"tank {name}: the box has no volume")
    f = min(max(float(fraction), 0.0), 1.0)
    cap = L * B * H
    full = [(x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2]
    h = f * H
    centre = [full[0], full[1], z0 + h / 2] if f > 0 else full
    free = FULL < f < 1 - FULL
    return TankFill(name, kind, cap, f * cap, density, centre, full,
                    L * B ** 3 / 12 if free else 0.0, B * L ** 3 / 12 if free else 0.0)


def fraction_of(how, capacity: float) -> float:
    """A fill (percent, or ``{"volume": m³}``) as a fraction of the capacity (m³)."""
    if isinstance(how, dict):
        v = float(how["volume"])
        f = v / capacity
    else:
        f = float(how) / 100.0
    if not -1e-9 <= f <= 1 + 1e-9:
        raise ValueError(f"fill {how} is outside 0 to {capacity:.4g} m³")
    return min(max(f, 0.0), 1.0)


# -- the state of a condition ---------------------------------------------------------------------

@dataclass
class State:
    """The submerged state of a condition with its tank fills (UW-70)."""

    name: str
    sub: Submerged
    fills: list[TankFill]
    fsm_t: float              # kg·m, Σ ρ·i_t
    fsm_l: float              # kg·m, Σ ρ·i_l
    gb_roll: float            # m, BG − fsm_t / m
    gb_pitch: float           # m, BG − fsm_l / m

    def as_dict(self) -> dict:
        d = self.sub.as_dict()
        d.pop("curve", None)
        return {"name": self.name, **d, "tanks": [f.as_dict() for f in self.fills], "fsm_t": self.fsm_t,
                "fsm_l": self.fsm_l, "gb_roll": self.gb_roll, "gb_pitch": self.gb_pitch}


def state(name: str, volumes: Sequence[Volume], masses: Sequence[Mass], fills: Sequence[TankFill],
          density: float, band: tuple[float, float] = (-math.inf, math.inf)) -> State:
    """The submerged state with the water in the tanks as masses."""
    extra = [Mass(f.name, "tank", f.mass, f.centre) for f in fills if f.mass > 0]
    s = submerged(volumes, masses, density, band=band, extra=extra)
    s.warnings = [w for w in s.warnings if "outside the band" not in w]
    fsm_t = sum(f.density * f.it for f in fills)
    fsm_l = sum(f.density * f.il for f in fills)
    return State(name, s, list(fills), fsm_t, fsm_l, s.bg - fsm_t / s.mass, s.bg - fsm_l / s.mass)


# -- equilibrium polygon (UW-71) -------------------------------------------------------------------

@dataclass
class Polygon:
    """The equilibrium polygon: ballast (kg) against moment (kg·m about x_ref)."""

    x_ref: float
    tanks: list[dict]          # name, kind, capacity_kg, x
    corners: list[list[float]] # [ballast kg, moment kg·m], counter-clockwise
    points: list[dict]         # each condition: name, ballast, moment, inside, fills, margin

    def as_dict(self) -> dict:
        return asdict(self)


def zonotope(gens: Sequence[Sequence[float]]) -> list[list[float]]:
    """The corners (counter-clockwise) of the sum of the segments 0..gᵢ (2-D)."""
    gs = [np.asarray(g, float) for g in gens if np.hypot(*g) > 0]
    if not gs:
        return [[0.0, 0.0]]
    # Each generator with its direction in the upper half-plane, so that the walk is convex.
    base = sum((g for g in gs if (g[1] < 0 or (g[1] == 0 and g[0] < 0))), np.zeros(2))
    up = [g if not (g[1] < 0 or (g[1] == 0 and g[0] < 0)) else -g for g in gs]
    up.sort(key=lambda g: math.atan2(g[1], g[0]))
    corners = [base.copy()]
    p = base.copy()
    for g in up:
        p = p + g
        corners.append(p.copy())
    for g in up:
        p = p - g
        corners.append(p.copy())
    corners.pop()
    # Merge corners that lie on one line (parallel generators).
    out: list[np.ndarray] = []
    for c in corners:
        if out and np.allclose(c, out[-1], rtol=0, atol=1e-12 * (1 + np.abs(c).max())):
            continue
        out.append(c)
    keep = []
    n = len(out)
    for i in range(n):
        a, b, c = out[i - 1], out[i], out[(i + 1) % n]
        cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        if n <= 2 or abs(cross) > 1e-12 * (1 + np.abs(out).max()) ** 2:
            keep.append(b)
    if len(keep) < 2:       # all the generators are parallel: a segment
        d = up[0]
        keep = [min(out, key=lambda c: c @ d), max(out, key=lambda c: c @ d)]
    return [[float(c[0]), float(c[1])] for c in keep]


def balance(tanks: Sequence[dict], ballast: float, moment: float, x_ref: float) -> list[float] | None:
    """The fill fractions of the tanks (capacity_kg, x) that give the ballast (kg) and moment
    (kg·m about x_ref) with the least water, or None if the tanks cannot."""
    if not tanks:
        return None
    cap = np.array([t["capacity_kg"] for t in tanks])
    arm = np.array([t["x"] - x_ref for t in tanks])
    scale_m = max(1.0, float(np.abs(arm).max()))
    a = np.vstack([cap, cap * arm / scale_m])
    u = bounded_lp(-cap, a, [ballast, moment / scale_m], np.zeros(len(tanks)), np.ones(len(tanks)))
    return None if u is None else [float(v) for v in u]


def margin(corners: Sequence[Sequence[float]], p: Sequence[float], scale: Sequence[float]) -> float:
    """The signed distance of p into a convex counter-clockwise polygon, with each axis divided
    by its scale (more than 0: inside)."""
    sx, sy = scale
    q = np.array([p[0] / sx, p[1] / sy])
    pts = [np.array([c[0] / sx, c[1] / sy]) for c in corners]
    if len(pts) < 3:
        return -math.inf
    d = math.inf
    for i in range(len(pts)):
        a, b = pts[i], pts[(i + 1) % len(pts)]
        e = b - a
        n = np.array([-e[1], e[0]]) / np.linalg.norm(e)
        d = min(d, float((q - a) @ n))
    return d


def polygon(states: Sequence[State], tanks: Sequence[TankFill], x_ref: float | None = None) -> Polygon:
    """The equilibrium polygon of the trim and compensating tanks, and each condition's point.

    ``states`` must be made with no water in the trim and compensating tanks (the point is what
    those tanks must give). ``tanks``: the trim and compensating tanks (full)."""
    var = [t for t in tanks if t.kind in VARIABLE]
    if x_ref is None:
        xs = [s.sub.centre_of_buoyancy[0] for s in states]
        x_ref = float(np.mean(xs)) if xs else 0.0
    info = [{"name": t.name, "kind": t.kind, "capacity_kg": t.density * t.capacity, "x": t.full_centre[0]} for t in var]
    corners = zonotope([(t["capacity_kg"], t["capacity_kg"] * (t["x"] - x_ref)) for t in info])
    tot = sum(t["capacity_kg"] for t in info) or 1.0
    arm = max([abs(t["x"] - x_ref) for t in info] + [1e-3])
    pts = []
    for s in states:
        sub = s.sub
        rho_v = sub.density * sub.volume
        b = rho_v - sub.mass
        m = rho_v * (sub.centre_of_buoyancy[0] - x_ref) - sub.mass * (sub.centre_of_gravity[0] - x_ref)
        fills = balance(info, b, m, x_ref)
        pts.append({"name": s.name, "ballast": b, "moment": m, "inside": fills is not None,
                    "fills": {t["name"]: 100 * f for t, f in zip(info, fills)} if fills else None,
                    "margin": margin(corners, (b, m), (tot, tot * arm))})
    return Polygon(x_ref, info, corners, pts)


# -- criteria (UW-75, UW-76) ----------------------------------------------------------------------

def abs_gb_min(people: int, cabin_length: float, weight: float, passenger: bool = False,
               alpha_deg: float = ABS_ALPHA, n: float = ABS_N) -> float:
    """ABS 2025 11/31.9: the least BG (m), the greater of 51 mm and n·w·N·d / (W·tan α).
    cabin_length d in m, weight W in kg (the loaded craft, no soft ballast)."""
    w = ABS_W_PASSENGER if passenger else ABS_W_PERSON
    if people <= 0:
        return ABS_GB_MIN
    return max(ABS_GB_MIN, n * w * people * cabin_length / (weight * math.tan(math.radians(alpha_deg))))


def load_set(spec: str | Path | dict) -> dict:
    """A criteria set: a built-in name, a JSON file, or a dict."""
    if isinstance(spec, dict):
        data = spec
    elif str(spec) in SETS:
        data = SETS[str(spec)]
    else:
        data = json.loads(Path(spec).read_text())
    if not isinstance(data.get("checks"), list) or not data["checks"]:
        raise ValueError("a criteria set needs a list of checks")
    kinds = ("gb", "gb_emergency", "surface_after_drop", "surface_flooded", "gm_surface", "coaming", "roll")
    for c in data["checks"]:
        if c.get("kind") not in kinds:
            raise ValueError(f"check {c.get('id')}: kind {c.get('kind')!r}; the kinds are {', '.join(kinds)}")
    return copy.deepcopy(data)


def assess(spec: str | Path | dict, results: dict, people: int = 0, cabin_length: float = 0.0,
           passenger: bool = False, alpha_deg: float = ABS_ALPHA, roll_deg: float | None = None) -> dict:
    """Check the results (the keys ``states``, ``emergency``, ``surface``; any can be missing)
    against a criteria set. A check with no data is ``n/a``."""
    data = load_set(spec)
    states = results.get("states") or []
    emerg = results.get("emergency") or {}
    surface = results.get("surface") or {}
    rows = []
    gb_req = None
    for c in data["checks"]:
        kind, row = c["kind"], {"id": c.get("id", c["kind"]), "text": c.get("text", ""), "kind": c["kind"]}
        value = req = None
        ok = None
        if kind == "gb" and states:
            worst = min(states, key=lambda s: min(s["gb_roll"], s["gb_pitch"]))
            value = min(worst["gb_roll"], worst["gb_pitch"])
            req = float(c.get("min", 0.0))
            if c.get("abs_people") and people:
                req = max(req, abs_gb_min(people, cabin_length, worst["mass"], passenger, alpha_deg))
            gb_req = req
            ok = value >= req if req > 0 else value > 0
            row["condition"] = worst["name"]
        elif kind == "gb_emergency" and emerg.get("events"):
            evs = emerg["events"]
            value = min(e["bg"] for e in evs)
            base = gb_req if gb_req is not None else ABS_GB_MIN
            req = float(c.get("factor", 0.5)) * base
            ok = value >= req and value > 0
            row["condition"] = min(evs, key=lambda e: e["bg"])["name"]
        elif kind == "surface_after_drop" and emerg.get("drop"):
            value = emerg["drop"]["net_kg"]
            req = float(c.get("min", 0.0))
            ok = value > req if req == 0 else value >= req
        elif kind == "surface_flooded" and emerg.get("flooded"):
            fl = [e["after_drop"] for e in emerg["flooded"]]
            w = min(fl, key=lambda e: e["net_kg"])
            value, req = w["net_kg"], float(c.get("min", 0.0))
            ok = value > req if req == 0 else value >= req
            row["condition"] = w["name"]
        elif kind == "gm_surface" and surface.get("gm") is not None:
            value, req = surface["gm"], float(c.get("min", 0.0))
            ok = value > req if req == 0 else value >= req
        elif kind == "coaming" and surface.get("heights"):
            name, value = min(surface["heights"].items(), key=lambda kv: kv[1])
            req = float(c.get("min", ABS_COAMING))
            ok = value >= req
            row["condition"] = name
        elif kind == "roll" and surface.get("flooding") is not None:
            roll = c.get("roll_deg", roll_deg)
            if roll is not None:
                angles = [a for a in surface["flooding"].values() if a is not None]
                value = min(angles) if angles else None
                req = float(roll)
                ok = value is None or value > req
                row["note"] = "no point goes under" if value is None else ""
        row.update(value=value, required=req, result="n/a" if ok is None else ("pass" if ok else "FAIL"))
        rows.append(row)
    done = [r for r in rows if r["result"] != "n/a"]
    return {"name": data.get("name", ""), "checks": rows, "ok": bool(done) and all(r["result"] == "pass" for r in done)}


# -- emergency (UW-73, UW-74) ---------------------------------------------------------------------

def event(name: str, volumes: Sequence[Volume], masses: Sequence[Mass], density: float) -> dict:
    s = submerged(volumes, masses, density, band=(-math.inf, math.inf))
    out = {"name": name, "net": s.net, "net_kg": s.net_kg, "net_pct": s.net_pct, "bg": s.bg,
           "heel": s.heel, "trim": s.trim, "goes_up": s.net > 0, "upright": s.stable}
    return out


def emergency(volumes: Sequence[Volume], masses: Sequence[Mass], density: float, drop: Sequence[str],
              flooded: Sequence[tuple[str, float, Sequence[float]]] = ()) -> dict:
    """Drop weight and flooded compartments, under water.

    ``masses`` include the tank water; ``drop``: the names of the drop-weight bodies (their
    volume and mass go). ``flooded``: (name, flooded volume m³, centroid m) for each compartment."""
    dropped_v = [v for v in volumes if v.name not in drop]
    dropped_m = [m for m in masses if m.name not in drop]
    base = event("intact", volumes, masses, density)
    out: dict = {"intact": base, "drop": None, "flooded": [], "events": []}
    if drop:
        out["drop"] = event("drop weight released", dropped_v, dropped_m, density)
        out["drop"]["released_kg"] = sum(m.mass for m in masses if m.name in drop)
        out["events"].append(out["drop"])
    for name, vol, c in flooded:
        water = Mass(f"water in {name}", "flooding", density * vol, c)
        e = event(f"{name} flooded", volumes, list(masses) + [water], density)
        e["water_kg"] = density * vol
        e["after_drop"] = event(f"{name} flooded, drop weight released", dropped_v, dropped_m + [water], density)
        out["flooded"].append(e)
        out["events"] += [e, e["after_drop"]] if drop else [e]
    return out


# -- with a design ---------------------------------------------------------------------------------
# The functions below read SolidCraft (marinekit Cad). ``design`` is a subshape.assembly.Design.

def body_fill(cad, frame, name: str, body: str, how, density: float, kind: str = "other") -> TankFill:
    """A body tank at a fill (percent or ``{"volume": m³}``): level fill, upright, by cuts."""
    from marinekit.hydrostatics import CUT_TOL, Hull, _area_moments, _faces_on_plane, _ship_z_range, _split_at
    from marinekit.loading import Tank, _TankBody
    from marinekit.units import MM, MM3, MM4

    hull = Hull(bodies=[body], frame=frame)
    with cad.scratch() as s:
        tb = _TankBody(cad, hull, Tank(name, density / 1000.0, body=body), s)
        cap = tb.capacity * MM3
        f = fraction_of(how, cap)
        _, c_full, _ = tb.at_height(tb.z1, moments=False)
        full = (np.asarray(c_full) * MM).tolist()
        if f <= FULL or f >= 1 - FULL:
            st = TankFill(name, kind, cap, cap if f >= 1 - FULL else 0.0, density, full, full, 0.0, 0.0)
        else:
            z = tb.height_for(f * tb.capacity)
            # as marinekit _TankBody.at_height, with both second moments of the fill plane
            cad.call("edit.restore_checkpoint", checkpoint=tb.checkpoint, keep=True)
            origin = frame.to_model([0.0, 0.0, z])
            below = []
            for b in tb.bodies:
                lo, hi = _ship_z_range(frame, cad.measure([b])[b])
                if hi <= z:
                    below.append(b)
                elif lo < z:
                    below += _split_at(cad, frame, b, origin, frame.upv, [])
            m = cad.measure(below)
            sub = [b for b in m.values() if _ship_z_range(frame, b)[1] <= z + CUT_TOL and b.volume > 0]
            v = sum(b.volume for b in sub)
            c = frame.to_ship(sum(b.volume * b.center for b in sub) / v)
            faces = [(b.name, fc) for b in sub for fc in _faces_on_plane(cad, frame, b.name, 2, z, frame.upv, CUT_TOL)]
            it = il = 0.0
            if faces:
                mom, cen, _ = _area_moments(cad, frame, faces, s, 10.0)
                area = sum(fc.area for _, fc in faces)
                cx = sum(fc.area * cc[0] for (_, fc), cc in zip(faces, cen)) / area
                cy = sum(fc.area * cc[1] for (_, fc), cc in zip(faces, cen)) / area
                it = sum(m_[1, 1] + fc.area * (cc[1] - cy) ** 2 for (_, fc), m_, cc in zip(faces, mom, cen)) * MM4
                il = sum(m_[0, 0] + fc.area * (cc[0] - cx) ** 2 for (_, fc), m_, cc in zip(faces, mom, cen)) * MM4
            st = TankFill(name, kind, cap, v * MM3, density, (np.asarray(c) * MM).tolist(), full, it, il)
        cad.call("edit.restore_checkpoint", checkpoint=tb.checkpoint, forget=True)
    return st


def tank_fill(cad, design, tank: dict, how, density: float) -> TankFill:
    """A tank of the loading data at a fill. ``density``: the water (kg/m³), unless the tank
    gives one (t/m³, as marinekit)."""
    rho = float(tank["density"]) * 1000.0 if tank.get("density") is not None else density
    kind = kind_of(tank)
    if (tank.get("body") is None) == (tank.get("box") is None):
        raise ValueError(f"tank {tank.get('name')}: give a body or a box, not both")
    if tank.get("box") is not None:
        bx = tank["box"]
        if any(k not in bx for k in ("x", "y", "z")):
            raise ValueError(f"tank {tank['name']}: a Subshape box tank needs x, y and z")
        L, B, H = (abs(float(bx[k][1]) - float(bx[k][0])) for k in ("x", "y", "z"))
        return box_fill(tank["name"], bx, fraction_of(how, L * B * H), rho, kind)
    return body_fill(cad, design.frame, tank["name"], tank["body"], how, rho, kind)


def items_of(data: dict, cond: dict) -> list[Mass]:
    """The items of a condition, as masses (kg). Items are masses that are not in the design."""
    by_name = {i["name"]: i for i in data.get("items", [])}
    out = []
    for n in cond.get("items", []):
        if n not in by_name:
            raise KeyError(f"condition {cond['name']}: no item {n!r}")
        it = by_name[n]
        if it.get("body") is not None or any(it.get(k) is None for k in ("mass", "lcg", "tcg", "vcg")):
            raise ValueError(f"item {n}: give mass, lcg, tcg and vcg (a body of the design is already counted)")
        out.append(Mass(n, "item", float(it["mass"]) * 1000.0, [float(it["lcg"]), float(it["tcg"]), float(it["vcg"])]))
    return out


def condition(data: dict, name: str) -> dict:
    for c in data.get("conditions", []):
        if c["name"] == name:
            return c
    raise KeyError(f"no condition {name!r}; there are {[c['name'] for c in data.get('conditions', [])]}")


def fills_of(cad, design, data: dict, cond: dict, density: float, main: float | None = 100.0,
             variable: bool = True) -> list[TankFill]:
    """The tank fills of a condition. ``main``: the fill (percent) of the main tanks when the
    condition gives none (None: empty). ``variable`` False: the trim and compensating tanks are
    left empty (for the polygon)."""
    fills = cond.get("fills", {})
    out = []
    for t in data.get("tanks", []):
        k = kind_of(t)
        if k in VARIABLE and not variable:
            continue
        if t["name"] in fills:
            how = fills[t["name"]]
        elif k == "main" and main is not None:
            how = main
        else:
            continue
        out.append(tank_fill(cad, design, t, how, density))
    return out


def condition_state(cad, design, data: dict, name: str, density: float, variable: bool = True) -> State:
    cond = condition(data, name)
    masses = list(design.masses) + items_of(data, cond)
    return state(name, design.volumes, masses, fills_of(cad, design, data, cond, density, variable=variable), density)


def equilibrium_polygon(cad, design, data: dict, density: float, conditions: Sequence[str] | None = None,
                        x_ref: float | None = None) -> dict:
    """UW-70, UW-71: the state of each condition and the equilibrium polygon."""
    names = list(conditions) if conditions else [c["name"] for c in data.get("conditions", [])]
    if not names:
        raise ValueError("the loading data has no conditions")
    states = [condition_state(cad, design, data, n, density) for n in names]
    empty = [condition_state(cad, design, data, n, density, variable=False) for n in names]
    full = [tank_fill(cad, design, t, 100.0, density) for t in data.get("tanks", []) if kind_of(t) in VARIABLE]
    poly = polygon(empty, full, x_ref)
    warnings = []
    if not full:
        warnings.append("no trim or compensating tanks: the polygon is a point")
    for p in poly.points:
        if not p["inside"]:
            warnings.append(f"{p['name']}: the trim and compensating tanks cannot balance this condition")
    return {"states": [s.as_dict() for s in states], "polygon": poly.as_dict(), "warnings": warnings}


def _hull(design, density: float):
    from marinekit.hydrostatics import Hull

    bodies = [v.name for v in design.volumes if v.volume > 0]
    openings = [v.name for v in design.volumes if v.volume < 0]
    return Hull(bodies=bodies, frame=design.frame, density=density / 1000.0, openings=openings)


def _centre(masses: Sequence[Mass]) -> tuple[float, np.ndarray]:
    m = sum(x.mass for x in masses)
    return m, sum(x.mass * np.asarray(x.centre, float) for x in masses) / m


def surface(cad, design, data: dict, name: str, density: float, main: float = 0.0,
            roll_deg: float | None = None) -> dict:
    """On the surface with the main tanks at ``main`` percent: floating position, GM with the
    free surface, and the height of each downflooding point (UW-72, UW-75)."""
    from marinekit.damage import _height
    from marinekit.stability import equilibrium, gz_curve

    cond = condition(data, name)
    fills = fills_of(cad, design, data, cond, density, main=main)
    own = list(design.masses) + items_of(data, cond)
    masses = own + [Mass(f.name, "tank", f.mass, f.centre) for f in fills if f.mass > 0]
    m, g = _centre(masses)
    vol = sum(v.volume for v in design.volumes)
    fsm_t = sum(f.density * f.it for f in fills)
    out: dict = {"name": name, "main_pct": main, "mass": m, "centre_of_gravity": g.tolist(),
                 "submerged": m >= density * vol, "fsm_t": fsm_t}
    if out["submerged"]:
        st = state(name, design.volumes, own, fills, density)
        out.update(gm=st.gb_roll, gm_solid=st.sub.bg)
        return out
    hull = _hull(design, density)
    x_ref = (design.extents["x"][0] + design.extents["x"][1]) / 2.0
    fl = equilibrium(cad, hull, m / 1000.0, float(g[0]), float(g[1]), float(g[2]), x_ref=x_ref * 1000.0)
    out.update(draft=fl.draft, heel=fl.heel, trim_angle=fl.trim_angle, gm_solid=fl.gmt, gm=fl.gmt - fsm_t / m,
               x_ref=x_ref)
    pts = {k: list(map(float, v)) for k, v in (data.get("downflooding") or {}).items()}
    if pts:
        out["heights"] = {k: _height(fl, x_ref, p) for k, p in pts.items()}
        if roll_deg is not None:
            heels = sorted({0.0, float(roll_deg), *(float(a) for a in np.arange(5.0, roll_deg, 5.0))})
            curve = gz_curve(cad, hull, m / 1000.0, float(g[0]), float(g[1]), float(g[2]) + fsm_t / m, heels=heels,
                             points=pts, x_ref=x_ref * 1000.0)
            out["flooding"] = {k: (a if a is not None and a <= roll_deg + 1e-9 else None) for k, a in curve.flooding.items()}
            out["roll_deg"] = roll_deg
    return out


def diving(cad, design, data: dict, name: str, density: float, steps: int = 10) -> dict:
    """UW-72: GM (on the surface) or effective BG (under water) against the fill of the main
    ballast tanks, from empty to full."""
    if not any(kind_of(t) == "main" for t in data.get("tanks", [])):
        raise ValueError("the loading data has no main ballast tanks (kind main)")
    rows, warnings = [], []
    for i in range(steps + 1):
        pct = 100.0 * i / steps
        try:
            r = surface(cad, design, data, name, density, main=pct)
            rows.append({"main_pct": pct, "submerged": r["submerged"], "gm": r["gm"], "gm_solid": r["gm_solid"],
                         "fsm_t": r["fsm_t"], "draft": r.get("draft"), "heel": r.get("heel"), "trim_angle": r.get("trim_angle"),
                         "mass": r["mass"]})
        except Exception as e:  # the float solve can fail near the deck: report the step
            rows.append({"main_pct": pct, "error": str(e)})
            warnings.append(f"main tanks {pct:g} %: {e}")
    good = [r for r in rows if "gm" in r]
    least = min(good, key=lambda r: r["gm"]) if good else None
    if least and least["gm"] <= 0:
        warnings.append(f"GM is {least['gm']:.4f} m at {least['main_pct']:g} % main tank fill: not stable")
    return {"name": name, "rows": rows, "least": least, "warnings": warnings}


def flooded_volumes(cad, design, data: dict) -> list[tuple[str, float, list[float]]]:
    """The compartments of the loading data: (name, flooded volume m³ = μ·V, centroid m)."""
    from marinekit.damage import Compartment, flood_weights
    from marinekit.units import MM, MM3

    hull = _hull(design, 1025.0)
    out = []
    for c in data.get("compartments", []):
        comp = Compartment(**{k: v for k, v in c.items() if k in ("name", "permeability", "box", "body", "battery")})
        with cad.scratch():
            w = flood_weights(cad, hull, [comp])
            m = cad.measure(list(w))
            vol, mom = 0.0, np.zeros(3)
            for b, wb in w.items():
                # a compartment body has weight −μ; a piece of the hull 1 − μ in a box, else 1
                lost = (-wb if b == comp.body else 1.0 - wb) * m[b].volume
                if lost:
                    vol += lost
                    mom += lost * design.frame.to_ship(m[b].center)
        if vol <= 0:
            raise ValueError(f"compartment {comp.name}: no flooded volume (is it inside the buoyant hull?)")
        out.append((comp.name, vol * MM3, (mom / vol * MM).tolist()))
    return out


def emergency_design(cad, design, data: dict, name: str, density: float) -> dict:
    """UW-73, UW-74 for a condition (main tanks full): drop weight, and each compartment flooded."""
    cond = condition(data, name)
    fills = fills_of(cad, design, data, cond, density)
    masses = list(design.masses) + items_of(data, cond) + [Mass(f.name, "tank", f.mass, f.centre) for f in fills if f.mass > 0]
    drop = [b.name for b in design.bodies if b.role == "drop-weight"]
    out = emergency(design.volumes, masses, density, drop, flooded_volumes(cad, design, data))
    out["name"] = name
    out["warnings"] = [] if drop else ["no body with role drop-weight"]
    return out
