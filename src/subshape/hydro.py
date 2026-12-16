"""Submerged hydrostatics (spec UW-10 to UW-15) and the buoyancy budget at depth (UW-20 to UW-23).

The functions here make no SolidCraft calls. :mod:`subshape.assembly` reads the volumes and
masses from the design.

Frame and signs
---------------
Ship frame: x forward from the aft end, y to port, z up (m). Angles are right-handed:

- heel φ, about +x: positive when the starboard side goes down;
- trim θ, about +y: positive when the bow goes down.

Method
------
No cut is needed: each body gives its volume and centroid from the B-rep.

- ∇ = Σ V_i (an ``opening`` counts as a negative volume); B = Σ V_i·c_i / ∇.
- Buoyancy F_B = ρ·g·∇; weight W = g·Σ m_j; G = Σ m_j·c_j / Σ m_j.
- Net buoyancy F_B − W, in N, in kg (F/g) and in percent of the mass.
- r = B − G. At rest, r points up. The heel and trim at rest are
  φ = atan2(r_y, r_z), then θ = atan2(−r_x, √(r_y² + r_z²)).
- Righting moment at an angle α from rest, in roll or in pitch: M = F_B·|r|·sin α.
- If r_z ≤ 0, G is not below B and the craft is not stable submerged: this is a failure.

At depth (UW-20 to UW-23), with gauge pressure p and ρ(p) from :mod:`subshape.water`:

- foam, bulk modulus K: V(p) = V₀·(1 − p/K); water uptake u (percent of V₀ at the rated depth,
  linear in p) adds a mass ρ·V₀·u/100·p/p_rated at the foam's centroid;
- an envelope with a compliance C (m³/Pa): V(p) = V₀ − C·p;
- other bodies are rigid.

Units: m, m³, kg, N, N·m, Pa, degrees in results.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import Sequence

import numpy as np

from .water import G, Water

#: The default band of net buoyancy (percent of the mass): a design target, not a rule.
BAND = (0.0, 2.0)

#: Syntactic foam density (kg/m³) for the foam advice, when the design gives none.
FOAM_DENSITY = 400.0


@dataclass
class Volume:
    """A buoyant volume (m³) and its centroid (m, ship frame)."""

    name: str
    role: str
    volume: float
    centre: Sequence[float]
    bulk_modulus: float | None = None     # Pa (foam)
    uptake_pct: float | None = None       # percent of the volume at the rated depth (foam)
    compliance: float | None = None       # m³/Pa (envelope)

    def at(self, p: float, p_rated: float) -> tuple[float, float]:
        """(volume m³, uptake volume of water m³) at a gauge pressure p (Pa)."""
        v = self.volume
        if self.bulk_modulus:
            v *= 1.0 - p / self.bulk_modulus
        if self.compliance:
            v -= self.compliance * p
        up = 0.0
        if self.uptake_pct and p_rated > 0:
            up = abs(self.volume) * self.uptake_pct / 100.0 * min(p / p_rated, 1.0)
        return v, up


@dataclass
class Mass:
    """A mass (kg) and its centre (m, ship frame)."""

    name: str
    source: str
    mass: float
    centre: Sequence[float]


@dataclass
class Submerged:
    """The submerged state (UW-10 to UW-15)."""

    density: float                  # kg/m³
    volume: float                   # m³, ∇
    centre_of_buoyancy: list[float]
    buoyancy: float                 # N
    mass: float                     # kg
    centre_of_gravity: list[float]
    weight: float                   # N
    net: float                      # N, F_B − W (positive: the craft goes up)
    net_kg: float
    net_pct: float                  # percent of the mass
    band: tuple[float, float]
    in_band: bool
    bg: float                       # m, z_B − z_G (positive: G below B)
    bg_vector: list[float]          # m, B − G
    bg_length: float                # m, |B − G|
    stable: bool
    heel: float                     # deg, at rest
    trim: float                     # deg, at rest
    righting: float                 # N·m per radian near rest (F_B·|BG|)
    advice: dict = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    def moment(self, angle_deg: float) -> float:
        """Righting moment (N·m) at an angle from rest, in roll or in pitch (UW-14)."""
        return self.buoyancy * self.bg_length * math.sin(math.radians(angle_deg))

    def curve(self, step: float = 5.0) -> list[dict]:
        """The righting moment from 0 to 180° (the same in roll and in pitch)."""
        n = int(round(180.0 / step))
        return [{"angle": i * step, "moment": self.moment(i * step)} for i in range(n + 1)]

    def as_dict(self) -> dict:
        d = asdict(self)
        d["curve"] = self.curve()
        return d


def _centre(items: Sequence[tuple[float, Sequence[float]]]) -> tuple[float, np.ndarray]:
    tot = float(sum(w for w, _ in items))
    if tot == 0:
        return 0.0, np.full(3, np.nan)
    c = sum(w * np.asarray(x, dtype=float) for w, x in items) / tot
    return tot, c


def rest_angles(r: Sequence[float]) -> tuple[float, float]:
    """Heel and trim (deg) at rest, from r = B − G in the body frame."""
    rx, ry, rz = map(float, r)
    phi = math.atan2(ry, rz)
    theta = math.atan2(-rx, math.hypot(ry, rz))
    return math.degrees(phi), math.degrees(theta)


def submerged(volumes: Sequence[Volume], masses: Sequence[Mass], density: float,
              band: tuple[float, float] = BAND, extra: Sequence[Mass] = (),
              foam_density: float = FOAM_DENSITY) -> Submerged:
    """The submerged state for a water density (kg/m³). ``extra``: masses that are not part of
    the design (water uptake at depth)."""
    warnings: list[str] = []
    vol, b = _centre([(v.volume, v.centre) for v in volumes])
    if vol <= 0:
        raise ValueError("the design has no buoyant volume: give bodies a role (solid, envelope, foam ...)")
    all_m = list(masses) + list(extra)
    m, g = _centre([(x.mass, x.centre) for x in all_m])
    if m <= 0:
        raise ValueError("the design has no mass: give bodies a material or components a mass-item role")
    fb = density * G * vol
    w = G * m
    net = fb - w
    net_kg = net / G
    pct = 100.0 * net_kg / m
    r = b - g
    stable = bool(r[2] > 0)
    heel, trim = rest_angles(r) if stable else (float("nan"), float("nan"))
    if not stable:
        warnings.append("G is not below B: the craft is not stable submerged (it turns over)")
    in_band = band[0] <= pct <= band[1]
    if not in_band:
        warnings.append(f"net buoyancy {pct:+.2f} % of the mass is outside the band {band[0]:g} to {band[1]:g} %")
    out = Submerged(
        density=density, volume=vol, centre_of_buoyancy=b.tolist(), buoyancy=fb, mass=m,
        centre_of_gravity=g.tolist(), weight=w, net=net, net_kg=net_kg, net_pct=pct, band=tuple(band),
        in_band=in_band, bg=float(r[2]), bg_vector=r.tolist(), bg_length=float(np.linalg.norm(r)),
        stable=stable, heel=heel, trim=trim, righting=fb * float(np.linalg.norm(r)), warnings=warnings)
    out.advice = advice(out, band, foam_density)
    return out


def advice(s: Submerged, band: tuple[float, float] = BAND, foam_density: float = FOAM_DENSITY) -> dict:
    """Trim weight and foam advice (UW-15).

    The target is the middle of the band. ``ballast_kg`` is the mass to add (negative: to take
    out) and ``ballast_at`` the x and y (m) to put it, so that G comes directly below B (zero
    heel and trim). The volume of the ballast itself is not counted. When the mass to add is
    too small to move G, ``moment_x`` and ``moment_y`` (kg·m) give the shift of mass that is
    needed instead. ``foam_volume`` (m³) is the foam of density ``foam_density`` that gives the
    target when the craft is too heavy."""
    target = (band[0] + band[1]) / 2.0
    # Adding mass also moves the target, so solve m_add from: ρ∇ − (m + m_add) = t·(m + m_add).
    add = (s.density * s.volume - s.mass * (1 + target / 100.0)) / (1 + target / 100.0)
    b, g = np.asarray(s.centre_of_buoyancy), np.asarray(s.centre_of_gravity)
    out: dict = {"target_pct": target, "ballast_kg": add,
                 "moment_x": s.mass * float(b[0] - g[0]), "moment_y": s.mass * float(b[1] - g[1])}
    if abs(add) > 1e-6 * s.mass:
        at = (b * (s.mass + add) - g * s.mass) / add
        out["ballast_at"] = [float(at[0]), float(at[1])]
    else:
        out["ballast_at"] = None
    if add < 0 and s.density > foam_density:
        # foam of volume V: buoyancy ρV, mass ρ_f·V, at the target fraction t: ρV − ρ_f V(1 + t) = −add(1 + t)
        t = target / 100.0
        out["foam_volume"] = float(-add * (1 + t) / (s.density - foam_density * (1 + t)))
        out["foam_density"] = foam_density
    else:
        out["foam_volume"] = 0.0
        out["foam_density"] = foam_density
    return out


@dataclass
class DepthRow:
    depth: float          # m
    pressure: float       # Pa (gauge)
    density: float        # kg/m³
    volume: float         # m³
    uptake: float         # kg of water taken up by foam
    net: float            # N
    net_kg: float
    net_pct: float
    heel: float           # deg
    trim: float           # deg
    stable: bool


def depth_budget(volumes: Sequence[Volume], masses: Sequence[Mass], water: Water, depths: Sequence[float],
                 rated_depth: float | None = None) -> list[DepthRow]:
    """Net buoyancy, heel and trim against depth (UW-20 to UW-23). Foam uptake is linear in
    pressure up to the pressure at ``rated_depth`` (default: the deepest depth)."""
    rated = float(rated_depth if rated_depth is not None else max(depths))
    p_rated = water.pressure(rated)
    rows = []
    for h in depths:
        p = water.pressure(h)
        rho = water.density(h)
        vs, extra = [], []
        for v in volumes:
            vol, up = v.at(p, p_rated)
            vs.append(Volume(v.name, v.role, vol, v.centre))
            if up > 0:
                extra.append(Mass(v.name + " (water uptake)", "uptake", rho * up, v.centre))
        s = submerged(vs, masses, rho, extra=extra)
        rows.append(DepthRow(float(h), p, rho, s.volume, sum(e.mass for e in extra), s.net, s.net_kg, s.net_pct,
                             s.heel, s.trim, s.stable))
    return rows
