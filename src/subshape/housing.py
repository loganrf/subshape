"""Pressure housing checks (S6, UW-80 to UW-84): classical formulas.

The spec (D-36) takes the rule numbers from ABS 2024, Rules for Building and Classing
Underwater Vehicles, Systems and Hyperbaric Facilities, Section 6. This session cannot read
that text (R-34), so this module gives the classical collapse and yield pressures that the rule
methods are built on, with a user safety factor. The ABS criteria (knock-down factors, safety
factors, the general instability of ring-stiffened cylinders) follow when the rule text is
available. Acrylic windows (UW-83, ASME PVHO-1) are out until Logan has a copy (Q-43).

Housings are envelope bodies with the property ``subshape.housing``:

A body with the role envelope is the outside of a dry space (a closed body), so its wall cannot
be measured: give ``subshape.wall_mm``. A housing drawn as a hollow body (role solid) has its
wall measured.

- ``cylinder``: a tube. The axis is the longest side of its box; the outer radius is from the
  other two sides. The wall is ``subshape.wall_mm``, else measured (UW-84): the volume of an open
  tube V = π L (R² − r²) gives r, and the surface area must agree (else a warning). The bay is
  ``subshape.frame_spacing_mm`` (ring frames), else the length of the tube.
- ``sphere``: a spherical shell; radius from the box, wall from the volume.
- ``plate``: a flat round end cap; radius from the two large sides of its box, thickness from the
  small side. ``subshape.edge`` is ``clamped`` (default) or ``simple``.

Material: ``subshape.material`` names a preset (typical values; check the values of your
supplier) or ``custom`` with ``subshape.yield_mpa``, ``subshape.e_gpa`` and ``subshape.nu``. Each
of those three properties also replaces the value of a preset.

Formulas (p: external gauge pressure; R: mean radius; t: wall; σy: yield; E, ν):

- Cylinder shell yield (hoop stress, thin wall): p_y = σy t / R.
- Cylinder buckling between frames (von Mises, as simplified by Windenburg and Trilling 1934;
  Roark's Formulas for Stress and Strain, table for thin tubes under external pressure):
  p_cr = 2.42 E (t/D)^2.5 / ((1 − ν²)^0.75 (L/D − 0.45 (t/D)^0.5)), D = 2R, L = bay.
- Long tube buckling (Bresse): p_cr = E/(4(1 − ν²)) (t/R)³. The bay result is not taken as
  less than this (the Windenburg-Trilling formula goes below it for very long bays).
- Sphere yield: p_y = 2 σy t / R. Sphere buckling, classical (Zoelly 1915):
  p_cl = 2 E (t/R)² / sqrt(3(1 − ν²)); real spheres buckle at a fraction of it, so the check
  uses p_cl × knock-down (user value, default 0.2; the rule gives its own).
- Flat round plate, uniform pressure (Timoshenko; Roark): the largest stress
  σ = 3 p a² / (4 t²) at a clamped edge, σ = 3 (3 + ν) p a² / (8 t²) at the centre of a simply
  supported plate; p_y is where σ = σy.

The allowable pressure is the least collapse or yield pressure divided by the safety factor
(default 1.5); the allowable depth is where the water pressure is equal to it.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field

#: Typical properties (σy MPa, E GPa, ν). Check the values of your supplier.
MATERIALS = {
    "al6061-t6": (276.0, 68.9, 0.33),
    "al7075-t6": (503.0, 71.7, 0.33),
    "ss316": (205.0, 193.0, 0.30),
    "ti-6al-4v": (880.0, 113.8, 0.342),
    "pom": (65.0, 2.9, 0.35),
}
HOUSING_KEY = "subshape.housing"
WALL_KEY = "subshape.wall_mm"
FRAME_KEY = "subshape.frame_spacing_mm"
EDGE_KEY = "subshape.edge"
MATERIAL_KEY = "subshape.material"
YIELD_KEY = "subshape.yield_mpa"
E_KEY = "subshape.e_gpa"
NU_KEY = "subshape.nu"
KEYS = (HOUSING_KEY, WALL_KEY, FRAME_KEY, EDGE_KEY, MATERIAL_KEY, YIELD_KEY, E_KEY, NU_KEY)
KINDS = ("cylinder", "sphere", "plate")
SAFETY = 1.5
KNOCKDOWN = 0.2
MAX_DEPTH = 6500.0


@dataclass
class Material:
    name: str
    yield_pa: float
    e_pa: float
    nu: float


@dataclass
class Housing:
    name: str
    kind: str
    radius: float                 # m, outer
    wall: float                   # m
    length: float = 0.0           # m (cylinder)
    bay: float = 0.0              # m (cylinder)
    edge: str = "clamped"         # plate
    material: Material | None = None
    measured: list = field(default_factory=list)   # what was measured on the body (UW-84)

    @property
    def mean_radius(self) -> float:
        return self.radius - self.wall / 2


def material(props: dict, name: str) -> Material:
    key = str(props.get(MATERIAL_KEY) or "").strip().lower()
    base = MATERIALS.get(key)
    if key and key != "custom" and base is None:
        raise ValueError(f"{name}: {MATERIAL_KEY} must be one of {', '.join(MATERIALS)} or custom")
    vals = list(base) if base else [None, None, None]
    for i, k in enumerate((YIELD_KEY, E_KEY, NU_KEY)):
        text = str(props.get(k) or "").strip()
        if text:
            try:
                vals[i] = float(text)
            except ValueError:
                raise ValueError(f"{name}: {k} must be a number") from None
    if None in vals:
        raise ValueError(f"{name}: give {MATERIAL_KEY} (a preset) or {YIELD_KEY}, {E_KEY} and {NU_KEY}")
    sy, e, nu = vals
    if not (sy > 0 and e > 0 and 0 <= nu < 0.5):
        raise ValueError(f"{name}: yield and E must be above 0, and ν 0 to 0.5")
    return Material(key or "custom", sy * 1e6, e * 1e9, nu)


def _mm(props: dict, key: str, name: str) -> float | None:
    text = str(props.get(key) or "").strip()
    if not text:
        return None
    try:
        v = float(text) * 1e-3
    except ValueError:
        raise ValueError(f"{name}: {key} must be a number (mm)") from None
    if v <= 0:
        raise ValueError(f"{name}: {key} must be above 0")
    return v


def from_body(name: str, kind: str, lo, hi, volume: float, area: float, props: dict) -> tuple[Housing, list]:
    """A housing from its box (m), volume (m³), area (m²) and properties (UW-84)."""
    warnings = []
    ext = sorted(hi[k] - lo[k] for k in range(3))
    wall = _mm(props, WALL_KEY, name)
    measured = []
    mat = material(props, name)
    if kind == "cylinder":
        length = ext[2]
        r_out = (ext[0] + ext[1]) / 4
        if abs(ext[0] - ext[1]) > 0.02 * ext[1]:
            warnings.append(f"{name}: the two short sides differ ({ext[0]*1e3:.1f}, {ext[1]*1e3:.1f} mm): is it round?")
        if wall is None:
            inner2 = r_out * r_out - volume / (math.pi * length)
            if inner2 <= 0.01 * r_out * r_out:
                raise ValueError(f"{name}: the volume is too large for a tube; give {WALL_KEY}")
            wall = r_out - math.sqrt(inner2)
            measured.append("wall")
            r_in = r_out - wall
            tube_area = 2 * math.pi * length * (r_out + r_in) + 2 * math.pi * (r_out ** 2 - r_in ** 2)
            if abs(tube_area - area) > 0.03 * area:
                warnings.append(f"{name}: the body is not a plain open tube (area {area:.4g} m², tube "
                                f"{tube_area:.4g} m²); the measured wall {wall*1e3:.2f} mm may be wrong: give {WALL_KEY}")
        measured += ["radius", "length"]
        bay = _mm(props, FRAME_KEY, name)
        if bay is None:
            bay = length
            measured.append("bay = length (no frames)")
        h = Housing(name, kind, r_out, wall, length, bay, material=mat, measured=measured)
    elif kind == "sphere":
        r_out = sum(ext) / 6
        if ext[2] - ext[0] > 0.02 * ext[2]:
            warnings.append(f"{name}: the box is not a cube: is it a sphere?")
        if wall is None:
            inner3 = r_out ** 3 - 3 * volume / (4 * math.pi)
            if inner3 <= 0.001 * r_out ** 3:
                raise ValueError(f"{name}: the volume is too large for a shell; give {WALL_KEY}")
            wall = r_out - inner3 ** (1 / 3)
            measured.append("wall")
        measured.append("radius")
        h = Housing(name, kind, r_out, wall, material=mat, measured=measured)
    elif kind == "plate":
        r_out = (ext[1] + ext[2]) / 4
        if wall is None:
            wall = ext[0]
            measured.append("thickness")
        measured.append("radius")
        edge = str(props.get(EDGE_KEY) or "clamped").strip().lower()
        if edge not in ("clamped", "simple"):
            raise ValueError(f"{name}: {EDGE_KEY} must be clamped or simple")
        h = Housing(name, kind, r_out, wall, edge=edge, material=mat, measured=measured)
    else:
        raise ValueError(f"{name}: {HOUSING_KEY} must be one of {', '.join(KINDS)}")
    if not 0 < h.wall < h.radius:
        raise ValueError(f"{name}: the wall must be above 0 and less than the radius")
    if kind != "plate" and h.wall / h.mean_radius > 0.1:
        warnings.append(f"{name}: t/R = {h.wall / h.mean_radius:.3f} is above 0.1: the thin-wall formulas are not exact")
    return h, warnings


# -- checks ---------------------------------------------------------------------------------------

def cylinder_yield(h: Housing) -> float:
    return h.material.yield_pa * h.wall / h.mean_radius


def cylinder_bay_buckling(h: Housing) -> float:
    """Windenburg and Trilling: buckling between frames (Pa)."""
    m = h.material
    d = 2 * h.mean_radius
    td = h.wall / d
    den = (1 - m.nu ** 2) ** 0.75 * (h.bay / d - 0.45 * math.sqrt(td))
    long = long_cylinder_buckling(h)
    if den <= 0:
        return math.inf
    return max(2.42 * m.e_pa * td ** 2.5 / den, long)


def long_cylinder_buckling(h: Housing) -> float:
    """Bresse: a long tube (Pa): E/(4(1 − ν²)) (t/R)³."""
    m = h.material
    return m.e_pa / (4 * (1 - m.nu ** 2)) * (h.wall / h.mean_radius) ** 3


def sphere_yield(h: Housing) -> float:
    return 2 * h.material.yield_pa * h.wall / h.mean_radius


def sphere_buckling(h: Housing) -> float:
    """Zoelly, classical (Pa)."""
    m = h.material
    return 2 * m.e_pa * (h.wall / h.mean_radius) ** 2 / math.sqrt(3 * (1 - m.nu ** 2))


def plate_yield(h: Housing) -> float:
    a, t, m = h.radius, h.wall, h.material
    k = 0.75 if h.edge == "clamped" else 3 * (3 + m.nu) / 8
    return m.yield_pa * t * t / (k * a * a)


def depth_for(water, p: float) -> float | None:
    """m where the gauge pressure is ``p`` (Pa); None if below MAX_DEPTH."""
    if p <= 0:
        return 0.0
    if water.pressure(MAX_DEPTH) < p:
        return None
    lo, hi = 0.0, MAX_DEPTH
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if water.pressure(mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def check(h: Housing, water, depth: float, safety: float = SAFETY, knockdown: float = KNOCKDOWN) -> dict:
    """The collapse and yield pressures, the governing one, the allowable depth, and the margin at
    ``depth``."""
    if safety < 1:
        raise ValueError("the safety factor must be 1 or more")
    modes = []
    if h.kind == "cylinder":
        modes.append(("shell yield (hoop stress)", cylinder_yield(h)))
        modes.append(("buckling between frames (Windenburg-Trilling)", cylinder_bay_buckling(h)))
    elif h.kind == "sphere":
        modes.append(("shell yield", sphere_yield(h)))
        modes.append((f"buckling (Zoelly × {knockdown:g})", sphere_buckling(h) * knockdown))
    else:
        modes.append((f"plate yield ({h.edge} edge)", plate_yield(h)))
    name, p_min = min(modes, key=lambda x: x[1])
    p_allow = p_min / safety
    p = water.pressure(depth)
    return {"name": h.name, "kind": h.kind, "housing": _housing_dict(h),
            "modes": [{"mode": m, "pressure": v, "depth": depth_for(water, v)} for m, v in modes],
            "governing": name, "collapse": p_min, "safety": safety, "allowable": p_allow,
            "allowable_depth": depth_for(water, p_allow), "depth": depth, "pressure": p,
            "margin": p_allow / p - 1 if p > 0 else None, "ok": p <= p_allow}


def _housing_dict(h: Housing) -> dict:
    d = asdict(h)
    d["material"] = asdict(h.material)
    d["mean_radius"] = h.mean_radius
    return d


def from_design(design, water, depth: float, safety: float = SAFETY, knockdown: float = KNOCKDOWN) -> dict:
    """The checks of all housing bodies of a design."""
    vols = {v.name: v.volume for v in design.volumes}
    out, warnings = [], []
    for b in design.bodies:
        kind = str((b.props or {}).get(HOUSING_KEY) or "").strip().lower()
        if not kind:
            continue
        h, w = from_body(b.name, kind, b.lo, b.hi, vols.get(b.name, 0.0), b.area, b.props)
        warnings += w
        out.append(check(h, water, depth, safety, knockdown))
    if not out:
        warnings.append(f"no housing: give a body the property {HOUSING_KEY} (cylinder, sphere or plate)")
    governing = min(out, key=lambda r: r["allowable"]) if out else None
    return {"water": water.as_dict(), "depth": depth, "safety": safety, "knockdown": knockdown, "housings": out,
            "allowable_depth": governing["allowable_depth"] if governing else None,
            "governing": governing["name"] if governing else None,
            "warnings": design.warnings + warnings,
            "basis": "classical formulas; ABS 2024 Section 6 criteria not applied (rule text not read)"}
