"""Read a SolidCraft assembly for the submerged analyses (spec "Roles", UW-04, UW-10, UW-11).

Roles
-----
A role is the component property ``subshape.role``, else ``shipshape.role``, so one model can be
used in both plugins. A component with no role takes the role of its parent component.

=============  ==========================================  ==================================
Role           Buoyancy                                    Mass
=============  ==========================================  ==================================
solid          its own volume                              from its material
envelope       its own volume                              none (its contents are mass items)
foam           its own volume, less compression at depth   from its material
opening        removes its volume (a flooded space)        none
mass-item      none                                        ``shipshape.mass_kg`` at
                                                           ``shipshape.cg_mm``
thruster       its own volume                              from its material
fin            its own volume                              from its material
drop-weight    its own volume                              from its material
tank           none                                        from the loading condition (S5)
ignore         none                                        none
=============  ==========================================  ==================================

The Shipshape roles map to these: ``weight`` and ``appendage`` → ``solid``; ``windage`` →
``ignore``; the others keep their names.

Under water, a closed body with no role is ``solid``, with a warning. An open body with no role is
not used.

Properties
----------
- ``subshape.foam_bulk_modulus_mpa`` and ``subshape.foam_uptake_pct`` (foam, from the maker's
  data sheet);
- ``subshape.housing_mm3_per_mpa`` (envelope): the loss of volume with pressure (UW-23);
- ``shipshape.mass_kg`` and ``shipshape.cg_mm`` (mass items, as in Shipshape).

The frame: x forward from the aft end of the buoyant bodies, y to port from the model's y = 0,
z up from their lowest point (as Shipshape's "origin from extents"), unless a frame is given.

Units: the design is in mm; results are in m, m³ and kg.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from typing import Sequence

import numpy as np
from marinekit.cad import Body, Cad
from marinekit.frame import AxisMap

from .hydro import Mass, Volume

ROLE_KEYS = ("subshape.role", "shipshape.role")
MASS_KEY = "shipshape.mass_kg"
CG_KEY = "shipshape.cg_mm"
FOAM_K_KEY = "subshape.foam_bulk_modulus_mpa"
FOAM_UPTAKE_KEY = "subshape.foam_uptake_pct"
HOUSING_KEY = "subshape.housing_mm3_per_mpa"
CD_AREA_KEY = "subshape.cd_area_m2"
FIN_TC_KEY = "subshape.fin_tc"
FIN_CHORD_KEY = "subshape.fin_chord_mm"
THRUSTER_KEY = "subshape.thruster"
THRUST_AXIS_KEY = "subshape.thrust_axis"
REVERSE_KEY = "subshape.reverse_pct"
#: The properties of a component that the body keeps (drag, fins, thrusters).
#: Pressure housings (subshape.housing): see subshape.housing.
HOUSING_KEYS = ("subshape.housing", "subshape.wall_mm", "subshape.frame_spacing_mm", "subshape.edge",
                "subshape.material", "subshape.yield_mpa", "subshape.e_gpa", "subshape.nu",
                "subshape.frame_web_mm", "subshape.frame_depth_mm", "subshape.frame_side", "subshape.compartment_mm",
                "subshape.small_diameter_mm", "subshape.flange_mm", "subshape.crown_radius_mm", "subshape.knuckle_radius_mm")
DRAG_KEYS = (CD_AREA_KEY, FIN_TC_KEY, FIN_CHORD_KEY, THRUSTER_KEY, THRUST_AXIS_KEY, REVERSE_KEY) + HOUSING_KEYS

ROLES = ("solid", "envelope", "foam", "opening", "mass-item", "thruster", "fin", "drop-weight", "tank", "ignore")
#: Shipshape roles that have another name here.
FROM_SHIPSHAPE = {"weight": "solid", "appendage": "solid", "windage": "ignore"}
#: Roles whose bodies displace water, and roles whose bodies have the mass of their material.
BUOYANT = ("solid", "envelope", "foam", "thruster", "fin", "drop-weight")
MATERIAL_MASS = ("solid", "foam", "thruster", "fin", "drop-weight")

DEFAULT_MATERIAL = "Default"
_SUFFIX = re.compile(r"^(?P<base>.*) \((?P<path>[^()]+)\)$")


@dataclass
class Part:
    id: int
    name: str
    parent: int | None
    bodies: list[str]
    occurrences: list[dict]
    role: str | None = None
    props: dict = field(default_factory=dict)


@dataclass
class BodyRole:
    name: str
    component: str
    role: str
    closed: bool
    area: float = 0.0                   # m², the measured surface area
    lo: list = field(default_factory=list)   # m, ship frame: the box of the body
    hi: list = field(default_factory=list)
    props: dict = field(default_factory=dict)  # the drag properties of its component (DRAG_KEYS)


@dataclass
class Design:
    """The design as Subshape reads it."""

    frame: AxisMap
    bodies: list[BodyRole]
    volumes: list[Volume]
    masses: list[Mass]
    extents: dict                       # m, ship frame: x, y, z min and max of the buoyant bodies
    warnings: list[str]

    @property
    def axis_z(self) -> float:
        """The height (m) of the middle of the buoyant bodies: the hull axis of a body of revolution."""
        return (self.extents["z"][0] + self.extents["z"][1]) / 2.0

    def as_dict(self) -> dict:
        return {"frame": self.frame.to_json(), "bodies": [asdict(b) for b in self.bodies],
                "volumes": [asdict(v) | {"centre": list(map(float, v.centre))} for v in self.volumes],
                "masses": [asdict(m) | {"centre": list(map(float, m.centre))} for m in self.masses],
                "extents": self.extents, "warnings": list(self.warnings)}


def role(text: str | None, where: str) -> str | None:
    """The Subshape role for a property value (a Shipshape role is mapped)."""
    if text is None or str(text).strip() == "":
        return None
    out = []
    for r in str(text).split(","):
        r = r.strip().lower()
        if not r:
            continue
        r = FROM_SHIPSHAPE.get(r, r)
        if r not in ROLES:
            raise ValueError(f"{where}: unknown role {r}; the roles are {', '.join(ROLES)}")
        out.append(r)
    # A Shipshape list such as "envelope,weight" keeps its first role that matters here.
    return out[0] if out else None


def _number(text, where: str) -> float | None:
    if text is None or str(text).strip() == "":
        return None
    try:
        return float(str(text).strip())
    except ValueError:
        raise ValueError(f"{where}: {text!r} is not a number") from None


def _point(text, where: str) -> list[float] | None:
    if text is None or str(text).strip() == "":
        return None
    try:
        v = [float(t) for t in str(text).split(",")]
    except ValueError:
        v = []
    if len(v) != 3:
        raise ValueError(f"{where}: give x,y,z in mm, not {text!r}")
    return v


def read_parts(cad: Cad, roles: dict[str, str] | None = None) -> dict[int, Part]:
    """The components with their own roles and properties. ``roles`` (component name → role)
    is used in place of the properties."""
    lst = cad.call("component.list", compact=True, bodies=True)
    parts: dict[int, Part] = {}
    for c in lst["components"]:
        bodies = c.get("bodies") or []
        parts[int(c["id"])] = Part(int(c["id"]), str(c["name"]), c.get("parent"),
                                   list(bodies) if isinstance(bodies, list) else [], list(c.get("occurrences") or []))
    for p in parts.values():
        props = cad.call("component.metadata", component=p.id).get("properties") or {}
        p.props = dict(props)
        own = (roles or {}).get(p.name)
        if own is None:
            own = next((props[k] for k in ROLE_KEYS if str(props.get(k) or "").strip()), None)
        p.role = role(own, f"component {p.name}")
    unknown = set(roles or {}) - {p.name for p in parts.values()}
    if unknown:
        raise ValueError(f"no component {', '.join(sorted(unknown))}")
    return parts


def _effective(parts: dict[int, Part], cid: int | None) -> tuple[str | None, int | None]:
    seen = set()
    while cid is not None and cid not in seen:
        seen.add(cid)
        p = parts[cid]
        if p.role:
            return p.role, cid
        cid = p.parent
    return None, None


def _root(parts: dict[int, Part]) -> int:
    return next(p.id for p in parts.values() if p.parent is None)


def _transform(occ: dict) -> np.ndarray:
    t = occ.get("transform")
    return np.eye(4) if not t else np.array(t, dtype=float).T   # column-major in the reply


def _placement(parts: dict[int, Part], cid: int, path: str) -> np.ndarray:
    """The world transform of a placement of a component (its first placement when ``path`` is "")."""
    occs = {o["name"]: o for p in parts.values() for o in p.occurrences}
    m = np.eye(4)
    if path:
        for name in path.split("/"):
            m = m @ _transform(occs[name])
        return m
    chain, root = [], _root(parts)
    while cid != root and parts[cid].occurrences:
        occ = parts[cid].occurrences[0]
        chain.append(occ)
        cid = occ.get("parent", root)
    for occ in reversed(chain):
        m = m @ _transform(occ)
    return m


def extents_frame(measured: dict[str, Body], names: Sequence[str]) -> AxisMap:
    """The frame from the model extents: x from the aft end, y from the model's y = 0, z from the
    lowest point of the named bodies (model +X forward, +Z up)."""
    lo = np.min([measured[n].bbox_min for n in names], axis=0)
    return AxisMap(origin=[float(lo[0]), 0.0, float(lo[2])])


def read(cad: Cad, frame: AxisMap | None = None, roles: dict[str, str] | None = None,
         body_roles: dict[str, str] | None = None) -> Design:
    """Read the design: the buoyant volumes and the masses, in the ship frame (m).
    ``roles``: component name → role; ``body_roles``: body name → role (both in place of the
    properties)."""
    parts = read_parts(cad, roles)
    measured = cad.measure()
    info = {b["name"]: b for b in cad.call("inspect.measure")["bodies"]}
    owner = {b: p.id for p in parts.values() for b in p.bodies}
    occ_comp = {o["name"]: p.id for p in parts.values() for o in p.occurrences}
    root = _root(parts)
    warnings: list[str] = []
    refs: list[tuple[BodyRole, int, str]] = []
    for name, b in measured.items():
        m = _SUFFIX.match(name)
        path = ""
        if m and all(seg in occ_comp for seg in m["path"].split("/")):
            path = m["path"]
            cid = occ_comp[path.split("/")[-1]]
        else:
            cid = owner.get(name, root)
        r, _ = _effective(parts, cid)
        if body_roles and name in body_roles:
            r = role(body_roles[name], f"body {name}")
        if r is None:
            if b.closed:
                r = "solid"
                warnings.append(f"{name}: no role (in {parts[cid].name}); taken as solid")
            else:
                r = "ignore"
                warnings.append(f"{name}: an open body with no role; not used")
        refs.append((BodyRole(name, parts[cid].name, r, b.closed), cid, path))

    buoyant = [br.name for br, _, _ in refs if br.role in BUOYANT and br.closed]
    if frame is None:
        if not buoyant:
            raise ValueError("the design has no closed body with buoyancy (roles solid, envelope, foam ...)")
        frame = extents_frame(measured, buoyant)

    def ship(p_mm) -> list[float]:
        return (frame.to_ship(p_mm) * 1e-3).tolist()

    for br, cid, _ in refs:
        b = measured[br.name]
        corners = np.array([ship([(b.bbox_min, b.bbox_max)[i & 1][0], (b.bbox_min, b.bbox_max)[(i >> 1) & 1][1],
                                  (b.bbox_min, b.bbox_max)[(i >> 2) & 1][2]]) for i in range(8)])
        br.area = b.area * 1e-6
        br.lo, br.hi = corners.min(axis=0).tolist(), corners.max(axis=0).tolist()
        props = parts[_effective(parts, cid)[1] or cid].props
        br.props = {k: props[k] for k in DRAG_KEYS if k in props}

    volumes: list[Volume] = []
    masses: list[Mass] = []
    items: dict[tuple[int, str], list[BodyRole]] = {}
    for br, cid, path in refs:
        b = measured[br.name]
        if br.role == "mass-item":
            _, setter = _effective(parts, cid)
            items.setdefault((setter if setter is not None else cid, path), []).append(br)
            continue
        if br.role in ("ignore", "tank"):
            continue
        if not br.closed:
            warnings.append(f"{br.name}: an open body has no volume; not used")
            continue
        props = parts[_effective(parts, cid)[1] or cid].props
        v = b.volume * 1e-9
        if br.role == "opening":
            volumes.append(Volume(br.name, br.role, -v, ship(b.center)))
            continue
        k = _number(props.get(FOAM_K_KEY), f"{br.component}, {FOAM_K_KEY}") if br.role == "foam" else None
        u = _number(props.get(FOAM_UPTAKE_KEY), f"{br.component}, {FOAM_UPTAKE_KEY}") if br.role == "foam" else None
        c = _number(props.get(HOUSING_KEY), f"{br.component}, {HOUSING_KEY}") if br.role == "envelope" else None
        if br.role == "foam" and k is None:
            warnings.append(f"{br.name}: foam with no {FOAM_K_KEY}; taken as rigid")
        volumes.append(Volume(br.name, br.role, v, ship(b.center),
                              bulk_modulus=k * 1e6 if k else None, uptake_pct=u,
                              compliance=c * 1e-9 / 1e6 if c else None))
        if br.role in MATERIAL_MASS:
            d = info.get(br.name, {})
            material = str(d.get("material") or DEFAULT_MATERIAL)
            mass = float(d.get("mass_g") or 0.0) * 1e-3
            if material == DEFAULT_MATERIAL:
                warnings.append(f"{br.name}: no material (SolidCraft's Default, {d.get('density_g_cm3')} g/cm³)")
            if mass > 0:
                masses.append(Mass(br.name, f"material {material}", mass, ship(b.center)))
            else:
                warnings.append(f"{br.name}: no measured mass")

    for (cid, path), members in items.items():
        p = parts[cid]
        label = p.name + (f" ({path})" if path else "")
        mass = _number(p.props.get(MASS_KEY), f"{p.name}, {MASS_KEY}")
        cg = _point(p.props.get(CG_KEY), f"{p.name}, {CG_KEY}")
        if mass is None:
            warnings.append(f"{label}: mass-item with no {MASS_KEY}; the material mass is used")
            for br in members:
                d = info.get(br.name, {})
                mg = float(d.get("mass_g") or 0.0) * 1e-3
                if mg > 0:
                    masses.append(Mass(br.name, "material", mg, ship(measured[br.name].center)))
            continue
        if cg is not None:
            world = (_placement(parts, cid, path) @ np.array([*cg, 1.0]))[:3]
        else:
            vols = [(measured[br.name].volume, measured[br.name].center) for br in members if measured[br.name].volume > 0]
            if not vols:
                warnings.append(f"{label}: mass-item with no closed body and no {CG_KEY}; not used")
                continue
            tot = sum(w for w, _ in vols)
            world = sum(w * np.asarray(c) for w, c in vols) / tot
        masses.append(Mass(label, "mass-item", mass, ship(world)))
    for p in parts.values():
        if p.role == "mass-item" and not any(k[0] == p.id for k in items):
            mass = _number(p.props.get(MASS_KEY), f"{p.name}, {MASS_KEY}")
            cg = _point(p.props.get(CG_KEY), f"{p.name}, {CG_KEY}")
            if mass is None or cg is None:
                warnings.append(f"{p.name}: mass-item with no body needs {MASS_KEY} and {CG_KEY}; not used")
                continue
            world = (_placement(parts, p.id, "") @ np.array([*cg, 1.0]))[:3]
            masses.append(Mass(p.name, "mass-item", mass, ship(world)))

    if buoyant:
        lo = np.min([frame.to_ship(measured[n].bbox_min) for n in buoyant] +
                    [frame.to_ship(measured[n].bbox_max) for n in buoyant], axis=0) * 1e-3
        hi = np.max([frame.to_ship(measured[n].bbox_min) for n in buoyant] +
                    [frame.to_ship(measured[n].bbox_max) for n in buoyant], axis=0) * 1e-3
        ext = {"x": [float(lo[0]), float(hi[0])], "y": [float(lo[1]), float(hi[1])], "z": [float(lo[2]), float(hi[2])]}
    else:
        ext = {"x": [0.0, 0.0], "y": [0.0, 0.0], "z": [0.0, 0.0]}
    return Design(frame, [br for br, _, _ in refs], volumes, masses, ext, warnings)
