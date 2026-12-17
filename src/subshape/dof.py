"""The 6-DOF model of a submerged craft in the Fossen form (spec UW-60 to UW-64).

    M ν̇ + C(ν) ν + D(ν) ν + g(η) = τ,   M = M_RB + M_A

Frame of the export: the body frame of Fossen (x forward, y to starboard, z down), with its
origin O at the centre of buoyancy (default) or at the centre of gravity. Subshape's ship frame
(x forward, y to port, z up) turns to it by T = diag(1, −1, −1) (a 180° turn about x).

- M_RB (UW-60), Fossen (2011) eq. 3.44, from the mass and the inertia of the assembly. A material
  body has its exact inertia (SolidCraft, ``component.properties``); a mass item is a point mass.
- M_A (UW-61): the hull (bodies with the role ``envelope``) by the panel method of
  :mod:`subshape.panel`; each fin as a flat plate in strips, ρπc²/4 per unit span (Newman 1977,
  table 4.3), normal to the fin, at the fin's centre. For a prolate spheroid, :func:`spheroid`
  gives Lamb's values (Newman 1977, section 4.15).
- D (UW-62): quadratic damping from the drag of :mod:`subshape.drag`:
  X_u|u| = −R(V)/V² at the reference speed; Y_v|v|, Z_w|w| = −½ρ ΣC_dc·A_p; N_r|r|, M_q|q| =
  −½ρ ΣC_dc ∫|x|³ dA_p (the side and plan projections of the hull panels, and each fin at its x);
  K_p|p| = −½ρ C_dc,fin Σ A_fin r_fin³. No linear damping: the lift terms below give the linear
  forces in u·v and u·w.
- Lift (UW-63), as in Prestero 2001 (section 4): body lift of Hoerner, C_ydβ = 0.003·(l/d) per
  degree (for 6.7 ≤ l/d ≤ 10), at x_cp = 0.65·l aft of the nose; fin lift slope
  C_Lα = [1/(2·0.9·π) + 1/(π·AR_e)]⁻¹ with AR_e = 2·AR (Whicker and Fehlner), at the fins' x.
- g(η) (UW-64): W, B, r_g, r_b.

C(ν) follows from M_RB and M_A (Fossen eq. 3.57 and 6.43), so the file does not keep it.

Units: kg, m, s, N, rad.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from typing import Sequence

import numpy as np

from . import panel
from .drag import DragModel
from .water import G as GRAVITY

T3 = np.diag([1.0, -1.0, -1.0])
T6 = np.diag([1.0, -1.0, -1.0, 1.0, -1.0, -1.0])
#: Hoerner's body lift slope per degree, for 6.7 ≤ l/d ≤ 10 (Prestero 2001, eq. 4.21).
CYDB_PER_DEG = 0.003
#: Oswald efficiency of the fin lift slope (Prestero 2001).
FIN_E = 0.9


def skew(v) -> np.ndarray:
    x, y, z = v
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def spheroid(a: float, b: float, rho: float) -> dict:
    """Lamb's added masses of a prolate spheroid, semi-axes a (on x) > b (Newman 1977)."""
    if not a > b > 0:
        raise ValueError("a prolate spheroid needs a > b > 0")
    e = math.sqrt(1 - b * b / (a * a))
    ln = math.log((1 + e) / (1 - e))
    a0 = 2 * (1 - e * e) / e ** 3 * (0.5 * ln - e)
    b0 = 1 / e ** 2 - (1 - e * e) / (2 * e ** 3) * ln
    k1, k2 = a0 / (2 - a0), b0 / (2 - b0)
    kp = e ** 4 * (b0 - a0) / ((2 - e * e) * (2 * e * e - (2 - e * e) * (b0 - a0)))
    md = rho * 4 / 3 * math.pi * a * b * b
    i_d = md * (a * a + b * b) / 5
    return {"k1": k1, "k2": k2, "k_prime": kp, "surge": k1 * md, "sway": k2 * md, "heave": k2 * md,
            "pitch": kp * i_d, "yaw": kp * i_d}


def fin_lift_slope(aspect_ratio: float) -> float:
    """C_Lα (per rad) of a fin on a hull: effective aspect ratio 2·AR (Prestero 2001)."""
    are = 2 * aspect_ratio
    return 1 / (1 / (2 * FIN_E * math.pi) + 1 / (math.pi * are))


@dataclass
class RigidBody:
    mass: float                      # kg
    cg: list[float]                  # m, ship frame
    inertia: list[list[float]]       # kg·m², about G, ship axes
    notes: list[str] = field(default_factory=list)


def combine(parts: Sequence[tuple[float, Sequence[float], np.ndarray | None]]) -> RigidBody:
    """(mass kg, centre m, inertia kg·m² about its own centre or None) → the whole, about G."""
    m = sum(p[0] for p in parts)
    if m <= 0:
        raise ValueError("the design has no mass")
    cg = sum(p[0] * np.asarray(p[1], dtype=float) for p in parts) / m
    i = np.zeros((3, 3))
    for mass, c, own in parts:
        r = np.asarray(c, dtype=float) - cg
        i += (own if own is not None else 0.0) + mass * (r @ r * np.eye(3) - np.outer(r, r))
    return RigidBody(m, cg.tolist(), i.tolist())


def m_rb(rb: RigidBody, origin: Sequence[float]) -> np.ndarray:
    """M_RB about ``origin`` (ship frame) in the body frame (Fossen eq. 3.44)."""
    rg = T3 @ (np.asarray(rb.cg) - np.asarray(origin))
    ig = T3 @ np.asarray(rb.inertia) @ T3
    s = skew(rg)
    io = ig - rb.mass * s @ s
    out = np.zeros((6, 6))
    out[:3, :3] = rb.mass * np.eye(3)
    out[:3, 3:] = -rb.mass * s
    out[3:, :3] = rb.mass * s
    out[3:, 3:] = io
    return out


def fin_added_mass(drag: DragModel, rho: float, origin: Sequence[float], axis: Sequence[float]) -> np.ndarray:
    """Flat-plate strips: ρπc²/4 per unit span, normal to each fin, at its centre (ship frame)."""
    a = np.zeros((6, 6))
    for f in drag.fins:
        span = f.planform / f.chord
        m = rho * math.pi * f.chord ** 2 / 4 * span
        tot = math.hypot(f.side, f.plan) or 1.0
        u = np.array([0.0, f.side / tot, f.plan / tot])     # side view → normal y; plan view → normal z
        r = np.asarray(f.centre) - np.asarray(origin)
        g = np.concatenate([u, np.cross(r, u)])
        a += m * np.outer(g, g)
    return a


@dataclass
class DofModel:
    origin: str
    origin_ship: list[float]
    mass: float
    volume: float
    weight: float
    buoyancy: float
    r_g: list[float]
    r_b: list[float]
    M_RB: np.ndarray
    M_A: np.ndarray
    D_quadratic: dict
    lift: dict
    coefficients: dict
    hull: dict
    water: dict
    speed: float
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        def mat(a):
            return [[float(v) for v in row] for row in np.asarray(a)]
        return {
            "model": "Fossen 6-DOF: M nu_dot + C(nu) nu + D(nu) nu + g(eta) = tau; M = M_RB + M_A",
            "frame": "body frame: x forward, y starboard, z down",
            "origin": self.origin, "origin_ship_m": self.origin_ship,
            "units": {"mass": "kg", "length": "m", "time": "s", "force": "N", "angle": "rad",
                      "M": "kg, kg*m, kg*m^2", "D_quadratic": "kg/m, kg*m^2/rad^2"},
            "mass": self.mass, "volume": self.volume, "W": self.weight, "B": self.buoyancy,
            "r_g": self.r_g, "r_b": self.r_b, "M_RB": mat(self.M_RB), "M_A": mat(self.M_A),
            "M": mat(self.M_RB + self.M_A), "D_linear": mat(np.zeros((6, 6))),
            "D_quadratic": self.D_quadratic, "lift": self.lift, "coefficients": self.coefficients,
            "hull": self.hull, "water": self.water, "reference_speed": self.speed, "notes": list(self.notes),
        }

    def to_json(self) -> str:
        return json.dumps(self.as_dict(), indent=1)

    def to_yaml(self) -> str:
        return to_yaml(self.as_dict())


def to_yaml(d, indent: int = 0) -> str:
    """A small YAML writer (no dependency) for the export: maps, lists of numbers, scalars."""
    pad = " " * indent
    out = []
    for k, v in d.items():
        if isinstance(v, dict):
            out.append(f"{pad}{k}:")
            out.append(to_yaml(v, indent + 2))
        elif isinstance(v, list) and v and isinstance(v[0], list):
            out.append(f"{pad}{k}:")
            out.extend(f"{pad}  - [{', '.join(_y(x) for x in row)}]" for row in v)
        elif isinstance(v, list):
            out.append(f"{pad}{k}: [{', '.join(_y(x) for x in v)}]")
        else:
            out.append(f"{pad}{k}: {_y(v)}")
    return "\n".join(o for o in out if o)


def _y(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return repr(float(v)) if isinstance(v, float) else str(v)
    if v is None:
        return "null"
    return json.dumps(str(v))


def dof_model(points, triangles, drag: DragModel, rb: RigidBody, volume: float, cb: Sequence[float],
              rho: float, speed: float, nu: float, origin: str = "cb", panels: int = 1500,
              axis_z: float | None = None, cfd: dict | None = None) -> DofModel:
    """The model from the hull mesh (ship frame, m), the drag model, the rigid body, the
    displaced volume and its centre (ship frame), the water and the reference speed (m/s)."""
    notes = []
    if origin not in ("cb", "cg"):
        raise ValueError("origin is cb or cg")
    o = np.asarray(cb if origin == "cb" else rb.cg, dtype=float)
    pts, tris = np.asarray(points, dtype=float), np.asarray(triangles, dtype=int)
    tri, c, n, ar = panel.geometry(pts, tris)
    h = panel.panel_size(float(ar.sum()), panels)
    pts, tris = panel.refine(pts, tris, h, max_panels=4 * panels)
    tri, c, n, ar = panel.geometry(pts, tris)
    a_hull = panel.added_mass(pts, tris, rho, origin=o)
    a_fins = fin_added_mass(drag, rho, o, [0, 0, axis_z or 0])
    ma = T6 @ (a_hull + a_fins) @ T6

    # Quadratic damping from the cross-flow drag of the hull panels and the fins.
    x = c[:, 0] - o[0]
    side = 0.5 * np.abs(n[:, 1]) * ar            # side projection of each panel (both sides: ½)
    plan = 0.5 * np.abs(n[:, 2]) * ar
    k = 0.5 * rho
    xf = np.array([f.centre[0] - o[0] for f in drag.fins]) if drag.fins else np.zeros(0)
    fs = np.array([f.side for f in drag.fins]) if drag.fins else np.zeros(0)
    fp = np.array([f.plan for f in drag.fins]) if drag.fins else np.zeros(0)
    pl = np.array([f.planform for f in drag.fins]) if drag.fins else np.zeros(0)
    ax = axis_z if axis_z is not None else o[2]
    rf = np.array([math.hypot(f.centre[1], f.centre[2] - ax) for f in drag.fins]) if drag.fins else np.zeros(0)
    rv = _drag_total(drag, speed, rho, nu)
    dq = {
        "X_uu": -rv / speed ** 2,
        "Y_vv": -k * (drag.cdc_hull * side.sum() + drag.cdc_fin * fs.sum()),
        "Z_ww": -k * (drag.cdc_hull * plan.sum() + drag.cdc_fin * fp.sum()),
        "K_pp": -k * drag.cdc_fin * float(np.sum(pl * rf ** 3)),
        "M_qq": -k * (drag.cdc_hull * float(np.sum(plan * np.abs(x) ** 3)) + drag.cdc_fin * float(np.sum(fp * np.abs(xf) ** 3))),
        "N_rr": -k * (drag.cdc_hull * float(np.sum(side * np.abs(x) ** 3)) + drag.cdc_fin * float(np.sum(fs * np.abs(xf) ** 3))),
    }

    # Lift: body (Hoerner) and fins.
    l, d = drag.hull.length, drag.hull.diameter
    ld = l / d
    if not 6.7 <= ld <= 10:
        notes.append(f"body lift: l/d {ld:.2f} is outside 6.7 to 10 (Hoerner's slope is for that range)")
    cydb = CYDB_PER_DEG * ld * 180 / math.pi
    x_nose = float(pts[:, 0].max()) - o[0]
    x_cp = x_nose - 0.65 * l
    yl = -k * d * d * cydb
    lift = {"body": {"C_ydbeta": cydb, "x_cp": x_cp, "Y_uv": yl, "Z_uw": yl, "N_uv": x_cp * yl, "M_uw": -x_cp * yl}}
    coeff_fin = {}
    if drag.fins:
        span = float(np.mean([f.planform / f.chord for f in drag.fins]))
        aspect = span ** 2 / float(np.mean(pl))
        cla = fin_lift_slope(aspect)
        a_fs, a_fp = float(fs.sum()), float(fp.sum())
        x_s = float(np.sum(fs * xf) / a_fs) if a_fs > 0 else 0.0
        x_p = float(np.sum(fp * xf) / a_fp) if a_fp > 0 else 0.0
        y_uv = -k * cla * a_fs
        z_uw = -k * cla * a_fp
        coeff_fin = {"C_Lalpha": cla, "aspect_ratio": aspect, "x_side": x_s, "x_plan": x_p,
                     "Y_uv": y_uv, "Y_ur": y_uv * x_s, "N_uv": x_s * y_uv, "N_ur": x_s * x_s * y_uv,
                     "Y_uudr": -y_uv, "N_uudr": -y_uv * x_s,
                     "Z_uw": z_uw, "Z_uq": -x_p * z_uw, "M_uw": -x_p * z_uw, "M_uq": x_p * x_p * z_uw,
                     "Z_uuds": z_uw, "M_uuds": -x_p * z_uw}
    lift["fins"] = coeff_fin

    rg = (T3 @ (np.asarray(rb.cg) - o)).tolist()
    rb_ = (T3 @ (np.asarray(cb) - o)).tolist()
    M = m_rb(rb, o)
    coef = {"X_udot": -ma[0, 0], "Y_vdot": -ma[1, 1], "Z_wdot": -ma[2, 2], "K_pdot": -ma[3, 3],
            "M_qdot": -ma[4, 4], "N_rdot": -ma[5, 5], "Y_rdot": -ma[1, 5], "N_vdot": -ma[5, 1],
            "Z_qdot": -ma[2, 4], "M_wdot": -ma[4, 2], **dq}
    for key in ("Y_uv", "Z_uw", "N_uv", "M_uw"):
        coef[key] = lift["body"][key] + coeff_fin.get(key, 0.0)
    if cfd:
        # UW-52: the CFD derivatives (about B) of the hull and fins together replace the
        # empirical body and fin lift. Moments move to the origin O: M_O = M_B + (r_B − r_O) × F.
        dx = float((T3 @ (np.asarray(cb) - o))[0])
        used = []
        for f_key, m_key, sign in (("Z_uw", "M_uw", -1.0), ("Y_uv", "N_uv", 1.0)):
            if cfd.get(f_key) is not None and cfd.get(m_key) is not None:
                coef[f_key] = float(cfd[f_key])
                coef[m_key] = float(cfd[m_key]) + sign * dx * float(cfd[f_key])
                used += [f_key, m_key]
        lift["cfd"] = {k_: cfd[k_] for k_ in ("Z_uw", "M_uw", "Y_uv", "N_uv", "form_factor") if cfd.get(k_) is not None}
        if used:
            notes.append(f"{', '.join(used)} from the CFD case in place of the empirical lift")
    for key in ("Y_ur", "N_ur", "Z_uq", "M_uq", "Y_uudr", "N_uudr", "Z_uuds", "M_uuds"):
        if key in coeff_fin:
            coef[key] = coeff_fin[key]
    notes.append("C(nu) follows from M_RB and M_A (Fossen 2011, eq. 3.57 and 6.43)")
    return DofModel(origin, o.tolist(), rb.mass, volume, rb.mass * GRAVITY, rho * GRAVITY * volume, rg, rb_, M, ma,
                    dq, lift, {k_: float(v) for k_, v in coef.items()},
                    {"panels": int(len(tris)), "length": l, "diameter": d, "panel_size": h}, {"density": rho, "nu": nu},
                    speed, notes)


def _drag_total(drag: DragModel, speed: float, rho: float, nu: float) -> float:
    """R (N) at ``speed`` with the density and the kinematic viscosity given (as DragModel.at)."""
    from .drag import fin_form_factor, hull_form_factor, ittc57

    q = 0.5 * rho * speed * speed
    cf = ittc57(speed * drag.hull.length / nu)
    if drag.cfd_form_factor:
        r = q * cf * drag.cfd_form_factor * (drag.hull.area + sum(f.area for f in drag.fins))
    else:
        r = q * cf * hull_form_factor(drag.hull.diameter / drag.hull.length) * drag.hull.area
        r += sum(q * ittc57(speed * f.chord / nu) * fin_form_factor(f.tc) * f.area for f in drag.fins)
    r += sum(q * a.cd_area for a in drag.appendages)
    return r * (1 + drag.margin_pct / 100)


# -- from a design (SolidCraft) ---------------------------------------------------------------

def hull_mesh(cad, design, names: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
    """The mesh (ship frame, m) of the hull bodies, at a chord tolerance of 1/100 of the hull
    diameter (the facets set the accuracy; the length of the panels comes from :func:`panel.refine`)."""
    pts, tris = [], []
    for name in names:
        b = next(x for x in design.bodies if x.name == name)
        ext = (np.asarray(b.hi) - np.asarray(b.lo)) * 1e3
        r = cad.call("model.mesh", body=name, tolerance=max(min(ext[1], ext[2]) / 100, 0.05))
        p = np.array([design.frame.to_ship(v) * 1e-3 for v in r["positions"]])
        t = np.asarray(r["triangles"], dtype=int) + sum(len(x) for x in pts)
        pts.append(p)
        tris.append(t)
    return np.concatenate(pts), np.concatenate(tris)


def rigid_body(cad, design) -> RigidBody:
    """Mass, G and inertia of the design. Material bodies: their exact inertia (SolidCraft,
    ``component.properties``); mass items, and bodies with no inertia: points."""
    r = cad.call("component.properties", component=0, descendants=True)
    tensors = {b["name"]: b for b in r.get("bodies", []) if b.get("inertia_g_mm2") is not None}
    parts, points = [], 0
    for m in design.masses:
        own = None
        b = tensors.get(m.name) if m.source.startswith("material") else None
        if b is not None:
            mass_g = float(b["mass_g"])
            t = np.asarray(b["inertia_g_mm2"], dtype=float)
            own = design.frame.tensor_to_ship(t) * 1e-9 * (m.mass / (mass_g * 1e-3) if mass_g > 0 else 1.0)
        else:
            points += 1
        parts.append((m.mass, m.centre, own))
    rb = combine(parts)
    if points:
        rb.notes = [f"{points} masses (mass items, or bodies with no inertia) are point masses in M_RB"]
    return rb


def from_design(cad, design, water, depth: float = 0.0, speed: float = 1.5, origin: str = "cb",
                panels: int = 1500, margin_pct: float = 0.0, cfd: dict | None = None) -> DofModel:
    """``cfd``: the ``derivatives`` of :func:`subshape.cfd.read_results` (UW-52)."""
    from .drag import kinematic_viscosity
    from .hydro import submerged

    drag = DragModel.from_design(design, margin_pct=margin_pct)
    if cfd and cfd.get("form_factor"):
        drag.cfd_form_factor = float(cfd["form_factor"])
    rho = water.density(depth)
    s = submerged(design.volumes, design.masses, rho)
    pts, tris = hull_mesh(cad, design, drag.hull.names)
    rb = rigid_body(cad, design)
    m = dof_model(pts, tris, drag, rb, s.volume, s.centre_of_buoyancy, rho, speed,
                  kinematic_viscosity(water, depth), origin, panels, design.axis_z, cfd)
    m.notes = drag.warnings + design.warnings + rb.notes + m.notes
    return m
