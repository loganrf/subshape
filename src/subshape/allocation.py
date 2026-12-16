"""Thrust allocation of a multi-thruster craft (UW-44) and tether drag (UW-35).

The thrusters are the bodies with the role ``thruster``. For each one:

- position: the centroid of the body (ship frame);
- axis: the property ``subshape.thrust_axis`` ("x,y,z", model axes, the direction of forward
  thrust), else the longest principal axis of the body (the axis of the least moment of
  inertia), with the sign that points most to +x, +y or +z of the ship. The model warns when it
  takes the axis from the body, because a principal axis has no sign;
- data: the property ``subshape.thruster`` (``t200-16``, ``t200-20`` or ``design``: the thruster
  of the design), else the thruster of the design, else the built-in T200 at 16 V;
- reverse thrust: the property ``subshape.reverse_pct`` (% of the forward thrust), else the
  reverse part of the built-in T200 table (77.6 % at 16 V, 74.9 % at 20 V), else 100 % with a
  warning.

The allocation matrix B (6 × n) is in the Fossen body frame (x forward, y starboard, z down)
about the origin (G or B): column j is [d_j; r_j × d_j], with d_j the axis and r_j the position
from the origin. The force vector is τ = B u, with −R_j ≤ u_j ≤ F_j.

The largest force or moment in each direction is a linear programme: the most τ_k (or −τ_k)
with the other components of τ equal to zero (a pure force or moment). An open-frame ROV is
stable in roll and pitch by its weight and buoyancy (BG), so by default (``dofs=4``) roll and
pitch are free: only surge, sway, heave and yaw other than τ_k must be zero, and each result
gives the whole τ (the roll and pitch moments that the weight and buoyancy must take). With
``dofs=6`` all five other components must be zero. The solver is a
two-phase simplex method (Bland's rule), so the plugin (Rust) gets the same vertex.

The speed in each direction (surge, sway, heave, + and −) is where the largest pure force is
equal to the drag. Thrust drops with the advance speed along the thruster axis, as marinekit
gives it (``Thruster.thrust_at``). Drag: the S2 model (axial drag for surge, cross-flow drag for
sway and heave), or a C_D·A that the user gives for the direction.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field

import numpy as np

from .assembly import REVERSE_KEY, THRUST_AXIS_KEY, THRUSTER_KEY

#: The Fossen body frame from the ship frame (x forward, y port, z up).
T3 = np.diag([1.0, -1.0, -1.0])
DOF = ("X", "Y", "Z", "K", "M", "N")
DIRS = ("surge", "sway", "heave")
#: The reverse thrust of the built-in T200 tables, as a fraction of the forward thrust.
T200_REVERSE = {16: 4.06948 / 5.24504, 20: 5.03563 / 6.72223}
EPS = 1e-9


@dataclass
class Unit:
    """One thruster."""

    name: str
    position: list            # m, ship frame
    axis: list                # unit vector, ship frame: the direction of forward thrust
    forward: float            # N, the most forward thrust at bollard (full power)
    reverse: float            # N, the most reverse thrust at bollard (a positive value)
    source: str               # t200-16, t200-20, design
    axis_from: str = "property"
    thruster: object = field(default=None, repr=False)   # marinekit Thruster (thrust drop with speed)

    def limits(self, va: float = 0.0) -> tuple[float, float]:
        """(reverse, forward) at the advance speed ``va`` along the axis (m/s; negative: the
        water comes from the other side, which drops the reverse thrust)."""
        th = self.thruster
        if th is None:
            return self.reverse, self.forward
        p = th.max_power
        t0 = th.t0(p)
        if t0 <= 0:
            return 0.0, 0.0
        kf = th.thrust_at(max(va, 0.0), p) / t0
        kr = th.thrust_at(max(-va, 0.0), p) / t0
        return self.reverse * kr, self.forward * kf

    def as_dict(self) -> dict:
        d = asdict(self)
        d.pop("thruster")
        return d


def matrix(units, origin) -> np.ndarray:
    """B (6 × n) in the body frame about ``origin`` (ship frame, m)."""
    o = np.asarray(origin, dtype=float)
    cols = []
    for u in units:
        d = T3 @ np.asarray(u.axis, dtype=float)
        r = T3 @ (np.asarray(u.position, dtype=float) - o)
        cols.append(np.concatenate([d, np.cross(r, d)]))
    return np.array(cols).T if cols else np.zeros((6, 0))


# -- linear programme ---------------------------------------------------------------------------

def _pivot(t: np.ndarray, basis: list, r: int, c: int) -> None:
    t[r] /= t[r, c]
    for i in range(t.shape[0]):
        if i != r and t[i, c] != 0.0:
            t[i] -= t[i, c] * t[r]
    basis[r] = c


def _simplex(t: np.ndarray, basis: list, m: int, row: int, allowed: int) -> bool:
    """Maximizes on the tableau ``t``: rows 0..m−1 are the constraints, row ``row`` the reduced
    costs (negative: the column can improve), the last column the right side. Only columns
    below ``allowed`` enter. Bland's rule. False if the objective is unbounded."""
    for _ in range(10000):
        c = next((j for j in range(allowed) if t[row, j] < -EPS), None)
        if c is None:
            return True
        best, r = None, None
        for i in range(m):
            if t[i, c] > EPS:
                q = t[i, -1] / t[i, c]
                if best is None or q < best - EPS or (abs(q - best) <= EPS and basis[i] < basis[r]):
                    best, r = q, i
        if r is None:
            return False
        _pivot(t, basis, r, c)
    raise RuntimeError("simplex: no convergence")


def bounded_lp(c, a_eq, b_eq, lo, hi):
    """max c·u with a_eq u = b_eq and lo ≤ u ≤ hi (two-phase simplex). Returns u, or None if
    no u meets the constraints."""
    c, a_eq, b_eq = np.asarray(c, float), np.asarray(a_eq, float).reshape(-1, len(c)), np.asarray(b_eq, float)
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    n, me = len(c), len(b_eq)
    m = me + n                        # rows: a_eq v = b_eq − a_eq lo; v + s = hi − lo
    nv = 2 * n + me                   # columns: v, s, artificials
    t = np.zeros((m + 2, nv + 1))
    rhs = b_eq - a_eq @ lo
    for i in range(me):
        sg = -1.0 if rhs[i] < 0 else 1.0
        t[i, :n] = sg * a_eq[i]
        t[i, 2 * n + i] = 1.0
        t[i, -1] = sg * rhs[i]
    for j in range(n):
        t[me + j, j] = t[me + j, n + j] = 1.0
        t[me + j, -1] = hi[j] - lo[j]
    basis = [2 * n + i for i in range(me)] + [n + j for j in range(n)]
    t[m, :n] = -c                     # phase 2: max c·v
    for i in range(me):               # phase 1: max −Σ artificials, reduced for the basis
        t[m + 1, :2 * n] -= t[i, :2 * n]
        t[m + 1, -1] -= t[i, -1]
    _simplex(t, basis, m, m + 1, nv)
    scale = max(1.0, float(np.abs(rhs).max()) if me else 1.0)
    if t[m + 1, -1] < -1e-9 * scale:
        return None
    for i in range(m):                # artificials left in the basis (at zero)
        if basis[i] >= 2 * n:
            j = next((j for j in range(2 * n) if abs(t[i, j]) > 1e-9), None)
            if j is None:
                t[i, :] = 0.0         # a redundant row
            else:
                _pivot(t, basis, i, j)
    if not _simplex(t, basis, m, m, 2 * n):
        raise ValueError("the linear programme is unbounded")
    v = np.zeros(nv)
    for i, b in enumerate(basis):
        v[b] = t[i, -1]
    return lo + v[:n]


#: The degrees of freedom left free (roll, pitch) for dofs=4.
FREE_4 = (3, 4)


def free_of(dofs: int) -> tuple:
    if dofs not in (4, 6):
        raise ValueError("dofs must be 4 (roll and pitch free) or 6")
    return FREE_4 if dofs == 4 else ()


def pure_limit(b: np.ndarray, k: int, sign: float, lo, hi, free=()) -> tuple[float, np.ndarray]:
    """The most ``sign`` · τ_k with the other components of τ = B u at zero (except those in
    ``free``); and u."""
    if b.shape[1] == 0:
        return 0.0, np.zeros(0)
    others = [i for i in range(6) if i != k and i not in free]
    u = bounded_lp(sign * b[k], b[others], np.zeros(len(others)), lo, hi)
    if u is None:                     # u = 0 is always feasible when lo ≤ 0 ≤ hi
        return 0.0, np.zeros(b.shape[1])
    val = float(sign * (b[k] @ u))
    return (val if val > 1e-9 else 0.0), u


# -- the craft ----------------------------------------------------------------------------------

@dataclass
class Allocation:
    origin: str
    origin_ship_m: list
    units: list
    matrix: list              # 6 × n, body frame
    limits: list              # {"dof", "sign", "value", "u", "tau"} for X+ X− … N−
    speeds: list              # {"direction", "sign", "speed", "force", "drag"} (surge, sway, heave)
    warnings: list
    dofs: int = 4

    def limit(self, dof: str, sign: int = 1) -> float:
        return next(x["value"] for x in self.limits if x["dof"] == dof and x["sign"] == sign)

    def as_dict(self) -> dict:
        return {"origin": self.origin, "origin_ship_m": self.origin_ship_m, "dofs": self.dofs,
                "units": [u.as_dict() for u in self.units], "matrix": self.matrix, "limits": self.limits,
                "speeds": self.speeds, "warnings": self.warnings}


def limits(units, origin, va_of=None, dofs: int = 6) -> list:
    """The 12 pure limits (X+, X−, … N−). ``va_of(unit) -> m/s`` gives an advance speed."""
    free = free_of(dofs)
    b = matrix(units, origin)
    lims = [u.limits(va_of(u) if va_of else 0.0) for u in units]
    lo = [-r for r, _ in lims]
    hi = [f for _, f in lims]
    out = []
    for k, name in enumerate(DOF):
        for sign in (1, -1):
            val, u = pure_limit(b, k, float(sign), lo, hi, tuple(f for f in free if f != k))
            tau = b @ u if len(u) else np.zeros(6)
            out.append({"dof": name, "sign": sign, "value": val, "u": [float(x) for x in u],
                        "tau": [float(x) if abs(x) > 1e-12 else 0.0 for x in tau]})
    return out


def direction_speed(units, origin, k: int, sign: int, drag_at, v_hi: float = 10.0, dofs: int = 6) -> dict:
    """m/s where the most pure force in direction ``k`` (0 surge, 1 sway, 2 heave; body frame)
    at that speed is equal to ``drag_at(speed)`` (N)."""
    e = np.zeros(3)
    e[k] = sign
    e_ship = T3 @ e

    def force(v: float) -> float:
        b = matrix(units, origin)
        lims = [u.limits(v * float(np.dot(u.axis, e_ship))) for u in units]
        return pure_limit(b, k, float(sign), [-r for r, _ in lims], [f for _, f in lims], free_of(dofs))[0]

    f0 = force(0.0)
    if f0 <= 0:
        return {"direction": DIRS[k], "sign": sign, "speed": 0.0, "force": 0.0, "drag": 0.0}
    lo, hi = 0.0, v_hi
    if force(hi) - drag_at(hi) > 0:
        return {"direction": DIRS[k], "sign": sign, "speed": hi, "force": force(hi), "drag": drag_at(hi),
                "capped": True}
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if force(mid) - drag_at(mid) > 0:
            lo = mid
        else:
            hi = mid
    v = 0.5 * (lo + hi)
    return {"direction": DIRS[k], "sign": sign, "speed": v, "force": force(v), "drag": drag_at(v)}


def _axis_text(text: str, name: str) -> np.ndarray:
    try:
        v = np.array([float(x) for x in str(text).replace(";", ",").split(",")])
    except ValueError:
        raise ValueError(f"{name}: {THRUST_AXIS_KEY} must be x,y,z") from None
    if v.shape != (3,) or np.linalg.norm(v) < 1e-12:
        raise ValueError(f"{name}: {THRUST_AXIS_KEY} must be x,y,z and not zero")
    return v / np.linalg.norm(v)


def principal_axis(t_ship: np.ndarray) -> np.ndarray:
    """The axis of the least moment of inertia, signed to point most to +x, +y or +z."""
    w, v = np.linalg.eigh(np.asarray(t_ship, dtype=float))
    a = v[:, int(np.argmin(w))]
    k = int(np.argmax(np.abs(a)))
    return a if a[k] > 0 else -a


def units_from_design(cad, design, thruster=None, thruster_source: str = "design") -> tuple[list, list]:
    """The thrusters of a design, and warnings. ``thruster``: the marinekit Thruster of the
    design (None: the built-in T200 at 16 V)."""
    from .performance import t200

    warnings = []
    roles = [b for b in design.bodies if b.role == "thruster"]
    if not roles:
        return [], ["no body with the role thruster (entry Sub role)"]
    centres = {v.name: np.asarray(v.centre, dtype=float) for v in design.volumes}
    tensors = None
    units = []
    for b in roles:
        props = b.props or {}
        src = str(props.get(THRUSTER_KEY) or "design").strip().lower()
        if src in ("t200-16", "t200-20"):
            th, volts = t200(int(src[-2:])), int(src[-2:])
        elif src == "design":
            th = thruster if thruster is not None else t200(16)
            volts = None if thruster is not None else 16
            src = thruster_source if thruster is not None else "t200-16"
            if src in ("t200-16", "t200-20"):
                volts = int(src[-2:])
        else:
            raise ValueError(f"{b.name}: {THRUSTER_KEY} must be t200-16, t200-20 or design")
        fwd = th.t0(th.max_power)
        rev_text = str(props.get(REVERSE_KEY) or "").strip()
        if rev_text:
            try:
                rev_pct = float(rev_text)
            except ValueError:
                raise ValueError(f"{b.name}: {REVERSE_KEY} must be a number") from None
            if not 0 <= rev_pct <= 200:
                raise ValueError(f"{b.name}: {REVERSE_KEY} must be 0 to 200")
            rev = fwd * rev_pct / 100.0
        elif volts in T200_REVERSE:
            rev = fwd * T200_REVERSE[volts]
        else:
            rev = fwd
            warnings.append(f"{b.name}: no reverse thrust data; reverse = forward (give {REVERSE_KEY})")
        ax_text = str(props.get(THRUST_AXIS_KEY) or "").strip()
        if ax_text:
            ax = design.frame.rotation.T @ _axis_text(ax_text, b.name)
            ax_from = "property"
        else:
            if tensors is None:
                r = cad.call("component.properties", component=0, descendants=True)
                tensors = {x["name"]: x for x in r.get("bodies", []) if x.get("inertia_g_mm2") is not None}
            x = tensors.get(b.name)
            if x is None:
                raise ValueError(f"{b.name}: no inertia to find the thrust axis; give {THRUST_AXIS_KEY}")
            ax = principal_axis(design.frame.tensor_to_ship(np.asarray(x["inertia_g_mm2"], dtype=float)))
            ax_from = "body"
            warnings.append(f"{b.name}: thrust axis from the body shape, sign assumed "
                            f"({', '.join(f'{c:.3f}' for c in ax)}); give {THRUST_AXIS_KEY} to be sure")
        pos = centres.get(b.name)
        if pos is None:
            pos = (np.asarray(b.lo) + np.asarray(b.hi)) / 2
        units.append(Unit(b.name, [float(c) for c in pos], [float(c) for c in ax], float(fwd), float(rev), src,
                          ax_from, th))
    return units, warnings


def allocate(units, origin_point, origin: str = "cg", drag=None, water=None, depth: float = 0.0,
             cd_area: dict | None = None, warnings=None, dofs: int = 4) -> Allocation:
    """The allocation, the pure limits, and the speeds (with a drag model or C_D·A values)."""
    b = matrix(units, origin_point)
    lims = limits(units, origin_point, dofs=dofs)
    speeds = []
    cd_area = {k: v for k, v in (cd_area or {}).items() if v}
    warnings = list(warnings or [])
    if units and drag is not None and water is not None and len(cd_area) < 3:
        warnings.append("speeds without a C_D·A use the drag model of a streamlined hull (Sub drag); "
                        "for an open frame give C_D·A for each direction")
    if units and (drag is not None or cd_area) and water is not None:
        rho = water.density(depth)
        for k, name in enumerate(DIRS):
            if name in cd_area:
                def drag_at(v, a=cd_area[name]):
                    return 0.5 * rho * a * v * v
            elif drag is None:
                continue
            elif k == 0:
                def drag_at(v):
                    return drag.at(v, water, depth).total if v > 0 else 0.0
            else:
                key = "sway" if k == 1 else "heave"

                def drag_at(v, key=key):
                    return drag.cross_flow(v, water, depth)[key]
            for sign in (1, -1):
                speeds.append(direction_speed(units, origin_point, k, sign, drag_at, dofs=dofs))
    return Allocation(origin, [float(x) for x in origin_point], units, b.tolist(), lims, speeds, warnings, dofs)


def from_design(cad, design, water=None, depth: float = 0.0, origin: str = "cg", thruster=None,
                thruster_source: str = "design", margin_pct: float = 0.0, cd_area: dict | None = None,
                drag_model: bool = True, dofs: int = 4) -> Allocation:
    from .drag import DragModel
    from .hydro import submerged
    from .water import SEAWATER

    water = water or SEAWATER
    units, warnings = units_from_design(cad, design, thruster, thruster_source)
    s = submerged(design.volumes, design.masses, water.density(depth))
    if origin not in ("cg", "cb"):
        raise ValueError("origin must be cg or cb")
    o = s.centre_of_gravity if origin == "cg" else s.centre_of_buoyancy
    drag = None
    if drag_model:
        try:
            drag = DragModel.from_design(design, margin_pct=margin_pct)
            warnings += drag.warnings
        except ValueError as e:
            warnings.append(f"no drag model ({e}): no speeds")
    return allocate(units, o, origin, drag, water, depth, cd_area, design.warnings + warnings, dofs)


# -- tether (UW-35) -----------------------------------------------------------------------------

#: The normal drag coefficient of a round cable (Hoerner, circular cylinder at sub-critical Re).
CN_TETHER = 1.2


@dataclass
class Tether:
    diameter: float           # m
    length: float             # m, in the water
    cn: float = CN_TETHER

    def drag(self, current: float, water, depth: float = 0.0) -> dict:
        """The normal drag (N) on the whole length in a current (m/s) normal to the tether, and
        the load at the craft: half of it for a straight tether held at the top."""
        if self.diameter <= 0 or self.length <= 0:
            raise ValueError("the tether diameter and length must be above 0")
        rho = water.density(depth)
        d = 0.5 * rho * self.cn * self.diameter * self.length * current * abs(current)
        return {"current": current, "drag": d, "load_at_craft": d / 2, "cd_area": self.cn * self.diameter * self.length,
                "density": rho}


def hold_current(alloc: Allocation, tether: Tether, drag, water, depth: float = 0.0, v_hi: float = 5.0) -> dict:
    """The most current (m/s, from ahead) that the craft can hold: the largest pure surge force
    (with thrust drop) equal to the craft drag plus the tether load at the craft."""
    units = alloc.units
    o = alloc.origin_ship_m

    def margin(v):
        lims = [u.limits(v * u.axis[0]) for u in units]
        f, _ = pure_limit(matrix(units, o), 0, 1.0, [-r for r, _ in lims], [x for _, x in lims], free_of(alloc.dofs))
        need = (drag.at(v, water, depth).total if v > 0 else 0.0) + tether.drag(v, water, depth)["load_at_craft"]
        return f - need, f, need

    if margin(0.0)[0] <= 0:
        return {"current": 0.0, "force": 0.0, "need": 0.0}
    lo, hi = 0.0, v_hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if margin(mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    v = 0.5 * (lo + hi)
    _, f, need = margin(v)
    return {"current": v, "force": f, "need": need}
