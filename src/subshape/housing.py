"""Pressure housing checks (S6, UW-80 to UW-84).

Cylinders, cones, spheres and dished heads follow ABS, Rules for Building and Classing Underwater
Vehicles, Systems and Hyperbaric Facilities, 2025, Section 6 (6/9 cylinders, 6/10 cones, 6/11
spheres and heads). Each failure mode gives a limit pressure and the rule's usage factor η; the maximum
allowable working pressure P_all is the least P_a = η · P_limit. The design depth must have a
water pressure not above P_all. Flat end caps are not in Section 6: they use plate formulas with
a user safety factor. Acrylic windows (Section 7, ASME PVHO-1) are not in yet.

Housings are bodies with the property ``subshape.housing``:

- ``cylinder``: a tube; axis along the longest side of its box; outer radius from the other two
  sides. Wall ``subshape.wall_mm``, else measured (UW-84): the volume of an open tube
  V = π L (R_o² − r²) gives r, and the area must agree (else a warning). A body with the role
  envelope is closed (the outside of a dry space), so give its wall.
  Ring frames (flat bars): ``subshape.frame_spacing_mm`` (L_s, centre to centre),
  ``subshape.frame_web_mm`` (t_w), ``subshape.frame_depth_mm`` (h, radial),
  ``subshape.frame_side`` (``internal``, default, or ``external``). No frames: an unstiffened
  cylinder (6/9.7). ``subshape.compartment_mm`` is L_c (6/9.9), default the length of the tube;
  for dome ends add 40 % of the head height.
- ``cone``: a conical shell (a frustum, open at both ends). The two sides of the box that agree
  are the large-end outer diameter; the third side is the axial length. ``subshape.small_diameter_mm``
  is the outer diameter at the small end. Wall from ``subshape.wall_mm``, else from the volume of
  an open frustum shell (wall normal to the surface). Frames and L_c as for a cylinder; the frames
  are at L_s from the small end.
- ``sphere``: a spherical shell; radius from the box; wall from the volume.
- ``hemisphere``, ``ellipsoidal``, ``torispherical``: a dished head. The two sides of the box that
  agree are the outer diameter D_o; the third side is the outer height, flange included.
  ``subshape.flange_mm`` is the straight flange ℓ_h (a hemisphere: default height − radius;
  others: default 0). Wall from the volume (hemisphere, ellipsoid), else ``subshape.wall_mm``
  (always for a torispherical head). A torispherical head needs ``subshape.crown_radius_mm`` (R,
  to the outer surface) and ``subshape.knuckle_radius_mm`` (r).
- ``plate``: a flat round end cap; radius from the two large sides of its box, thickness from the
  small side; ``subshape.edge`` ``clamped`` (default) or ``simple``.

Material: ``subshape.material`` names a preset (typical values; use the minimum specified
values of your material) or ``custom`` with ``subshape.yield_mpa``, ``subshape.e_gpa`` and
``subshape.nu``; each of these replaces the preset value. Section 6 needs the specified minimum
yield. The calculations use the wall with the corrosion allowance removed (6/6): give that wall.

ABS 2025 Section 6, as used here (R mean radius, R_o outer radius, t wall, L = max(L_b, L_s),
L_b = L_s − t_w):

- Shell parameters (6/8.7): M = L/√(Rt), θ = [3(1 − ν²)]^¼ M, Q = θ/2,
  N = (cosh 2Q − cos 2Q)/(sinh 2Q + sin 2Q), G = 2(sinh Q cos Q + cosh Q sin Q)/(sinh 2Q + sin 2Q),
  H = (sinh 2Q − sin 2Q)/(sinh 2Q + sin 2Q).
- Inter-stiffener (6/9.5.1): P_m = 2.42 E (t/2R)^2.5 / ((1 − ν²)^¾ (L/2R − 0.45 (t/2R)^½)),
  P_y = σy (t/R)/(1 − F), F = A(1 − ν/2) G/(A + t_w t + 2NtL/θ), A = A_s (R/R_s)² (external
  frames) or A_s (R/R_s) (internal); P_c = P_m/2, P_y(1 − P_y/(2P_m)) or 5/6 P_y for
  P_m/P_y ≤ 1, ≤ 3, > 3; η = 0.80. Unstiffened (6/9.7): F = 0 and L = L_c.
- Longitudinal stress at the frames (6/9.5.2): P_ℓ = (2σy t/R) [1 + (12/(1 − ν²))^½ γ H]⁻¹,
  γ = A(1 − ν/2)/(A + t_w t + 2NtL/θ); η = 0.67. (The rule prints "+" between the two factors;
  the product is the formula that has the units of a pressure.)
- Overall buckling (6/9.13): P_n = (Et/R) A₁ + E I A₂/(L R³), A₁ = λ⁴/((A₂ + λ²/2)(n² + λ²)²),
  λ = πR/L_c, A₂ = n² − 1, the least for n ≥ 2; η = 0.50. I: frame and an effective shell
  length L_e = min(1.5√(Rt), 0.75 L_s) about their common centroid.
- Frame stress (6/9.15.1(a)): P_t from σy = P_t σy/P_yf + E c δ (n² − 1) P_t/((P_n − P_t) R²),
  P_yf = σy t R_f/(R² (1 − ν/2 − γ)), δ = 0.005 R, c from the neutral axis to the frame tip;
  η = 0.50. Tripping (b): σ_T = E I_z/(A_s R z̄) > σy. Flat bar (c): h/t_w ≤ 0.3 √(E/σy).
  Inertia (d): I ≥ P D_o L_s R_s²/(6 E η), η = 0.50, at the design pressure.
- Spheres and hemispherical heads (6/11.3, 6/11.5): P_ys = 2σy t/R_o,
  P_es = (2/√(3(1 − ν²))) E (t/R_o)²; P_cs/P_ys = 0.7391 [1 + (P_ys/(0.3 P_es))²]^-½ if
  P_es/P_ys > 1, else 0.2124 P_es/P_ys; η = 0.67. Shape: 0.0002 D ≤ t ≤ 0.16 D (6/11.11).
- Ellipsoidal heads (6/11.7): as a sphere with R_e = D_o D_i/(4h), h the inside depth from the
  tangent line. Torispherical heads (6/11.9): as a sphere with R_o = the crown radius. η = 0.67.
  Shape (6/11.11): 0.0002 D ≤ t ≤ 0.80 D (as printed), h ≥ 0.18 D, ℓ_h ≥ 2t; torispherical also
  r ≥ 0.06 D, r ≥ 2t, R ≤ D.
- Cones (6/10), with R_1, R_2 the mean radii at the small and large ends of a bay, R_b their mean,
  α the half-apex angle and t cos α in place of t: P_mo = 2.42 E [t cos α/(R_1 + R_2)]^2.5 /
  ((1 − ν²)^¾ [L/(R_1 + R_2) − 0.45 (t cos α/(R_1 + R_2))^½]), P_yo = σy t cos α/(R_2 (1 − F)),
  P_co as P_c; η = 0.72 (6/10.7.1). Unstiffened (6/10.9): F = 0 and L = the axial length.
  P_ℓo = (2σy t cos α/R_b) [1 + (12/(1 − ν²))^½ γ H]⁻¹, η = 0.67 (6/10.7.2). Shell parameters with
  M = L/√(R_b t cos α); L_e = min(1.5√(R_b t cos α), 0.75 L_s). Each bay from the small end; a mode
  gives its least bay. Overall (6/10.15): P_no = (E t cos α/R_c) A₁ + E I A₂/(L R_H2³),
  λ = π R_c cos α/L_c, R_c the mean of the end radii, η = 0.50. Frames (6/10.17.1): P_to as P_t
  with R_b and P_yfo = σy t cos α R_fo/(R_b² (1 − ν/2 − γ)); tripping and flat bar as for a
  cylinder; inertia I ≥ P (2R_b + t) L R_so²/(6 E η cos α), η = 0.50. Half-apex angle α ≤ 60°
  (6/10.5). Not checked: the cone-to-cylinder transitions (6/10.5, 6/10.9 with 6/9.7) and heavy
  frames (6/10.17.2).

Flat plates (not ABS Section 6; Timoshenko, Roark): σ = 3 p a²/(4t²) at a clamped edge,
3(3 + ν) p a²/(8t²) at the centre of a simply supported plate; P_a = P_yield / safety factor.

The classical values (cylinder hoop yield, Windenburg and Trilling, Zoelly) are kept as
functions for comparison.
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
WEB_KEY = "subshape.frame_web_mm"
DEPTH_KEY = "subshape.frame_depth_mm"
SIDE_KEY = "subshape.frame_side"
LC_KEY = "subshape.compartment_mm"
SMALL_KEY = "subshape.small_diameter_mm"
FLANGE_KEY = "subshape.flange_mm"
CROWN_KEY = "subshape.crown_radius_mm"
KNUCKLE_KEY = "subshape.knuckle_radius_mm"
KEYS = (HOUSING_KEY, WALL_KEY, FRAME_KEY, EDGE_KEY, MATERIAL_KEY, YIELD_KEY, E_KEY, NU_KEY, WEB_KEY, DEPTH_KEY,
        SIDE_KEY, LC_KEY, SMALL_KEY, FLANGE_KEY, CROWN_KEY, KNUCKLE_KEY)
KINDS = ("cylinder", "cone", "sphere", "hemisphere", "ellipsoidal", "torispherical", "plate")
HEADS = ("hemisphere", "ellipsoidal", "torispherical")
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
    frame: dict | None = None     # flat-bar ring frames: spacing, web, depth (m), side
    compartment: float = 0.0      # m, L_c
    measured: list = field(default_factory=list)   # what was measured on the body (UW-84)
    small_radius: float = 0.0     # m, outer radius at the small end (cone)
    height: float = 0.0           # m, outer height of a head, flange included
    flange: float = 0.0           # m, straight flange ℓ_h of a head
    crown: float = 0.0            # m, crown radius to the outer surface (torispherical)
    knuckle: float = 0.0          # m, knuckle radius (torispherical)

    @property
    def mean_radius(self) -> float:
        if self.kind == "cone":
            return self.radius - self.wall / (2 * math.cos(self.alpha))
        return self.radius - self.wall / 2

    @property
    def alpha(self) -> float:
        """Half-apex angle of a cone (rad)."""
        return math.atan2(self.radius - self.small_radius, self.length) if self.kind == "cone" else 0.0

    def cone_mean(self, x: float) -> float:
        """Mean radius of a cone at ``x`` (m) from the small end."""
        ro = self.small_radius + (self.radius - self.small_radius) * x / self.length
        return ro - self.wall / (2 * math.cos(self.alpha))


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


def _frames(props: dict, name: str, length: float, warnings: list, measured: list) -> tuple[float, dict | None, float]:
    """Ring frames of a cylinder or a cone: (bay, frame or None, L_c)."""
    bay = _mm(props, FRAME_KEY, name)
    web, depth = _mm(props, WEB_KEY, name), _mm(props, DEPTH_KEY, name)
    frame = None
    if bay is None:
        bay = length
        measured.append("bay = length (no frames)")
        if web or depth:
            warnings.append(f"{name}: {WEB_KEY} and {DEPTH_KEY} need {FRAME_KEY}: no frames are used")
    elif web and depth:
        side = str(props.get(SIDE_KEY) or "internal").strip().lower()
        if side not in ("internal", "external"):
            raise ValueError(f"{name}: {SIDE_KEY} must be internal or external")
        if web >= bay:
            raise ValueError(f"{name}: the frame web must be less than the frame spacing")
        frame = {"spacing": bay, "web": web, "depth": depth, "side": side}
    else:
        warnings.append(f"{name}: frames need {WEB_KEY} and {DEPTH_KEY}; the frames are taken as heavy supports "
                        f"(L_c = {FRAME_KEY})")
    lc = _mm(props, LC_KEY, name) or (bay if (frame is None and _mm(props, FRAME_KEY, name)) else length)
    return bay, frame, lc


def _round_box(name: str, lo, hi, warnings: list) -> tuple[float, float]:
    """(outer diameter, axial length) of a round body: the two sides of the box that agree best
    are the diameter; the third side is along the axis."""
    sides = [hi[k] - lo[k] for k in range(3)]
    k = min(range(3), key=lambda k: abs(sides[(k + 1) % 3] - sides[(k + 2) % 3]))
    a, b = sides[(k + 1) % 3], sides[(k + 2) % 3]
    if abs(a - b) > 0.02 * max(a, b):
        warnings.append(f"{name}: the two sides across the axis differ ({a*1e3:.1f}, {b*1e3:.1f} mm): is it round?")
    return (a + b) / 2, sides[k]


def _wall_from(name: str, volume: float, shell, t_max: float) -> float:
    """The wall t (0 < t < t_max) at which ``shell(t)`` (m³, grows with t) is ``volume``."""
    if not 0 < volume < shell(t_max):
        raise ValueError(f"{name}: the volume does not fit a shell of this shape; give {WALL_KEY}")
    lo, hi = 0.0, t_max
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if shell(mid) < volume:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _cone(name, lo, hi, volume, props, wall, mat, warnings) -> Housing:
    """A conical shell (frustum): the large end from the box, the small end from SMALL_KEY."""
    d2, length = _round_box(name, lo, hi, warnings)
    small = _mm(props, SMALL_KEY, name)
    if small is None:
        raise ValueError(f"{name}: a cone needs {SMALL_KEY} (outer diameter at the small end)")
    r1, r2 = small / 2, d2 / 2
    if not 0 < r1 < r2:
        raise ValueError(f"{name}: {SMALL_KEY} must be less than the large-end diameter ({d2*1e3:.1f} mm)")
    measured = ["large radius", "length"]
    cos_a = math.cos(math.atan2(r2 - r1, length))
    if wall is None:
        def shell(t):
            w = t / cos_a
            return math.pi * length / 3 * (r2 * r2 + r1 * r2 + r1 * r1 - ((r2 - w) ** 2 + (r2 - w) * (r1 - w) + (r1 - w) ** 2))
        wall = _wall_from(name, volume, shell, 0.999 * r1 * cos_a)
        measured.append("wall")
    bay, frame, lc = _frames(props, name, length, warnings, measured)
    return Housing(name, "cone", r2, wall, length, bay, material=mat, measured=measured, frame=frame,
                   compartment=lc, small_radius=r1)


def _head(name, kind, lo, hi, volume, props, wall, mat, warnings) -> Housing:
    """A dished head: diameter from the box, the outer height (flange included) along the axis."""
    d, height = _round_box(name, lo, hi, warnings)
    ro = d / 2
    flange = _mm(props, FLANGE_KEY, name)
    measured = ["radius", "height"]
    if kind == "hemisphere" and flange is None:
        flange = max(height - ro, 0.0)
        measured.append("flange = height − radius")
    flange = flange or 0.0
    dome = height - flange
    if dome <= 0:
        raise ValueError(f"{name}: {FLANGE_KEY} must be less than the height of the head ({height*1e3:.1f} mm)")
    crown = knuckle = 0.0
    if kind == "torispherical":
        crown, knuckle = _mm(props, CROWN_KEY, name), _mm(props, KNUCKLE_KEY, name)
        if crown is None or knuckle is None:
            raise ValueError(f"{name}: a torispherical head needs {CROWN_KEY} and {KNUCKLE_KEY}")
        if wall is None:
            raise ValueError(f"{name}: give {WALL_KEY} for a torispherical head")
    if wall is None:
        def shell(t):
            band = math.pi * flange * (ro * ro - (ro - t) ** 2)
            if kind == "hemisphere":
                return 2 / 3 * math.pi * (ro ** 3 - (ro - t) ** 3) + band
            return 2 / 3 * math.pi * (ro * ro * dome - (ro - t) ** 2 * (dome - t)) + band
        wall = _wall_from(name, volume, shell, 0.999 * min(ro, dome))
        measured.append("wall")
    if kind == "hemisphere" and abs(dome - ro) > 0.02 * ro:
        warnings.append(f"{name}: the dome height {dome*1e3:.1f} mm is not the radius {ro*1e3:.1f} mm: is it a hemisphere?")
    return Housing(name, kind, ro, wall, material=mat, measured=measured, height=height, flange=flange,
                   crown=crown, knuckle=knuckle)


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
        bay, frame, lc = _frames(props, name, length, warnings, measured)
        h = Housing(name, kind, r_out, wall, length, bay, material=mat, measured=measured, frame=frame, compartment=lc)
    elif kind == "cone":
        h = _cone(name, lo, hi, volume, props, wall, mat, warnings)
    elif kind in HEADS:
        h = _head(name, kind, lo, hi, volume, props, wall, mat, warnings)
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


# -- ABS 2025 Section 6 ---------------------------------------------------------------------------

def shell_parameters(r: float, t: float, length: float, nu: float) -> dict:
    """6/8.7: M, θ, Q, N, G, H."""
    m = length / math.sqrt(r * t)
    th = (3 * (1 - nu * nu)) ** 0.25 * m
    q = th / 2
    if q > 30:            # the hyperbolic terms dominate: their limits
        n, g, hh = 1.0, 0.0, 1.0
    else:
        den = math.sinh(2 * q) + math.sin(2 * q)
        n = (math.cosh(2 * q) - math.cos(2 * q)) / den
        g = 2 * (math.sinh(q) * math.cos(q) + math.cosh(q) * math.sin(q)) / den
        hh = (math.sinh(2 * q) - math.sin(2 * q)) / den
    return {"M": m, "theta": th, "Q": q, "N": n, "G": g, "H": hh}


def frame_section(h: Housing) -> dict:
    """A flat-bar frame with its effective shell L_e: A_s, R_s, R_f, z̄, I_z, and the combined I and c."""
    r, t = h.mean_radius, h.wall
    return frame_at(h.frame, r, t, min(1.5 * math.sqrt(r * t), 0.75 * h.frame["spacing"]))


def frame_at(f: dict, r: float, t: float, le: float) -> dict:
    """``frame_section`` of the frame ``f`` on a shell of mean radius ``r`` and wall ``t``, with the
    effective shell length ``le``."""
    tw, hd = f["web"], f["depth"]
    a_s = tw * hd
    sgn = 1.0 if f["side"] == "external" else -1.0
    d = t / 2 + hd / 2                       # frame centroid from the shell mid-surface
    a_sh = le * t
    yc = a_s * d / (a_s + a_sh)              # combined centroid from the shell mid-surface
    i = le * t ** 3 / 12 + a_sh * yc ** 2 + tw * hd ** 3 / 12 + a_s * (d - yc) ** 2
    c = d + hd / 2 - yc
    return {"As": a_s, "Rs": r + sgn * d, "Rf": r + sgn * (t / 2 + hd), "zbar": hd / 2, "Iz": hd * tw ** 3 / 12,
            "Le": le, "I": i, "c": c, "A": a_s * (r / (r + sgn * d)) ** (2 if sgn > 0 else 1)}


def _pc(pm: float, py: float) -> float:
    k = pm / py
    if k <= 1:
        return pm / 2
    if k <= 3:
        return py * (1 - py / (2 * pm))
    return 5 / 6 * py


def overall_buckling(h: Housing, i_comb: float, n_max: int = 30) -> tuple[float, int]:
    """6/9.13: P_n and its number of lobes n (L: the frame spacing)."""
    m, r, t = h.material, h.mean_radius, h.wall
    lam = math.pi * r / h.compartment
    length = max(h.frame["spacing"] - h.frame["web"], h.frame["spacing"]) if h.frame else h.bay
    best = (math.inf, 2)
    for n in range(2, n_max + 1):
        a2 = n * n - 1
        a1 = lam ** 4 / ((a2 + lam * lam / 2) * (n * n + lam * lam) ** 2)
        pn = m.e_pa * t / r * a1 + m.e_pa * i_comb * a2 / (length * r ** 3)
        if pn < best[0]:
            best = (pn, n)
    return best


def _solve_pt(sy: float, pyf: float, k: float, pn: float) -> float:
    """P_t from σy = P_t σy/P_yf + k P_t/(P_n − P_t) (the right side grows with P_t)."""
    hi = min(pyf, pn) * (1 - 1e-12)
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid * sy / pyf + k * mid / (pn - mid) < sy:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def abs_cylinder(h: Housing, p_design: float) -> tuple[list, list]:
    """The modes (limit pressure, η) and the frame requirements of a cylinder (6/9)."""
    m, r, t = h.material, h.mean_radius, h.wall
    sy, e, nu = m.yield_pa, m.e_pa, m.nu
    modes, reqs = [], []
    if h.frame is None:
        length = h.compartment
        sp = shell_parameters(r, t, length, nu)
        pm = 2.42 * e * (t / (2 * r)) ** 2.5 / ((1 - nu * nu) ** 0.75 * (length / (2 * r) - 0.45 * math.sqrt(t / (2 * r))))
        py = sy * t / r
        modes.append({"mode": "inter-stiffener, unstiffened (P_c)", "clause": "6/9.7", "limit": _pc(pm, py), "eta": 0.80,
                      "Pm": pm, "Py": py, "F": 0.0, "L": length})
        return modes, reqs
    f = h.frame
    fs = frame_section(h)
    tw = f["web"]
    length = max(f["spacing"] - tw, f["spacing"])
    sp = shell_parameters(r, t, length, nu)
    den = fs["A"] + tw * t + 2 * sp["N"] * t * length / sp["theta"]
    ff = fs["A"] * (1 - nu / 2) * sp["G"] / den
    gamma = fs["A"] * (1 - nu / 2) / den
    pm = 2.42 * e * (t / (2 * r)) ** 2.5 / ((1 - nu * nu) ** 0.75 * (length / (2 * r) - 0.45 * math.sqrt(t / (2 * r))))
    py = sy * t / r / (1 - ff)
    modes.append({"mode": "inter-stiffener (P_c)", "clause": "6/9.5.1", "limit": _pc(pm, py), "eta": 0.80,
                  "Pm": pm, "Py": py, "F": ff, "L": length})
    pl = 2 * sy * t / r / (1 + math.sqrt(12 / (1 - nu * nu)) * gamma * sp["H"])
    modes.append({"mode": "longitudinal yield at frames (P_l)", "clause": "6/9.5.2", "limit": pl, "eta": 0.67,
                  "gamma": gamma})
    pn, n = overall_buckling(h, fs["I"])
    modes.append({"mode": f"overall buckling, n = {n} (P_n)", "clause": "6/9.13", "limit": pn, "eta": 0.50, "n": n,
                  "Lc": h.compartment})
    pyf = sy * t * fs["Rf"] / (r * r * (1 - nu / 2 - gamma))
    delta = 0.005 * r
    k = e * fs["c"] * delta * (n * n - 1) / (r * r)
    pt = _solve_pt(sy, pyf, k, pn) if pyf > 0 else 0.0
    modes.append({"mode": "frame stress (P_t)", "clause": "6/9.15.1(a)", "limit": pt, "eta": 0.50, "Pyf": pyf})
    sig_t = e * fs["Iz"] / (fs["As"] * r * fs["zbar"])
    reqs.append({"check": "frame tripping σ_T > σy", "clause": "6/9.15.1(b)", "value": sig_t, "limit": sy, "ok": sig_t > sy})
    slender = f["depth"] / tw
    lim = 0.3 * math.sqrt(e / sy)
    reqs.append({"check": "flat bar h/t_w ≤ 0.3√(E/σy)", "clause": "6/9.15.1(c)", "value": slender, "limit": lim,
                 "ok": slender <= lim})
    i_req = p_design * 2 * h.radius * f["spacing"] * fs["Rs"] ** 2 / (6 * e * 0.5)
    reqs.append({"check": "frame inertia I ≥ P D_o L_s R_s²/(6Eη)", "clause": "6/9.15.1(d)", "value": fs["I"], "limit": i_req,
                 "ok": fs["I"] >= i_req})
    return modes, reqs


def sphere_limit(m: Material, ro: float, t: float) -> dict:
    """6/11.3: P_ys, P_es and P_cs of a spherical shell of outer radius ``ro``."""
    pys = 2 * m.yield_pa * t / ro
    pes = 2 / math.sqrt(3 * (1 - m.nu ** 2)) * m.e_pa * (t / ro) ** 2
    k = pes / pys
    pcs = pys * (0.7391 / math.sqrt(1 + (pys / (0.3 * pes)) ** 2) if k > 1 else 0.2124 * k)
    return {"Pys": pys, "Pes": pes, "Pcs": pcs}


def abs_sphere(h: Housing) -> tuple[list, list]:
    s = sphere_limit(h.material, h.radius, h.wall)
    t = h.wall
    d = 2 * h.mean_radius
    reqs = [{"check": "0.0002 D ≤ t ≤ 0.16 D", "clause": "6/11.11", "value": t / d, "limit": 0.16,
             "ok": 0.0002 * d <= t <= 0.16 * d}]
    return [{"mode": "sphere limit (P_cs)", "clause": "6/11.3", "limit": s["Pcs"], "eta": 0.67, "Pys": s["Pys"],
             "Pes": s["Pes"]}], reqs


def abs_head(h: Housing) -> tuple[list, list]:
    """6/11.5, 6/11.7, 6/11.9: a dished head as a sphere of an equivalent radius, and the shape
    limits of 6/11.11."""
    t, do = h.wall, 2 * h.radius
    d = do - t                                # mean diameter
    inside = h.height - h.flange - t          # h: inside depth, from the tangent line
    reqs = []
    if h.kind == "hemisphere":
        ro, clause, name = h.radius, "6/11.5", "hemispherical head (P_cs at R_o)"
        reqs.append({"check": "0.0002 D ≤ t ≤ 0.16 D", "clause": "6/11.11", "value": t / d, "limit": 0.16,
                     "ok": 0.0002 * d <= t <= 0.16 * d})
    else:
        if h.kind == "ellipsoidal":
            di = do - 2 * t
            ro, clause, name = do * di / (4 * inside), "6/11.7", "ellipsoidal head (P_cs at R_e = D_o D_i/4h)"
        else:
            ro, clause, name = h.crown, "6/11.9", "torispherical head (P_cs at the crown radius)"
        reqs.append({"check": "0.0002 D ≤ t ≤ 0.80 D", "clause": "6/11.11", "value": t / d, "limit": 0.80,
                     "ok": 0.0002 * d <= t <= 0.80 * d})
        reqs.append({"check": "h ≥ 0.18 D", "clause": "6/11.11", "value": inside, "limit": 0.18 * d,
                     "ok": inside >= 0.18 * d})
        reqs.append({"check": "ℓ_h ≥ 2t (straight flange)", "clause": "6/11.11", "value": h.flange, "limit": 2 * t,
                     "ok": h.flange >= 2 * t})
        if h.kind == "torispherical":
            reqs.append({"check": "r ≥ 0.06 D", "clause": "6/11.11", "value": h.knuckle, "limit": 0.06 * d,
                         "ok": h.knuckle >= 0.06 * d})
            reqs.append({"check": "r ≥ 2t", "clause": "6/11.11", "value": h.knuckle, "limit": 2 * t,
                         "ok": h.knuckle >= 2 * t})
            reqs.append({"check": "R ≤ D", "clause": "6/11.11", "value": h.crown, "limit": d, "ok": h.crown <= d})
    s = sphere_limit(h.material, ro, t)
    return [{"mode": name, "clause": clause, "limit": s["Pcs"], "eta": 0.67, "Ro": ro, "Pys": s["Pys"],
             "Pes": s["Pes"]}], reqs


def _cone_bay(h: Housing, x1: float, x2: float, length: float) -> dict:
    """6/10.7.1 and 6/10.7.2 for the bay from ``x1`` to ``x2`` (m from the small end); ``length``
    is L (the greater of L_b and L_s, or the axial length of an unstiffened cone)."""
    m = h.material
    sy, e, nu = m.yield_pa, m.e_pa, m.nu
    ca, t = math.cos(h.alpha), h.wall
    r1, r2 = h.cone_mean(x1), h.cone_mean(x2)
    rb = (r1 + r2) / 2
    tc = t * ca
    s = r1 + r2
    pm = 2.42 * e * (tc / s) ** 2.5 / ((1 - nu * nu) ** 0.75 * (length / s - 0.45 * math.sqrt(tc / s)))
    out = {"x1": x1, "x2": x2, "R1": r1, "R2": r2, "Rb": rb, "L": length, "Pmo": pm}
    if h.frame is None:
        py = sy * tc / r2
        out.update(Pyo=py, F=0.0, Pco=_pc(pm, py))
        return out
    f = h.frame
    fs = frame_at(f, rb, t, min(1.5 * math.sqrt(rb * tc), 0.75 * f["spacing"]))
    sp = shell_parameters(rb, tc, length, nu)
    den = fs["A"] + f["web"] * tc + 2 * sp["N"] * tc * length / sp["theta"]
    ff = fs["A"] * (1 - nu / 2) * sp["G"] / den
    gamma = fs["A"] * (1 - nu / 2) / den
    py = sy * tc / (r2 * (1 - ff))
    pl = 2 * sy * tc / rb / (1 + math.sqrt(12 / (1 - nu * nu)) * gamma * sp["H"])
    out.update(Pyo=py, F=ff, Pco=_pc(pm, py), gamma=gamma, Plo=pl, frame=fs)
    return out


def abs_cone(h: Housing, p_design: float) -> tuple[list, list]:
    """The modes and the frame requirements of a conical shell (6/10): each bay from the small
    end; a mode gives its least bay."""
    m = h.material
    sy, e, nu = m.yield_pa, m.e_pa, m.nu
    a = h.alpha
    ca, t = math.cos(a), h.wall
    reqs = [{"check": "half-apex angle α ≤ 60°", "clause": "6/10.5", "value": math.degrees(a), "limit": 60.0,
             "ok": math.degrees(a) <= 60.0}]
    if h.frame is None:
        b = _cone_bay(h, 0.0, h.length, h.length)
        return [{"mode": "inter-stiffener, unstiffened cone (P_co)", "clause": "6/10.9", "limit": b["Pco"], "eta": 0.72,
                 "Pmo": b["Pmo"], "Pyo": b["Pyo"], "F": 0.0, "L": h.length, "alpha_deg": math.degrees(a)}], reqs
    f = h.frame
    ls = f["spacing"]
    nb = max(1, math.ceil(h.length / ls - 1e-9))
    bays = [_cone_bay(h, i * ls, min((i + 1) * ls, h.length), max(ls - f["web"], ls)) for i in range(nb)]
    worst = min(bays, key=lambda b: b["Pco"])
    modes = [{"mode": "inter-stiffener (P_co)", "clause": "6/10.7.1", "limit": worst["Pco"], "eta": 0.72,
              "bay": bays.index(worst) + 1, "bays": nb, "Pmo": worst["Pmo"], "Pyo": worst["Pyo"], "F": worst["F"],
              "L": worst["L"], "alpha_deg": math.degrees(a)}]
    worst = min(bays, key=lambda b: b["Plo"])
    modes.append({"mode": "longitudinal yield at frames (P_lo)", "clause": "6/10.7.2", "limit": worst["Plo"],
                  "eta": 0.67, "bay": bays.index(worst) + 1, "gamma": worst["gamma"]})
    # 6/10.15: overall buckling between the heavy members (the cone ends, or L_c).
    rh1, rh2 = h.cone_mean(0.0), h.cone_mean(h.length)
    rc = (rh1 + rh2) / 2
    tc = t * ca
    fc = frame_at(f, rc, t, min(1.5 * math.sqrt(rc * tc), 0.75 * ls))
    lam = math.pi * rc * ca / h.compartment
    length = max(ls - f["web"], ls)
    pn, n = math.inf, 2
    for k in range(2, 31):
        a2 = k * k - 1
        a1 = lam ** 4 / ((a2 + lam * lam / 2) * (k * k + lam * lam) ** 2)
        v = e * tc / rc * a1 + e * fc["I"] * a2 / (length * rh2 ** 3)
        if v < pn:
            pn, n = v, k
    modes.append({"mode": f"overall buckling, n = {n} (P_no)", "clause": "6/10.15", "limit": pn, "eta": 0.50, "n": n,
                  "Lc": h.compartment, "Rc": rc})
    # 6/10.17.1: the frame of each bay.
    pts, trip, inertia = [], [], []
    for b in bays:
        fs, rb = b["frame"], b["Rb"]
        pyf = sy * tc * fs["Rf"] / (rb * rb * (1 - nu / 2 - b["gamma"]))
        k = e * fs["c"] * 0.005 * rb * (n * n - 1) / (rb * rb)
        pts.append(_solve_pt(sy, pyf, k, pn) if pyf > 0 else 0.0)
        trip.append(e * fs["Iz"] / (fs["As"] * rb * fs["zbar"]))
        inertia.append((fs["I"], p_design * (2 * rb + t) * ls * fs["Rs"] ** 2 / (6 * e * 0.5 * ca)))
    i = min(range(nb), key=lambda i: pts[i])
    modes.append({"mode": "frame stress (P_to)", "clause": "6/10.17.1(a)", "limit": pts[i], "eta": 0.50, "bay": i + 1})
    i = min(range(nb), key=lambda i: trip[i])
    reqs.append({"check": "frame tripping σ_T > σy", "clause": "6/10.17.1(b)", "value": trip[i], "limit": sy,
                 "ok": trip[i] > sy, "bay": i + 1})
    slender = f["depth"] / f["web"]
    lim = 0.3 * math.sqrt(e / sy)
    reqs.append({"check": "flat bar h/t_w ≤ 0.3√(E/σy)", "clause": "6/10.17.1(c)", "value": slender, "limit": lim,
                 "ok": slender <= lim})
    i = min(range(nb), key=lambda i: inertia[i][0] / inertia[i][1])
    reqs.append({"check": "frame inertia I ≥ P(2R_b + t)L R_so²/(6Eη cos α)", "clause": "6/10.17.1(d)",
                 "value": inertia[i][0], "limit": inertia[i][1], "ok": inertia[i][0] >= inertia[i][1], "bay": i + 1})
    return modes, reqs


def check(h: Housing, water, depth: float, safety: float = SAFETY) -> dict:
    """The limit pressures, the allowable pressure P_all, the allowable depth, and the result at the
    design ``depth``."""
    if safety < 1:
        raise ValueError("the safety factor must be 1 or more")
    p = water.pressure(depth)
    if h.kind == "cylinder":
        modes, reqs = abs_cylinder(h, p)
        basis = "ABS 2025 6/9"
    elif h.kind == "cone":
        modes, reqs = abs_cone(h, p)
        basis = "ABS 2025 6/10"
    elif h.kind == "sphere":
        modes, reqs = abs_sphere(h)
        basis = "ABS 2025 6/11"
    elif h.kind in HEADS:
        modes, reqs = abs_head(h)
        basis = "ABS 2025 6/11"
    else:
        py = plate_yield(h)
        modes = [{"mode": f"plate yield ({h.edge} edge)", "clause": "Timoshenko, Roark", "limit": py, "eta": 1 / safety}]
        reqs = []
        basis = f"plate formula, safety factor {safety:g} (not in ABS Section 6)"
    for x in modes:
        x["allowable"] = x["limit"] * x["eta"]
        x["allowable_depth"] = depth_for(water, x["allowable"])
    gov = min(modes, key=lambda x: x["allowable"])
    p_all = gov["allowable"]
    return {"name": h.name, "kind": h.kind, "basis": basis, "housing": _housing_dict(h), "modes": modes,
            "requirements": reqs, "governing": gov["mode"], "allowable": p_all,
            "allowable_depth": depth_for(water, p_all), "depth": depth, "pressure": p,
            "margin": p_all / p - 1 if p > 0 else None,
            "ok": p <= p_all and all(r["ok"] for r in reqs)}


def _housing_dict(h: Housing) -> dict:
    d = asdict(h)
    d["material"] = asdict(h.material)
    d["mean_radius"] = h.mean_radius
    if h.frame:
        d["frame_section"] = frame_section(h)
    return d


def from_design(design, water, depth: float, safety: float = SAFETY) -> dict:
    """The checks of all housing bodies of a design."""
    vols = {v.name: v.volume for v in design.volumes}
    out, warnings = [], []
    for b in design.bodies:
        kind = str((b.props or {}).get(HOUSING_KEY) or "").strip().lower()
        if not kind:
            continue
        h, w = from_body(b.name, kind, b.lo, b.hi, vols.get(b.name, 0.0), b.area, b.props)
        warnings += w
        out.append(check(h, water, depth, safety))
    if not out:
        warnings.append(f"no housing: give a body the property {HOUSING_KEY} ({', '.join(KINDS)})")
    governing = min(out, key=lambda r: r["allowable"]) if out else None
    return {"water": water.as_dict(), "depth": depth, "safety": safety, "housings": out,
            "allowable_depth": governing["allowable_depth"] if governing else None,
            "governing": governing["name"] if governing else None,
            "warnings": design.warnings + warnings,
            "ok": all(h["ok"] for h in out) if out else None,
            "basis": "ABS 2025 Section 6 (cylinders 6/9, cones 6/10, spheres and heads 6/11); flat plates by plate formulas"}
