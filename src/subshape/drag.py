"""Drag of a submerged craft (spec UW-30 to UW-34).

The functions here make no SolidCraft calls. :func:`DragModel.from_design` takes the hull, the fins
and the appendages from a design that :mod:`subshape.assembly` read.

Method
------
Deep submergence: no wave drag. The flow is taken as turbulent (the hull seams trip it).

- Friction line ITTC-1957: C_F = 0.075 / (log10 Re − 2)², Re = V·L/ν.
- Hull (UW-30), the bodies with the role ``envelope`` (a body of revolution), on the wetted area S,
  with the form factor of Hoerner (Fluid-Dynamic Drag, 1965, ch. 6) for streamlined bodies:
  C_D,S = C_F(Re_L) · [1 + 1.5 (D/L)^1.5 + 7 (D/L)³].
- Fins (UW-31), the bodies with the role ``fin``, on their wetted area, Re on the mean chord c,
  with the form factor of Hoerner for foil sections of thickness ratio t/c:
  C_D,S = C_F(Re_c) · [1 + 2 (t/c) + 60 (t/c)⁴].
  ``subshape.fin_tc`` and ``subshape.fin_chord_mm`` (the entry Fins sets them) give t/c and c;
  without them t/c is 0.12 and c is the length of the fin body in x.
- Appendages (UW-32): a drag area C_D·A (m², property ``subshape.cd_area_m2``) per component.
- Margin (UW-33): a percent on the sum, for roughness and small parts.
- R = ½ ρ V² (C_D,S·S + Σ C_D,fin·S_fin + Σ C_D·A) · (1 + margin/100).
- Sway and heave (UW-34): R = ½ ρ v|v| (C_dc·A_p,hull + C_dc,fin·Σ A_p,fin) on the side (sway) and
  plan (heave) projected areas. A_p,hull = S/π (a body of revolution: S ≈ π∫2r dx, ends left out).
  A fin's planform is S_fin / (2 (1 + 0.2 t/c)) (Raymer's wetted-area rule), split to the side
  and the plan views by the span direction of its box. C_dc = 1.1 (Hoerner, a circular cylinder
  in cross-flow; also Prestero 2001 for REMUS); C_dc,fin = 0.56 (Whicker and Fehlner, as used by
  Prestero 2001 for the REMUS fins).

The drag coefficient on the frontal area A_f = π D²/4 is also given (C_D,Af = drag / (½ρV²A_f)),
because the published values for small AUVs use it.

Viscosity (ν = μ/ρ): Sharqawy, Lienhard and Zubair (2010), Desalination and Water Treatment 16,
eq. 22 and 23, with the salinity in kg/kg; ρ from TEOS-10 (:mod:`subshape.water`). The pressure
effect on μ is small at the depths of small craft and is not used.

Units: m, m², m/s, N, W.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import Iterable, Sequence

from .water import Water

CD_AREA_KEY = "subshape.cd_area_m2"
FIN_TC_KEY = "subshape.fin_tc"
FIN_CHORD_KEY = "subshape.fin_chord_mm"

CDC_HULL = 1.1
CDC_FIN = 0.56
FIN_TC = 0.12


def viscosity(w: Water) -> float:
    """Dynamic viscosity μ (Pa·s) of the water case (Sharqawy et al. 2010, eq. 22 and 23)."""
    t, s = w.temperature, w.salinity / 1000.0
    mu_w = 4.2844e-5 + 1.0 / (0.157 * (t + 64.993) ** 2 - 91.296)
    a = 1.541 + 1.998e-2 * t - 9.52e-5 * t * t
    b = 7.974 - 7.561e-2 * t + 4.724e-4 * t * t
    return mu_w * (1 + a * s + b * s * s)


def kinematic_viscosity(w: Water, depth: float = 0.0) -> float:
    """ν (m²/s) = μ / ρ."""
    return viscosity(w) / w.density(depth)


def ittc57(re: float) -> float:
    """The ITTC-1957 friction line."""
    if re <= 100.0:
        raise ValueError(f"Reynolds number {re:g} is too low for the ITTC-1957 line")
    return 0.075 / (math.log10(re) - 2.0) ** 2


def hull_form_factor(d_over_l: float) -> float:
    """Hoerner, streamlined bodies of revolution, on the wetted area."""
    return 1 + 1.5 * d_over_l ** 1.5 + 7 * d_over_l ** 3


def fin_form_factor(tc: float) -> float:
    """Hoerner, foil sections, on the wetted area."""
    return 1 + 2 * tc + 60 * tc ** 4


@dataclass
class Hull:
    length: float        # m
    diameter: float      # m
    area: float          # m², wetted
    names: list[str] = field(default_factory=list)

    @property
    def frontal(self) -> float:
        return math.pi * self.diameter ** 2 / 4

    @property
    def projected(self) -> float:
        """m², side (= plan) projected area of a body of revolution: S/π."""
        return self.area / math.pi


@dataclass
class Fin:
    name: str
    area: float          # m², wetted
    chord: float         # m, mean
    tc: float
    side: float = 0.0    # m², projected on the side view (x-z)
    plan: float = 0.0    # m², projected on the plan view (x-y)
    centre: list = field(default_factory=list)   # m, ship frame: the middle of its box

    @property
    def planform(self) -> float:
        return self.area / (2 * (1 + 0.2 * self.tc))


@dataclass
class Appendage:
    name: str
    cd_area: float       # m²


@dataclass
class DragPoint:
    speed: float         # m/s
    re: float            # on the hull length
    cf: float
    cd_hull: float       # C_D,S of the hull on its wetted area
    hull: float          # N
    fins: float          # N
    appendages: float    # N
    margin: float        # N
    total: float         # N
    power: float         # W, effective power R·V
    cd_frontal: float    # total / (½ρV²A_f)

    def as_dict(self) -> dict:
        return asdict(self)


@dataclass
class DragModel:
    hull: Hull
    fins: list[Fin] = field(default_factory=list)
    appendages: list[Appendage] = field(default_factory=list)
    margin_pct: float = 0.0
    cdc_hull: float = CDC_HULL
    cdc_fin: float = CDC_FIN
    warnings: list[str] = field(default_factory=list)
    #: (1 + k) from a CFD case (subshape.cfd, UW-52): the hull and fins together have the
    #: friction drag C_F,ITTC(Re_L)·(1 + k) on their wetted area, in place of Hoerner's form factors.
    cfd_form_factor: float | None = None

    def __post_init__(self) -> None:
        if not (self.hull.length > 0 and self.hull.diameter > 0 and self.hull.area > 0):
            raise ValueError("the hull needs a length, a diameter and a wetted area above 0")
        if not 0 <= self.margin_pct <= 100:
            raise ValueError("the drag margin must be from 0 to 100 %")
        if not (0 < self.cdc_hull <= 3 and 0 < self.cdc_fin <= 3):
            raise ValueError("the cross-flow drag coefficients must be above 0 and not above 3")

    @classmethod
    def from_design(cls, design, margin_pct: float = 0.0, cdc_hull: float = CDC_HULL,
                    cdc_fin: float = CDC_FIN) -> "DragModel":
        """The hull, fins and appendages of a design read by :func:`subshape.assembly.read`."""
        return cls.from_bodies(design.bodies, margin_pct, cdc_hull, cdc_fin)

    @classmethod
    def from_bodies(cls, bodies: Iterable, margin_pct: float = 0.0, cdc_hull: float = CDC_HULL,
                    cdc_fin: float = CDC_FIN) -> "DragModel":
        bodies = [b if isinstance(b, dict) else asdict(b) for b in bodies]
        warnings: list[str] = []
        hull_bodies = [b for b in bodies if b["role"] == "envelope" and b.get("closed", True)]
        if not hull_bodies:
            solids = [b for b in bodies if b["role"] in ("solid", "foam") and b.get("closed", True) and b.get("lo")]
            if not solids:
                raise ValueError("no hull: give the hull the role envelope (entry Sub role)")
            big = max(solids, key=lambda b: _box_volume(b))
            hull_bodies = [big]
            warnings.append(f"no body with the role envelope: {big['name']} is taken as the hull")
        lo = [min(b["lo"][k] for b in hull_bodies) for k in range(3)]
        hi = [max(b["hi"][k] for b in hull_bodies) for k in range(3)]
        length = hi[0] - lo[0]
        diameter = max(hi[1] - lo[1], hi[2] - lo[2])
        hull = Hull(length, diameter, sum(b["area"] for b in hull_bodies), [b["name"] for b in hull_bodies])

        fins = []
        for b in bodies:
            if b["role"] != "fin" or not b.get("lo"):
                continue
            props = b.get("props") or {}
            tc = _prop(props, FIN_TC_KEY, b["name"])
            chord = _prop(props, FIN_CHORD_KEY, b["name"])
            if tc is None or chord is None:
                warnings.append(f"{b['name']}: no {FIN_TC_KEY} or {FIN_CHORD_KEY}; "
                                f"t/c {FIN_TC:g} and the length in x are used")
            tc = FIN_TC if tc is None else tc
            chord = (b["hi"][0] - b["lo"][0]) if chord is None else chord * 1e-3
            if not (0.01 <= tc <= 0.4 and chord > 0):
                raise ValueError(f"{b['name']}: fin t/c must be 0.01 to 0.4 and the chord above 0")
            f = Fin(b["name"], b["area"], chord, tc, centre=[(b["lo"][k] + b["hi"][k]) / 2 for k in range(3)])
            dy = max(b["hi"][1] - b["lo"][1] - tc * chord, 0.0)
            dz = max(b["hi"][2] - b["lo"][2] - tc * chord, 0.0)
            span = math.hypot(dy, dz) or 1.0
            f.side, f.plan = f.planform * dz / span, f.planform * dy / span
            fins.append(f)

        apps: dict[str, Appendage] = {}
        for b in bodies:
            props = b.get("props") or {}
            v = _prop(props, CD_AREA_KEY, b["name"])
            if v is None:
                continue
            if v < 0:
                raise ValueError(f"{b['component']}: {CD_AREA_KEY} must not be below 0")
            apps.setdefault(b.get("component", b["name"]), Appendage(b.get("component", b["name"]), v))
        return cls(hull, fins, list(apps.values()), margin_pct, cdc_hull, cdc_fin, warnings)

    def at(self, speed: float, water: Water, depth: float = 0.0) -> DragPoint:
        """The axial drag at ``speed`` (m/s)."""
        if speed <= 0:
            raise ValueError("speed must be above 0")
        rho = water.density(depth)
        nu = kinematic_viscosity(water, depth)
        q = 0.5 * rho * speed * speed
        re = speed * self.hull.length / nu
        cf = ittc57(re)
        if self.cfd_form_factor:
            cd_hull = cf * self.cfd_form_factor
            r_hull = q * cd_hull * (self.hull.area + sum(f.area for f in self.fins))
            r_fins = 0.0
        else:
            cd_hull = cf * hull_form_factor(self.hull.diameter / self.hull.length)
            r_hull = q * cd_hull * self.hull.area
            r_fins = sum(q * ittc57(speed * f.chord / nu) * fin_form_factor(f.tc) * f.area for f in self.fins)
        r_app = sum(q * a.cd_area for a in self.appendages)
        base = r_hull + r_fins + r_app
        m = base * self.margin_pct / 100
        total = base + m
        return DragPoint(speed, re, cf, cd_hull, r_hull, r_fins, r_app, m, total, total * speed,
                         total / (q * self.hull.frontal))

    def table(self, speeds: Sequence[float], water: Water, depth: float = 0.0) -> list[DragPoint]:
        return [self.at(v, water, depth) for v in speeds if v > 0]

    def cross_flow(self, v: float, water: Water, depth: float = 0.0) -> dict:
        """Sway and heave drag (N) at the cross speed ``v`` (m/s), with the areas used."""
        rho = water.density(depth)
        side = self.cdc_hull * self.hull.projected + self.cdc_fin * sum(f.side for f in self.fins)
        plan = self.cdc_hull * self.hull.projected + self.cdc_fin * sum(f.plan for f in self.fins)
        k = 0.5 * rho * v * abs(v)
        return {"speed": v, "sway": k * side, "heave": k * plan, "cd_a_side": side, "cd_a_plan": plan,
                "hull_projected": self.hull.projected, "fin_side": sum(f.side for f in self.fins),
                "fin_plan": sum(f.plan for f in self.fins)}

    def as_dict(self) -> dict:
        h = self.hull
        return {"hull": asdict(h) | {"frontal": h.frontal, "projected": h.projected,
                                      "form_factor": hull_form_factor(h.diameter / h.length)},
                "fins": [asdict(f) | {"planform": f.planform, "form_factor": fin_form_factor(f.tc)} for f in self.fins],
                "appendages": [asdict(a) for a in self.appendages], "margin_pct": self.margin_pct,
                "cdc_hull": self.cdc_hull, "cdc_fin": self.cdc_fin, "warnings": list(self.warnings)}


def _box_volume(b: dict) -> float:
    return math.prod(b["hi"][k] - b["lo"][k] for k in range(3))


def _prop(props: dict, key: str, at: str) -> float | None:
    v = props.get(key)
    if v is None or str(v).strip() == "":
        return None
    try:
        x = float(str(v).strip().split()[0])
    except ValueError:
        raise ValueError(f"{at}: {key} {v!r} is not a number") from None
    if not math.isfinite(x):
        raise ValueError(f"{at}: {key} {v!r} is not a number")
    return x
