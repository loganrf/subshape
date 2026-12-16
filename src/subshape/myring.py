"""The Myring hull of revolution and its fins (spec UW-01 to UW-03).

Profile (Myring 1976, as in Prestero 2001), with s the distance aft of the nose tip:

- nose, 0 ≤ s ≤ a:            r = d/2 · [1 − ((s − a)/a)²]^(1/n)
- mid-body, a ≤ s ≤ a + b:    r = d/2
- tail, with u = s − a − b:   r = d/2 − (3d/(2c²) − tan θ/c)·u² + (d/c³ − tan θ/c²)·u³

The generator draws the profile as equation curves of design parameters and revolves it about
the model X axis. The nose points to +X and the tail ends at x = 0, so the ship frame has x
forward from the aft end. A change of a parameter updates the hull (UW-02).

The nose curve uses the parameter t in [0°, 90°]: s = a·(1 − cos t), r = d/2·(sin t)^(2/n), which is
the same curve with no infinite slope at the tip.

Fins (UW-03) are NACA 4-digit symmetric sections (thickness ratio t/c), lofted from the root
chord to the tip chord. ``x`` is the leading edge of the root, from the aft end. The span is from
the hull surface at the root quarter chord to the tip. The sweep is that of the leading edge. A
cruciform set has fins at 0°, 90°, 180° and 270° (top, port, bottom, starboard); an X set is
turned 45°. The fins are cut by the hull, so no volume is counted twice. The fins are not
parametric: run the generator again to change them.

Units: mm in SolidCraft; m in the Python results.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass

import numpy as np
from marinekit.cad import Cad

#: The REMUS 100 hull (Prestero 2001, table 2.1), mm and rad.
REMUS = {"a": 191.0, "b": 654.0, "c": 541.0, "d": 191.0, "n": 2.0, "theta": 0.436}

#: Design parameter names.
PARAMS = {k: f"myring_{k}" for k in ("a", "b", "c", "d", "n", "theta")}


@dataclass
class Myring:
    """Myring hull parameters: lengths in mm, ``theta`` in radians."""

    a: float
    b: float
    c: float
    d: float
    n: float = 2.0
    theta: float = 0.436

    def __post_init__(self) -> None:
        for k in ("a", "c", "d", "n"):
            if getattr(self, k) <= 0:
                raise ValueError(f"Myring {k} must be positive")
        if self.b < 0:
            raise ValueError("Myring b must not be negative")
        if not 0 <= self.theta < math.pi / 2:
            raise ValueError("Myring theta must be from 0 to 90°")
        # r = d/2·(1 − t)²(1 + 2t) + c·tan θ·t²(1 − t) ≥ 0, but the tail swells above the
        # mid-body when 2·c·tan θ > 3·d.
        if 2 * self.c * math.tan(self.theta) > 3 * self.d:
            raise ValueError("the tail swells above the diameter: make theta smaller or c shorter")

    @property
    def length(self) -> float:
        return self.a + self.b + self.c

    def _tail(self, u):
        d, c, t = self.d, self.c, math.tan(self.theta)
        return d / 2 - (3 * d / (2 * c * c) - t / c) * u ** 2 + (d / c ** 3 - t / c ** 2) * u ** 3

    def radius(self, s) -> np.ndarray:
        """r (mm) at s (mm aft of the nose tip)."""
        s = np.atleast_1d(np.asarray(s, dtype=float))
        r = np.zeros_like(s)
        m = (s >= 0) & (s < self.a)
        r[m] = self.d / 2 * np.clip(1 - ((s[m] - self.a) / self.a) ** 2, 0, None) ** (1 / self.n)
        m = (s >= self.a) & (s <= self.a + self.b)
        r[m] = self.d / 2
        m = (s > self.a + self.b) & (s <= self.length)
        r[m] = self._tail(s[m] - self.a - self.b)
        return r

    def radius_at_x(self, x) -> np.ndarray:
        """r (mm) at x (mm forward of the aft end)."""
        r = self.radius(self.length - np.asarray(x, dtype=float))
        return float(r[0]) if np.ndim(x) == 0 else r

    def integrals(self, points: int = 200) -> dict:
        """Volume (m³), wetted area (m²) and LCB (m from the aft end) by Gauss-Legendre quadrature
        on each part of the profile."""
        xg, wg = np.polynomial.legendre.leggauss(points)
        v = mx = area = 0.0
        for lo, hi in ((0.0, self.a), (self.a, self.a + self.b), (self.a + self.b, self.length)):
            if hi <= lo:
                continue
            s = (hi + lo) / 2 + (hi - lo) / 2 * xg
            w = wg * (hi - lo) / 2
            r = self.radius(s)
            v += np.sum(w * math.pi * r ** 2)
            mx += np.sum(w * math.pi * r ** 2 * (self.length - s))
            ds = 1e-6 * self.length
            slope = (self.radius(np.clip(s + ds, lo, hi)) - self.radius(np.clip(s - ds, lo, hi))) / (
                np.clip(s + ds, lo, hi) - np.clip(s - ds, lo, hi))
            area += np.sum(w * 2 * math.pi * r * np.sqrt(1 + slope ** 2))
        return {"volume": float(v * 1e-9), "lcb": float(mx / v * 1e-3), "area": float(area * 1e-6), "length": self.length * 1e-3}

    def as_dict(self) -> dict:
        return asdict(self)


def make_hull(cad: Cad, hull: Myring, name: str = "Hull", component: str | None = "Hull",
              role: str = "envelope") -> dict:
    """Make the hull in SolidCraft (UW-01): design parameters ``myring_*``, the profile sketch,
    the revolve, all in one timeline folder. With ``component``, the hull goes in a new
    component with the property ``subshape.role``."""
    have = cad.parameters()
    values = {"a": f"{hull.a} mm", "b": f"{hull.b} mm", "c": f"{hull.c} mm", "d": f"{hull.d} mm",
              "n": f"{hull.n}", "theta": f"{math.degrees(hull.theta)} deg"}
    notes = {"a": "Myring nose length", "b": "Myring mid-body length", "c": "Myring tail length",
             "d": "Myring diameter", "n": "Myring nose index", "theta": "Myring tail half-angle"}
    for k, p in PARAMS.items():
        if p in have:
            cad.call("parameters.change", name=p, expression=values[k])
        else:
            cad.call("parameters.add", name=p, expression=values[k], unit="" if k == "n" else None, comment=notes[k])
    comp = None
    if component:
        comp = cad.call("component.create", name=component, activate=True)["component"]
    a, b, c, d, n, th = (PARAMS[k] for k in ("a", "b", "c", "d", "n", "theta"))
    length = f"({a} + {b} + {c})"
    sk = int(cad.call("sketch.create", plane="XZ", name=f"{name} profile")["sketch"])
    curves = [
        dict(x=f"{length} - {a} * (1 - cos(t))", y=f"{d} / 2 * sin(t) ^ (2 / {n})", start=0, end=90),
        dict(x=f"{c} + t * {b}", y=f"{d} / 2", start=0, end=1),
        dict(x=f"{c} - t * {c}", y=f"{d} / 2 - (3 * {d} / 2 - {c} * tan({th})) * t ^ 2 + ({d} - {c} * tan({th})) * t ^ 3",
             start=0, end=1),
        dict(x=f"t * {length}", y="0 mm", start=0, end=1),
    ]
    dev = 0.0
    for cv in curves:
        r = cad.call("sketch.equation_curve", sketch=sk, tolerance=0.005, **cv)
        dev = max(dev, float(r.get("deviation") or 0.0))
    cad.call("sketch.finish")
    rv = cad.call("solid.revolve", sketch=sk, axis="X", body_name=name, name=f"{name} revolve")
    features = [sk, rv["feature"]]
    folder = None
    try:
        folder = cad.folder(f"Myring {name}", features)
    except Exception:  # noqa: BLE001 - a folder is a convenience; the hull is made
        folder = None
    if comp is not None:
        cad.call("component.activate.parent")
        cad.call("component.metadata.set", component=comp, properties={"subshape.role": role})
    return {"body": name, "component": component, "sketch": sk, "feature": rv["feature"], "folder": folder,
            "deviation_mm": dev, "parameters": dict(PARAMS), **hull.integrals()}


@dataclass
class Fins:
    """A fin set: mm and degrees."""

    span: float
    root_chord: float
    tip_chord: float
    x: float                    # leading edge of the root, mm from the aft end
    sweep: float = 0.0          # leading-edge sweep, deg
    thickness: float = 0.12     # t/c
    layout: str = "cruciform"   # cruciform | x
    count: int = 4

    def __post_init__(self) -> None:
        if min(self.span, self.root_chord, self.tip_chord) <= 0:
            raise ValueError("fin span and chords must be positive")
        if not 0.01 <= self.thickness <= 0.4:
            raise ValueError("fin thickness ratio must be from 0.01 to 0.4")
        if self.layout not in ("cruciform", "x"):
            raise ValueError("fin layout is cruciform or x")
        if not -60 <= self.sweep <= 60:
            raise ValueError("fin sweep must be from -60° to 60°")

    def planform(self) -> dict:
        """Area (m², one fin), aspect ratio (span²/area) and mean chord (m)."""
        area = self.span * (self.root_chord + self.tip_chord) / 2
        return {"area": area * 1e-6, "aspect_ratio": self.span ** 2 / area,
                "mean_chord": (self.root_chord + self.tip_chord) / 2 * 1e-3}


def naca(t: float, points: int = 41) -> str:
    """A NACA 4-digit symmetric section of thickness ratio t, in Selig form (closed trailing edge)."""
    beta = np.linspace(0, math.pi, points)
    x = (1 - np.cos(beta)) / 2
    y = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1036 * x ** 4)
    pts = list(zip(x[::-1], y[::-1])) + list(zip(x[1:], -y[1:]))
    return f"NACA 00{round(t * 100):02d}\n" + "\n".join(f"{a:.6f} {b:.6f}" for a, b in pts)


def section_points(t: float, chord: float, x_le: float) -> list[list[float]]:
    """The points of a NACA section in a sketch on a plane parallel to XY: the leading edge at
    (x_le, 0), the chord aft (−x). The first and the last point are the trailing edge."""
    pts = [[float(v) for v in ln.split()] for ln in naca(t).splitlines()[1:]]
    return [[x_le - chord * x, chord * y] for x, y in pts]


def make_fins(cad: Cad, fins: Fins, hull_body: str = "Hull", radius_at_x=None, name: str = "Fin",
              component: str | None = "Fins", role: str = "fin") -> dict:
    """Make a fin set (UW-03). ``radius_at_x(x_mm)`` gives the hull radius; by default it comes
    from the hull's bounding box (a straight hull)."""
    if radius_at_x is None:
        bb = cad.measure([hull_body])[hull_body]
        rad = float(bb.bbox_max[2])
        radius_at_x = lambda x: rad   # noqa: E731
    xs = np.linspace(fins.x - fins.root_chord, fins.x, 21)
    r_min = float(np.min([radius_at_x(x) for x in xs]))
    r_qc = float(radius_at_x(fins.x - 0.25 * fins.root_chord))
    if r_min <= 0:
        raise ValueError("the fin root is past the end of the hull")
    z0 = 0.5 * r_min
    z1 = r_qc + fins.span
    x_tip = fins.x - (z1 - z0) * math.tan(math.radians(fins.sweep))
    comp = None
    if component:
        comp = cad.call("component.create", name=component, activate=True)["component"]
    p_root = cad.offset_plane(f"{name} root plane", "XY", f"{z0} mm")
    p_tip = cad.offset_plane(f"{name} tip plane", "XY", f"{z1} mm")
    def section(plane: str, chord: float, x_le: float, label: str) -> dict:
        sk = cad.call("sketch.create", plane=plane, name=f"{name} {label} section")
        cad.call("sketch.spline.fit_point", points=section_points(fins.thickness, chord, x_le), sketch=sk["sketch"])
        cad.call("sketch.finish")
        return sk

    s1 = section(f"{name} root plane", fins.root_chord, fins.x, "root")
    s2 = section(f"{name} tip plane", fins.tip_chord, x_tip, "tip")
    first = f"{name} 1"
    lo = cad.call("solid.loft", sections=[{"sketch": s1["sketch"]}, {"sketch": s2["sketch"]}], body_name=first,
                  operation="new", name=f"{name} loft")
    features = [p_root, p_tip, s1["sketch"], s2["sketch"], lo["feature"]]
    if fins.layout == "x":
        mv = cad.call("solid.move", bodies=[first], axis=[1, 0, 0], angle="45 deg", origin=[0, 0, 0])
        if mv.get("feature"):
            features.append(mv["feature"])
    if fins.count > 1:
        pt = cad.call("solid.pattern.circular", bodies=[first], axis="X", count=fins.count,
                      body_name_template=f"{name} {{i}}", body_name_start=2)
        if pt.get("feature"):
            features.append(pt["feature"])
    bodies = [f"{name} {i}" for i in range(1, fins.count + 1)]
    for b in bodies:
        cb = cad.call("solid.combine", target=b, tools=[hull_body], operation="cut", keep_tools=True)
        if cb.get("feature"):
            features.append(cb["feature"])
    try:
        folder = cad.folder(f"{name}s", features)
    except Exception:  # noqa: BLE001
        folder = None
    if comp is not None:
        cad.call("component.activate.parent")
        cad.call("component.metadata.set", component=comp, properties={
            "subshape.role": role, "subshape.fin_tc": f"{fins.thickness:g}",
            "subshape.fin_chord_mm": f"{(fins.root_chord + fins.tip_chord) / 2:g}"})
    return {"bodies": bodies, "component": component, "folder": folder, "root_z_mm": z0, "tip_z_mm": z1,
            **fins.planform()}


def revolution_mesh(hull: "Myring", n_x: int = 60, n_phi: int = 32) -> tuple[np.ndarray, np.ndarray]:
    """A closed triangle mesh (m, ship frame: x from the aft end, axis on y = z = 0) of the hull,
    with more rings at the ends (cosine spacing). For tests and for the panel method."""
    s = hull.length * (1 - np.cos(np.linspace(0, math.pi, n_x + 1))) / 2
    r = hull.radius(s)
    x = (hull.length - s) * 1e-3          # s from the nose; x from the aft end
    pts = [[x[0], 0.0, 0.0]]
    for i in range(1, n_x):
        for k in range(n_phi):
            p = 2 * math.pi * k / n_phi
            pts.append([x[i], r[i] * 1e-3 * math.cos(p), r[i] * 1e-3 * math.sin(p)])
    pts.append([x[-1], 0.0, 0.0])
    ring = lambda i, k: 1 + (i - 1) * n_phi + k % n_phi
    tris = [[0, ring(1, k + 1), ring(1, k)] for k in range(n_phi)]
    for i in range(1, n_x - 1):
        for k in range(n_phi):
            a, b, c, d = ring(i, k), ring(i, k + 1), ring(i + 1, k), ring(i + 1, k + 1)
            tris += [[a, b, d], [a, d, c]]
    last = len(pts) - 1
    tris += [[last, ring(n_x - 1, k), ring(n_x - 1, k + 1)] for k in range(n_phi)]
    pts, tris = np.array(pts), np.array(tris)
    from .panel import geometry

    _, c, nrm, ar = geometry(pts, tris)
    if np.sum(np.einsum("ij,ij->i", c, nrm) * ar) < 0:
        tris = tris[:, ::-1]
    return pts, tris
