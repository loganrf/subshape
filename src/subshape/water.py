"""Water cases: density against depth (spec UW-21).

A water case is an Absolute Salinity ``salinity`` (g/kg) and an in-situ temperature
``temperature`` (°C). The temperature and the salinity are the same at all depths.

Density comes from TEOS-10 (the ``gsw`` package), at the pressure of the depth. The ITTC
fresh water and seawater tables (ITTC 7.5-02-01-03, 2011) use the same seawater formulation
(IAPWS-08), so the surface values agree with those tables.

The pressure at a depth comes from the integral of ρ·g down the water column, with ρ from
TEOS-10 at each step (not from a standard ocean profile), so that a fresh-water lake and a
warm sea each get their own pressure.

Units: m, kg/m³, Pa (gauge: 0 at the surface), N.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from functools import lru_cache

import gsw
import numpy as np

#: Standard gravity (m/s²). All Subshape forces and pressures use it.
G = 9.80665

#: Absolute Salinity (g/kg) of standard seawater of Practical Salinity 35 (TEOS-10).
SA_STANDARD = 35.16504

#: Pa per dbar (the pressure unit of gsw).
_DBAR = 1.0e4


@dataclass(frozen=True)
class Water:
    """A water case: salinity S (g/kg, Absolute Salinity) and temperature T (°C)."""

    name: str = "seawater"
    salinity: float = SA_STANDARD
    temperature: float = 15.0

    def __post_init__(self) -> None:
        if not 0.0 <= self.salinity <= 42.0:
            raise ValueError(f"salinity {self.salinity} g/kg is outside 0 to 42 g/kg (TEOS-10 range)")
        if not -2.0 <= self.temperature <= 40.0:
            raise ValueError(f"temperature {self.temperature} °C is outside -2 to 40 °C")

    def density_at_pressure(self, p_pa: float) -> float:
        """ρ (kg/m³) at a gauge pressure (Pa)."""
        p = max(float(p_pa), 0.0) / _DBAR
        ct = gsw.CT_from_t(self.salinity, self.temperature, p)
        return float(gsw.rho(self.salinity, ct, p))

    def pressure(self, depth: float) -> float:
        """Gauge pressure (Pa) at a depth (m)."""
        return _column(self, round(float(depth), 6))[0]

    def density(self, depth: float = 0.0) -> float:
        """ρ (kg/m³) at a depth (m)."""
        return _column(self, round(float(depth), 6))[1]

    def as_dict(self) -> dict:
        return asdict(self)


FRESH = Water("fresh water", 0.0, 15.0)
SEAWATER = Water("seawater", SA_STANDARD, 15.0)
PRESETS = {"fresh": FRESH, "freshwater": FRESH, "fresh water": FRESH, "seawater": SEAWATER, "salt": SEAWATER}


def water(spec: str | dict | Water | None) -> Water:
    """A water case from a preset name, a dict (name, salinity, temperature) or a Water."""
    if spec is None:
        return SEAWATER
    if isinstance(spec, Water):
        return spec
    if isinstance(spec, dict):
        return Water(str(spec.get("name", "water")), float(spec.get("salinity", SA_STANDARD)),
                     float(spec.get("temperature", 15.0)))
    key = str(spec).strip().lower()
    if key in PRESETS:
        return PRESETS[key]
    raise ValueError(f"unknown water {spec!r}; the presets are fresh and seawater")


@lru_cache(maxsize=4096)
def _column(w: Water, depth: float) -> tuple[float, float]:
    """(p, ρ) at a depth: dp/dh = ρ(p)·g, 4th-order Runge-Kutta, steps of at most 5 m."""
    if depth < 0:
        raise ValueError("depth must not be negative")
    n = max(1, int(np.ceil(depth / 5.0)))
    h = depth / n
    p = 0.0
    f = lambda q: w.density_at_pressure(q) * G   # noqa: E731
    for _ in range(n):
        k1 = f(p)
        k2 = f(p + h * k1 / 2)
        k3 = f(p + h * k2 / 2)
        k4 = f(p + h * k3)
        p += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return p, w.density_at_pressure(p)


# -- the table that the plugin carries (the plugin cannot load gsw) ---------------------------

#: The grid of the plugin table: Absolute Salinity (g/kg), temperature (°C), pressure (dbar).
TABLE_S = [float(s) for s in range(0, 50, 5)]
TABLE_T = [float(t) for t in range(-2, 42, 2)]
TABLE_P = [float(p) for p in range(0, 7250, 250)]


def table_rust() -> str:
    """The Rust source of the density table ρ(S, T, p) (kg/m³) on the grid above, from TEOS-10."""
    S, T, P = np.meshgrid(TABLE_S, TABLE_T, TABLE_P, indexing="ij")
    rho = gsw.rho(S, gsw.CT_from_t(S, T, P), P)
    fmt = lambda v: ", ".join(f"{x:.1f}" if float(x).is_integer() else repr(float(x)) for x in v)  # noqa: E731
    rows = ",\n".join("    " + ", ".join(f"{x:.6f}" for x in rho[i, j, :])
                      for i in range(len(TABLE_S)) for j in range(len(TABLE_T)))
    return (
        "//! Seawater density ρ(S, T, p) in kg/m³ from TEOS-10 (gsw), made by\n"
        "//! `python -m subshape.water > plugin/subshape-src/src/water_table.rs`. Do not edit.\n"
        "//! Index: [S][T][p], S in g/kg (Absolute Salinity), T in °C (in situ), p in dbar (gauge).\n\n"
        f"pub const S: [f64; {len(TABLE_S)}] = [{fmt(TABLE_S)}];\n"
        f"pub const T: [f64; {len(TABLE_T)}] = [{fmt(TABLE_T)}];\n"
        f"pub const P: [f64; {len(TABLE_P)}] = [{fmt(TABLE_P)}];\n"
        f"pub const RHO: [f64; {rho.size}] = [\n{rows},\n];\n")


if __name__ == "__main__":
    print(table_rust(), end="")
