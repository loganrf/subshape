"""The DARPA SUBOFF bare hull (AFF-1) from the equations of Groves, Huang and Chang (1989), DTRC/SHD-1298-01,
for validation case V-36. Units of the equations: ft (model 5470, L 14.291667 ft = 4.356 m)."""

from __future__ import annotations

import math

import numpy as np

FT = 0.3048
RMAX, RH, K0, K1 = 0.8333333, 0.1175, 10.0, 44.6244
LENGTH_FT = 14.291667


def radius_ft(x: float) -> float:
    """The radius (ft) at x (ft) aft of the nose."""
    if x <= 0:
        return 0.0
    if x < 3.333333:
        a, b = 0.3 * x - 1, 1.2 * x + 1
        v = 1.126395101 * x * a**4 + 0.442874707 * x**2 * a**3 + 1 - a**4 * b
        return RMAX * max(v, 0) ** (1 / 2.1)
    if x <= 10.645833:
        return RMAX
    if x <= 13.979167:
        s = (13.979167 - x) / 3.333333
        v = (RH**2 + RH*K0*s**2 + (20 - 20*RH**2 - 4*RH*K0 - K1/3)*s**3 + (-45 + 45*RH**2 + 6*RH*K0 + K1)*s**4
             + (36 - 36*RH**2 - 4*RH*K0 - K1)*s**5 + (-10 + 10*RH**2 + RH*K0 + K1/3)*s**6)
        return RMAX * math.sqrt(max(v, 0))
    if x < 14.291667:
        return RH * RMAX * math.sqrt(max(1 - (3.2 * x - 44.733333)**2, 0))
    return 0.0


def mesh(nx: int = 400, nphi: int = 64) -> tuple[np.ndarray, np.ndarray]:
    """A closed revolution mesh (m): x forward, the nose at x = 0, the tail at x = -L; outward normals."""
    t = np.linspace(0, math.pi, nx + 1)
    xs = LENGTH_FT * (1 - np.cos(t)) / 2              # cosine spacing: fine at both ends
    rs = np.array([radius_ft(x) for x in xs]) * FT
    xs = -xs * FT
    pts = [[xs[0], 0.0, 0.0]]
    ring = []
    for i in range(1, nx):
        ring.append(len(pts))
        for j in range(nphi):
            f = 2 * math.pi * j / nphi
            pts.append([xs[i], rs[i] * math.cos(f), rs[i] * math.sin(f)])
    pts.append([xs[-1], 0.0, 0.0])
    tail = len(pts) - 1
    tris = [[0, ring[0] + j, ring[0] + (j + 1) % nphi] for j in range(nphi)]
    for a, b in zip(ring[:-1], ring[1:]):
        for j in range(nphi):
            j1 = (j + 1) % nphi
            tris += [[a + j, b + j1, a + j1], [a + j, b + j, b + j1]]
    tris += [[ring[-1] + j, tail, ring[-1] + (j + 1) % nphi] for j in range(nphi)]
    p, tr = np.asarray(pts), np.asarray(tris)
    v = np.einsum("ij,ij->", p[tr[:, 0]], np.cross(p[tr[:, 1]], p[tr[:, 2]]))
    return (p, tr) if v > 0 else (p, tr[:, ::-1])
