"""Added mass of a closed body in an infinite fluid: a low-order source panel method (Hess and
Smith 1964) (spec UW-61). The functions here make no SolidCraft calls.

Method
------
Flat triangles with a constant source strength σ_j, collocation at the centroids, outward normals.
The potential of panel j at x is φ = −σ_j/(4π) ∫ dS/r, so that the velocity on the outside of a
panel is σ/2 in the normal direction plus the field of the other panels.

For each of the 6 rigid-body motions k (unit translations, unit rotations about the origin) the
normal velocity on the body is n_k = n (translations) or r × n (rotations), and

    σ_i/2 + Σ_{j≠i} σ_j ∂G_ij/∂n_i = n_k,i,      φ_k,i = Σ_j σ_j G_ij,
    A_jk = −ρ Σ_i φ_k,i n_j,i A_i.

Integrals over a panel: the 1-point (centroid) rule for a far panel; the panel cut into 4ⁿ equal
triangles for a near one; for the potential of a panel at its own centroid, the exact integral
of 1/r over a flat triangle from a point in its plane (Σ over the edges of d·ln((ra+rb+l)/(ra+rb−l))).

The matrix is symmetric in theory; the result is made symmetric (½(A + Aᵀ)).

Units: m, kg (ρ in kg/m³); the 6 × 6 matrix in kg, kg·m and kg·m².
"""

from __future__ import annotations

import math

import numpy as np

#: A panel nearer than NEAR × its size (√area) is integrated with sub-triangles.
NEAR = 4.0
#: Levels of sub-division for a near panel (4^LEVELS sub-triangles).
LEVELS = 2


def _subdivide(tri: np.ndarray, levels: int) -> np.ndarray:
    """(n, 3, 3) triangles → (n·4^levels, 3, 3)."""
    for _ in range(levels):
        a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
        ab, bc, ca = (a + b) / 2, (b + c) / 2, (c + a) / 2
        tri = np.concatenate([np.stack([a, ab, ca], 1), np.stack([ab, b, bc], 1),
                              np.stack([ca, bc, c], 1), np.stack([ab, bc, ca], 1)])
    return tri


def _self_potential(tri: np.ndarray) -> np.ndarray:
    """∫ dS/r over each flat triangle from its own centroid (exact)."""
    c = tri.mean(axis=1)
    out = np.zeros(len(tri))
    for k in range(3):
        a, b = tri[:, k], tri[:, (k + 1) % 3]
        ra = np.linalg.norm(a - c, axis=1)
        rb = np.linalg.norm(b - c, axis=1)
        e = b - a
        length = np.linalg.norm(e, axis=1)
        # Distance from the centroid to the edge line (the centroid is inside: positive).
        t = np.einsum("ij,ij->i", c - a, e) / length ** 2
        d = np.linalg.norm(c - (a + t[:, None] * e), axis=1)
        out += d * np.log((ra + rb + length) / (ra + rb - length))
    return out


def geometry(points: np.ndarray, triangles: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Triangles (n, 3, 3), centroids, unit normals and areas. Degenerate triangles are dropped."""
    tri = np.asarray(points, dtype=float)[np.asarray(triangles, dtype=int)]
    cr = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    area2 = np.linalg.norm(cr, axis=1)
    keep = area2 > 1e-14 * max(area2.max(), 1e-300)
    tri, cr, area2 = tri[keep], cr[keep], area2[keep]
    return tri, tri.mean(axis=1), cr / area2[:, None], area2 / 2


def influence(tri: np.ndarray, c: np.ndarray, n: np.ndarray, area: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """G (potential, with σ = 1) and K (normal velocity at the collocation points)."""
    m = len(tri)
    d = c[:, None, :] - c[None, :, :]                     # x_i − ξ_j
    r = np.linalg.norm(d, axis=2)
    np.fill_diagonal(r, 1.0)
    G = -area[None, :] / (4 * math.pi * r)
    K = area[None, :] * np.einsum("ijk,ik->ij", d, n) / (4 * math.pi * r ** 3)
    size = np.sqrt(area)
    near = (r < NEAR * size[None, :])
    np.fill_diagonal(near, False)
    sub = _subdivide(tri, LEVELS)                           # (4^L · m, 3, 3), panel j at j + q·m
    q = 4 ** LEVELS
    sc = sub.mean(axis=1).reshape(q, m, 3)
    sa = (area / q)
    for i, j in zip(*np.nonzero(near)):
        dd = c[i] - sc[:, j]
        rr = np.linalg.norm(dd, axis=1)
        G[i, j] = -sa[j] * np.sum(1 / rr) / (4 * math.pi)
        K[i, j] = sa[j] * np.sum(dd @ n[i] / rr ** 3) / (4 * math.pi)
    G[np.arange(m), np.arange(m)] = -_self_potential(tri) / (4 * math.pi)
    K[np.arange(m), np.arange(m)] = 0.5
    return G, K


def added_mass(points, triangles, rho: float, origin=(0.0, 0.0, 0.0)) -> np.ndarray:
    """The 6 × 6 added-mass matrix of a closed body (outward normals) about ``origin``."""
    tri, c, n, area = geometry(points, triangles)
    if len(tri) < 20:
        raise ValueError("the mesh has too few panels")
    vol = float(np.sum(np.einsum("ij,ij->i", c, n) * area) / 3)
    if vol < 0:
        n = -n
        tri = tri[:, ::-1]
    G, K = influence(tri, c, n, area)
    rr = c - np.asarray(origin, dtype=float)
    rhs = np.concatenate([n, np.cross(rr, n)], axis=1)     # (m, 6)
    sigma = np.linalg.solve(K, rhs)
    phi = G @ sigma
    A = -rho * (rhs * area[:, None]).T @ phi
    return 0.5 * (A + A.T)


def volume(points, triangles) -> float:
    tri, c, n, area = geometry(points, triangles)
    return abs(float(np.sum(np.einsum("ij,ij->i", c, n) * area) / 3))


# -- test shapes --------------------------------------------------------------------------------

def ellipsoid_mesh(a: float, b: float, c: float, n_theta: int = 24, n_phi: int = 48) -> tuple[np.ndarray, np.ndarray]:
    """A closed triangle mesh of an ellipsoid (semi-axes a, b, c on x, y, z), outward normals.
    The rings are at equal steps of the angle from the x axis, which puts more panels at the ends."""
    pts = [[a, 0.0, 0.0]]
    for i in range(1, n_theta):
        t = math.pi * i / n_theta
        for k in range(n_phi):
            p = 2 * math.pi * k / n_phi
            pts.append([a * math.cos(t), b * math.sin(t) * math.cos(p), c * math.sin(t) * math.sin(p)])
    pts.append([-a, 0.0, 0.0])
    tris = []
    ring = lambda i, k: 1 + (i - 1) * n_phi + k % n_phi
    for k in range(n_phi):
        tris.append([0, ring(1, k), ring(1, k + 1)])
    for i in range(1, n_theta - 1):
        for k in range(n_phi):
            p00, p01, p10, p11 = ring(i, k), ring(i, k + 1), ring(i + 1, k), ring(i + 1, k + 1)
            tris.append([p00, p10, p11])
            tris.append([p00, p11, p01])
    last = len(pts) - 1
    for k in range(n_phi):
        tris.append([last, ring(n_theta - 1, k + 1), ring(n_theta - 1, k)])
    pts, tris = np.array(pts), np.array(tris)
    if volume(pts, tris) > 0:
        tri, c_, n_, ar = geometry(pts, tris)
        if np.sum(np.einsum("ij,ij->i", c_, n_) * ar) < 0:
            tris = tris[:, ::-1]
    return pts, tris


def refine(points, triangles, h: float, max_panels: int = 6000) -> tuple[np.ndarray, np.ndarray]:
    """Splits each triangle at the middle of its longest edge until no edge is longer than ``h``.
    A CAD mesh has long thin triangles on cylinders and cones; panels need a near-equal size. The
    new mesh need not be conforming (constant-source panels do not need it)."""
    tri = list(np.asarray(points, dtype=float)[np.asarray(triangles, dtype=int)])
    out = []
    while tri:
        t = tri.pop()
        e = [np.linalg.norm(t[(k + 1) % 3] - t[k]) for k in range(3)]
        k = int(np.argmax(e))
        if e[k] <= h:
            out.append(t)
            continue
        a, b, c = t[k], t[(k + 1) % 3], t[(k + 2) % 3]
        m = (a + b) / 2
        tri.append(np.array([a, m, c]))
        tri.append(np.array([m, b, c]))
        if len(out) + len(tri) > max_panels:
            raise ValueError(f"more than {max_panels} panels: use a larger panel size")
    arr = np.array(out)
    return arr.reshape(-1, 3), np.arange(3 * len(arr)).reshape(-1, 3)


def panel_size(area: float, panels: int) -> float:
    """The edge length h that gives about ``panels`` panels of near-equal size on ``area``."""
    # Longest-edge splits leave triangles smaller than h: the factor brings the count near ``panels``.
    return math.sqrt(4 * area / (math.sqrt(3) * panels)) * 1.8
