"""Makes docs/img/workshop-cover.png (1600 x 1200, 4:3), the Workshop cover of Subshape: the
profile of a Myring hull of revolution (the REMUS parameters of Prestero 2001, as a shape only).

    pip install matplotlib && python docs/img/make_workshop_cover.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# Myring parameters, in units of a 100-unit hull (a, b, c, n, theta, d).
a, b, c, n, theta = 15.0, 55.0, 30.0, 2.0, np.radians(25.0)
d = 100.0 / 8.09


def radius(x):
    if x <= a:
        return d / 2 * (1 - ((x - a) / a) ** 2) ** (1 / n)
    if x <= a + b:
        return d / 2
    t = x - a - b
    return d / 2 - (3 * d / (2 * c**2) - np.tan(theta) / c) * t**2 + (d / c**3 - np.tan(theta) / c**2) * t**3


x = np.linspace(0, a + b + c, 600)
r = np.array([radius(v) for v in x])
fig = plt.figure(figsize=(8, 6), dpi=200)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_facecolor("#0e2a47")
fig.patch.set_facecolor("#0e2a47")
ax.fill_between(x, -r, r, color="#e2e8ef", lw=0)
ax.plot(x, r, color="#ffffff", lw=1.5)
ax.plot(x, -r, color="#ffffff", lw=1.5)
for xf in (92.0,):
    ax.plot([xf, xf + 6], [radius(xf), radius(xf) + 9], color="#9fc3e6", lw=6, solid_capstyle="round")
    ax.plot([xf, xf + 6], [-radius(xf), -radius(xf) - 9], color="#9fc3e6", lw=6, solid_capstyle="round")
ax.plot([46, 46], [-d / 2, d / 2], color="#236ead", lw=1, ls="--")
ax.plot(46.0, 0.0, "o", color="#236ead", ms=8)
ax.text(47.5, 0.8, "B", color="#236ead", fontsize=16)
ax.plot(46.0, -1.6, "o", color="#c0392b", ms=8)
ax.text(47.5, -3.6, "G", color="#c0392b", fontsize=16)
ax.text(50, 30, "Subshape", color="#ffffff", fontsize=44, ha="center", va="center", weight="bold")
ax.text(50, -27, "Naval architecture of submerged craft for SolidCraft", color="#cfe0f2", fontsize=17, ha="center")
ax.set_xlim(-8, 108)
ax.set_ylim(-43.5, 43.5)
ax.axis("off")
out = Path(__file__).with_name("workshop-cover.png")
fig.savefig(out, dpi=200, facecolor=fig.get_facecolor())
print(f"wrote {out}")
