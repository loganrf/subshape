"""The ``subshape`` command line (phase S1: hull generator, submerged hydrostatics, depth budget)."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import asdict
from pathlib import Path

from . import __version__


def _range(text: str) -> list[float]:
    """``a:b:step`` (inclusive) or ``a,b,c``."""
    if ":" in text:
        a, b, step = (float(v) for v in text.split(":"))
        n = int(round((b - a) / step))
        return [round(a + i * step, 9) for i in range(n + 1)]
    return [float(v) for v in text.split(",") if v.strip()]


def _dump(path: str | None, data) -> None:
    text = json.dumps(data, indent=1, default=float)
    if path:
        Path(path).write_text(text)
    else:
        print(text)


def _water(text: str | None):
    from .water import Water, water

    if text and "," in text:
        s, t = (float(v) for v in text.split(","))
        return Water(f"S {s:g} g/kg, T {t:g} °C", s, t)
    return water(text or "seawater")


def _frame(args):
    from marinekit.frame import AxisMap

    if not args.origin:
        return None
    return AxisMap(origin=[float(v) for v in args.origin.split(",")], forward=args.forward, up=args.up)


def _open(design: str, extra=()):
    from marinekit.cad import Cad

    folders = {str(Path(design).resolve().parent), str(Path.cwd())} | {str(Path(p).resolve().parent) for p in extra if p}
    return Cad.headless(design=design, allow_paths=sorted(folders))


def _band(text: str) -> tuple[float, float]:
    lo, hi = (float(v) for v in text.split(","))
    return lo, hi


def cmd_myring(args) -> int:
    from marinekit.cad import Cad

    from .myring import REMUS, Fins, Myring, make_fins, make_hull

    p = dict(REMUS)
    for k in ("a", "b", "c", "d", "n"):
        if getattr(args, k) is not None:
            p[k] = getattr(args, k)
    if args.theta is not None:
        p["theta"] = math.radians(args.theta)
    hull = Myring(**p)
    design = args.design if args.design and Path(args.design).exists() else None
    folders = sorted({str(Path(args.save).resolve().parent), str(Path.cwd())})
    with Cad.headless(design=design, allow_paths=folders) as cad:
        out = {"hull": make_hull(cad, hull, name=args.name)}
        if args.fins:
            spec = json.loads(Path(args.fins).read_text()) if Path(args.fins).exists() else json.loads(args.fins)
            out["fins"] = make_fins(cad, Fins(**spec), hull_body=args.name, radius_at_x=hull.radius_at_x)
        cad.save(Path(args.save).resolve())
    _dump(args.out, out)
    h = out["hull"]
    print(f"hull {h['length']:.3f} m, volume {h['volume'] * 1e3:.3f} L, LCB {h['lcb']:.3f} m from the aft end",
          file=sys.stderr)
    return 0


def _read(cad, args):
    from . import assembly

    roles = json.loads(Path(args.roles).read_text()) if args.roles else None
    return assembly.read(cad, frame=_frame(args), roles=roles)


def cmd_hydro(args) -> int:
    from .hydro import submerged

    w = _water(args.water)
    with _open(args.design, [args.out]) as cad:
        d = _read(cad, args)
    rho = w.density(args.depth)
    s = submerged(d.volumes, d.masses, rho, band=_band(args.band), foam_density=args.foam_density)
    out = {"water": w.as_dict(), "depth": args.depth, **s.as_dict(), "axis_z": d.axis_z,
           "design": d.as_dict(), "warnings": d.warnings + s.warnings}
    _dump(args.out, out)
    print(f"∇ {s.volume * 1e3:.3f} L, mass {s.mass:.3f} kg, net {s.net_kg:+.3f} kg ({s.net_pct:+.2f} %), "
          f"BG {s.bg * 1e3:.1f} mm, heel {s.heel:+.2f}°, trim {s.trim:+.2f}°", file=sys.stderr)
    for wn in out["warnings"]:
        print(f"  warning: {wn}", file=sys.stderr)
    return 0 if s.stable else 1


def cmd_depth(args) -> int:
    from .hydro import depth_budget

    depths = _range(args.depths)
    waters = [_water(x) for x in (args.water or ["fresh", "seawater"])]
    with _open(args.design, [args.out]) as cad:
        d = _read(cad, args)
    rows = []
    for w in waters:
        for r in depth_budget(d.volumes, d.masses, w, depths, rated_depth=args.rated):
            rows.append({"water": w.name, **asdict(r)})
    if args.out and args.out.endswith(".csv"):
        with open(args.out, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
    else:
        _dump(args.out, {"rows": rows, "warnings": d.warnings})
    for r in rows:
        print(f"  {r['water']:12} {r['depth']:8.1f} m  ρ {r['density']:8.3f}  net {r['net_kg']:+8.3f} kg "
              f"({r['net_pct']:+6.2f} %)  trim {r['trim']:+6.2f}°", file=sys.stderr)
    return 0


def cmd_water(args) -> int:
    w = _water(args.water)
    rows = [{"depth": h, "pressure": w.pressure(h), "density": w.density(h)} for h in _range(args.depths)]
    _dump(args.out, {"water": w.as_dict(), "rows": rows})
    return 0


def _common(q, many: bool = False) -> None:
    q.add_argument("design", help="SolidCraft design file")
    if many:
        q.add_argument("--water", action="append",
                       help="fresh, seawater, or S,T (g/kg, °C); more than once for more cases; default fresh and seawater")
    else:
        q.add_argument("--water", help="fresh, seawater, or S,T (g/kg, °C); default seawater")
    q.add_argument("--roles", help="JSON file: component name → role, in place of the properties")
    q.add_argument("--origin", help="x,y,z (mm): the model point of the frame origin; default from the extents")
    q.add_argument("--forward", default="+X")
    q.add_argument("--up", default="+Z")
    q.add_argument("--out", help="output file (JSON; .csv for depth)")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="subshape", description="Naval architecture of submerged craft.")
    ap.add_argument("--version", action="version", version=f"subshape {__version__}")
    sub = ap.add_subparsers(dest="cmd")

    q = sub.add_parser("myring", help="make a Myring hull, and fins, in a new or existing design (UW-01 to UW-03)")
    q.add_argument("--design", help="existing design to add to")
    q.add_argument("--save", required=True, help="design file to write")
    for k, h in (("a", "nose length"), ("b", "mid-body length"), ("c", "tail length"), ("d", "diameter")):
        q.add_argument(f"--{k}", type=float, help=f"{h}, mm (default REMUS 100)")
    q.add_argument("--n", type=float, help="nose index (default 2)")
    q.add_argument("--theta", type=float, help="tail half-angle, degrees (default 25)")
    q.add_argument("--name", default="Hull")
    q.add_argument("--fins", help="JSON (text or file): span, root_chord, tip_chord, x, sweep, thickness, layout")
    q.add_argument("--out", help="JSON result")
    q.set_defaults(fn=cmd_myring)

    q = sub.add_parser("hydro", help="submerged hydrostatics: net buoyancy, BG, rest heel and trim (UW-10 to UW-15)")
    _common(q)
    q.add_argument("--depth", type=float, default=0.0, help="depth for the water density, m")
    q.add_argument("--band", default="0,2", help="net buoyancy band, percent of the mass (default 0,2)")
    q.add_argument("--foam-density", type=float, default=400.0, help="foam density for the advice, kg/m³")
    q.set_defaults(fn=cmd_hydro)

    q = sub.add_parser("depth", help="net buoyancy, heel and trim against depth (UW-20 to UW-24)")
    _common(q, many=True)
    q.add_argument("--depths", default="0:100:10", help="a:b:step or a,b,c (m)")
    q.add_argument("--rated", type=float, help="rated depth for foam uptake, m (default: the deepest)")
    q.set_defaults(fn=cmd_depth)

    q = sub.add_parser("water", help="pressure and density against depth for a water case (UW-21)")
    q.add_argument("--water", help="fresh, seawater, or S,T")
    q.add_argument("--depths", default="0:1000:100")
    q.add_argument("--out")
    q.set_defaults(fn=cmd_water)

    args = ap.parse_args(argv)
    if not getattr(args, "fn", None):
        ap.print_help()
        return 0
    return args.fn(args)


if __name__ == "__main__":
    raise SystemExit(main())
