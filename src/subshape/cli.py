"""The ``subshape`` command line (S1: hull generator, submerged hydrostatics, depth budget; S2: drag,
speed and endurance; later phases add their commands)."""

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


def _drag_model(cad, args):
    from .drag import DragModel

    d = _read(cad, args)
    m = DragModel.from_design(d, margin_pct=args.margin, cdc_hull=args.cdc_hull, cdc_fin=args.cdc_fin)
    cfd = _cfd(args)
    if cfd and cfd.get("form_factor"):
        m.cfd_form_factor = float(cfd["form_factor"])
    return d, m


def _cfd(args) -> dict | None:
    """The derivatives of a cfd-import result (UW-52), when --cfd gives one."""
    path = getattr(args, "cfd", None)
    if not path:
        return None
    data = json.loads(Path(path).read_text())
    return data.get("derivatives", data)


def cmd_drag(args) -> int:
    w = _water(args.water)
    with _open(args.design, [args.out]) as cad:
        d, m = _drag_model(cad, args)
    rows = [p.as_dict() for p in m.table(_range(args.speeds), w, args.depth)]
    cross = [m.cross_flow(v, w, args.depth) for v in _range(args.cross_speeds)]
    _dump(args.out, {"water": w.as_dict(), "depth": args.depth, "model": m.as_dict(), "rows": rows,
                     "cross_flow": cross, "warnings": d.warnings + m.warnings})
    for r in rows:
        print(f"  {r['speed']:6.2f} m/s  R {r['total']:9.3f} N  PE {r['power']:9.2f} W  "
              f"C_D(Af) {r['cd_frontal']:.4f}", file=sys.stderr)
    for wn in d.warnings + m.warnings:
        print(f"  warning: {wn}", file=sys.stderr)
    return 0


def _thruster(args):
    from marinekit.thruster import Thruster

    from .performance import T200_V_MAX, t200, t200_csv

    src = args.thruster
    v_max = args.v_max or T200_V_MAX
    if src.lower().startswith("t200"):
        volts = int(src.lower().removeprefix("t200").strip("-_v ") or 16)
        return Thruster.from_csv(t200_csv(volts), v_max=v_max, count=args.count, voltage=float(volts))
    if not args.v_max:
        raise SystemExit("--v-max (kn) is needed for a thruster CSV")
    return Thruster.from_csv(Path(src).read_text(), v_max=v_max, count=args.count, voltage=args.thruster_voltage)


def cmd_performance(args) -> int:
    from marinekit.energy import Battery

    from .performance import performance

    w = _water(args.water)
    th = _thruster(args)
    bat = Battery(energy=args.battery_kwh, voltage=args.voltage, chemistry=args.chemistry, dod=args.dod,
                  reserve=args.reserve)
    with _open(args.design, [args.out]) as cad:
        d, m = _drag_model(cad, args)
    pf = performance(m, th, bat, w, _range(args.speeds), depth=args.depth, hotel_w=args.hotel, w=args.wake,
                     t=args.thrust_deduction)
    _dump(args.out, {"water": w.as_dict(), "depth": args.depth, "model": m.as_dict(), **pf.as_dict(),
                     "warnings": d.warnings + m.warnings})
    for r in pf.rows:
        e = "cannot" if r.power is None else f"{r.p_draw:8.1f} W  {r.endurance_h:7.2f} h  {r.range_km:7.1f} km"
        print(f"  {r.speed:5.2f} m/s  R {r.drag:8.3f} N  {e}", file=sys.stderr)
    if pf.best:
        print(f"  least energy per km: {pf.best['speed']:.2f} m/s, {pf.best['range_km']:.1f} km", file=sys.stderr)
    return 0


def cmd_dof(args) -> int:
    from .dof import from_design

    w = _water(args.water)
    with _open(args.design, [args.out, args.yaml]) as cad:
        d = _read(cad, args)
        m = from_design(cad, d, w, depth=args.depth, speed=args.speed, origin=args.ref, panels=args.panels,
                        margin_pct=args.margin, cfd=_cfd(args))
    _dump(args.out, m.as_dict())
    if args.yaml:
        Path(args.yaml).write_text(m.to_yaml() + "\n")
    c = m.coefficients
    print(f"  mass {m.mass:.3f} kg, W {m.weight:.2f} N, B {m.buoyancy:.2f} N, {m.hull['panels']} panels", file=sys.stderr)
    print(f"  X_udot {c['X_udot']:.3f} kg, Y_vdot {c['Y_vdot']:.3f} kg, Z_wdot {c['Z_wdot']:.3f} kg, "
          f"M_qdot {c['M_qdot']:.4f} kg·m², N_rdot {c['N_rdot']:.4f} kg·m²", file=sys.stderr)
    for n in m.notes:
        print(f"  note: {n}", file=sys.stderr)
    return 0


def cmd_allocation(args) -> int:
    from .allocation import Tether, from_design, hold_current
    from .drag import DragModel

    w = _water(args.water)
    th = _thruster(args)
    src = args.thruster if args.thruster in ("t200-16", "t200-20") else "csv"
    cd = {"surge": args.cd_surge, "sway": args.cd_sway, "heave": args.cd_heave}
    with _open(args.design, [args.out]) as cad:
        d = _read(cad, args)
        a = from_design(cad, d, w, depth=args.depth, origin=args.ref, thruster=th, thruster_source=src,
                        margin_pct=args.margin, cd_area=cd, dofs=args.dofs)
    out = {"water": w.as_dict(), "depth": args.depth, **a.as_dict()}
    if args.tether:
        dia, length = (float(v) for v in args.tether.split(","))
        te = Tether(dia * 1e-3, length)
        out["tether"] = {"diameter_mm": dia, "length_m": length, "cn": te.cn,
                         **te.drag(args.current, w, args.depth)}
        try:
            out["tether"]["hold"] = hold_current(a, te, DragModel.from_design(d, margin_pct=args.margin), w, args.depth)
        except ValueError as e:
            a.warnings.append(f"no hold current: {e}")
    _dump(args.out, out)
    for x in a.limits:
        unit = "N·m" if x["dof"] in "KMN" else "N"
        print(f"  {x['dof']}{'+' if x['sign'] > 0 else '-'} {x['value']:9.3f} {unit}", file=sys.stderr)
    for s in a.speeds:
        print(f"  {s['direction']}{'+' if s['sign'] > 0 else '-'} {s['speed']:6.3f} m/s", file=sys.stderr)
    if "tether" in out:
        tt = out["tether"]
        print(f"  tether drag {tt['drag']:.2f} N at {tt['current']:.2f} m/s, {tt['load_at_craft']:.2f} N at the craft",
              file=sys.stderr)
        if "hold" in tt:
            print(f"  the craft holds a current of {tt['hold']['current']:.2f} m/s", file=sys.stderr)
    for n in a.warnings:
        print(f"  note: {n}", file=sys.stderr)
    return 0


def cmd_housing(args) -> int:
    from .housing import from_design

    w = _water(args.water)
    with _open(args.design, [args.out]) as cad:
        d = _read(cad, args)
    r = from_design(d, w, args.depth, safety=args.safety)
    _dump(args.out, r)
    for h in r["housings"]:
        ad = h["allowable_depth"]
        print(f"  {h['name']} ({h['kind']}): {h['governing']}; P_all {h['allowable'] / 1e6:.3f} MPa; allowable depth "
              f"{'over 6500' if ad is None else f'{ad:.1f}'} m; {'OK' if h['ok'] else 'NOT OK'} at {args.depth:g} m",
              file=sys.stderr)
    for n in r["warnings"]:
        print(f"  note: {n}", file=sys.stderr)
    return 0


def cmd_cfd_case(args) -> int:
    from . import cfd

    w = _water(args.water)
    angles = [[float(x) for x in a.split(",")] for a in (args.angle or [])]
    with _open(args.design, [args.folder]) as cad:
        d = _read(cad, args)
        s, stl = cfd.setup_from_design(cad, d, w, args.depth, _range(args.speeds), angles, name=Path(args.folder).name,
                                       design_speed=args.design_speed, cells=args.cells, iterations=args.iterations,
                                       processors=args.processors, mesh_study=args.mesh_study)
    files = cfd.write_case(args.folder, cfd.case_files(s, stl))
    print(f"  wrote {len(files)} files to {args.folder}: L {s.L:.4f} m, S {s.S:.4f} m², ρ {s.rho:.3f} kg/m³", file=sys.stderr)
    return 0


def cmd_cfd_import(args) -> int:
    from . import cfd

    r = cfd.read_results(args.folder)
    _dump(args.out, r)
    for x in r["runs"]:
        print(f"  {x['dir']}: drag {x['drag']:.3f} N, C_T {x['CT']:.5f}, 1+k {x['form_factor']:.3f}, "
              f"Z {x['fossen']['Z']:+.3f} N, M {x['fossen']['M']:+.3f} N·m", file=sys.stderr)
    dv = r["derivatives"]
    print("  " + ", ".join(f"{k} {v:.4g}" for k, v in dv.items() if isinstance(v, float)), file=sys.stderr)
    if r["mesh_study"]:
        ms = r["mesh_study"]
        print(f"  mesh study: R {ms['R']}, {ms['kind']}", file=sys.stderr)
    for n in r["notes"]:
        print(f"  note: {n}", file=sys.stderr)
    return 0 if r["runs"] else 1


def cmd_ballast(args) -> int:
    from . import ballast

    w = _water(args.water)
    data = json.loads(Path(args.loading).read_text())
    rho = w.density(args.depth)
    names = [args.condition] if args.condition else [c["name"] for c in data.get("conditions", [])]
    with _open(args.design, [args.out, args.loading]) as cad:
        d = _read(cad, args)
        out: dict = {"water": w.as_dict(), "density": rho, "design": d.as_dict(), "warnings": list(d.warnings)}
        poly = ballast.equilibrium_polygon(cad, d, data, rho, names, x_ref=args.x_ref)
        out.update(states=poly["states"], polygon=poly["polygon"])
        out["warnings"] += poly["warnings"]
        has_main = any(ballast.kind_of(t) == "main" for t in data.get("tanks", []))
        if has_main and not args.no_diving:
            out["diving"] = {n: ballast.diving(cad, d, data, n, rho, steps=args.steps) for n in names}
            for r in out["diving"].values():
                out["warnings"] += [f"{r['name']}: {x}" for x in r["warnings"]]
        worst = min(poly["states"], key=lambda s: min(s["gb_roll"], s["gb_pitch"]))["name"]
        out["emergency"] = ballast.emergency_design(cad, d, data, args.condition or worst, rho)
        out["warnings"] += out["emergency"]["warnings"]
        out["surface"] = ballast.surface(cad, d, data, args.condition or names[0], rho, main=0.0, roll_deg=args.roll)
    if args.criteria:
        out["criteria"] = ballast.assess(args.criteria, out, people=args.people, cabin_length=args.cabin,
                                         passenger=args.passenger, alpha_deg=args.alpha, roll_deg=args.roll)
    _dump(args.out, out)
    for p in out["polygon"]["points"]:
        print(f"  {p['name']}: ballast {p['ballast']:+.2f} kg, moment {p['moment']:+.2f} kg·m about x "
              f"{out['polygon']['x_ref']:.3f} m: {'in' if p['inside'] else 'NOT in'} the polygon", file=sys.stderr)
    for s in out["states"]:
        print(f"  {s['name']}: BG {s['bg'] * 1e3:.1f} mm, with free surface roll {s['gb_roll'] * 1e3:.1f} mm, "
              f"pitch {s['gb_pitch'] * 1e3:.1f} mm", file=sys.stderr)
    if out["emergency"].get("drop"):
        print(f"  drop weight released: net {out['emergency']['drop']['net_kg']:+.2f} kg", file=sys.stderr)
    for e in out["emergency"]["flooded"]:
        print(f"  {e['name']}: net {e['net_kg']:+.2f} kg; with the drop weight released {e['after_drop']['net_kg']:+.2f} kg",
              file=sys.stderr)
    if "criteria" in out:
        for c in out["criteria"]["checks"]:
            print(f"  {c['id']}: {c['result']}", file=sys.stderr)
    for n in out["warnings"]:
        print(f"  note: {n}", file=sys.stderr)
    return 0 if out.get("criteria", {}).get("ok", True) else 1


def _drag_args(q) -> None:
    q.add_argument("--cfd", help="a cfd-import result (JSON): its form factor replaces Hoerner's (UW-52)")
    q.add_argument("--depth", type=float, default=0.0, help="depth for the water density, m")
    q.add_argument("--margin", type=float, default=0.0, help="drag margin, percent (UW-33)")
    q.add_argument("--cdc-hull", type=float, default=1.1, help="hull cross-flow drag coefficient")
    q.add_argument("--cdc-fin", type=float, default=0.56, help="fin cross-flow drag coefficient")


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

    q = sub.add_parser("drag", help="drag against speed, and sway and heave drag (UW-30 to UW-34)")
    _common(q)
    _drag_args(q)
    q.add_argument("--speeds", default="0.25:3:0.25", help="a:b:step or a,b,c (m/s)")
    q.add_argument("--cross-speeds", default="0.25:1:0.25", help="sway and heave speeds (m/s)")
    q.set_defaults(fn=cmd_drag)

    q = sub.add_parser("performance", help="speed, power, endurance and range (UW-40 to UW-45)")
    _common(q)
    _drag_args(q)
    q.add_argument("--speeds", default="0.25:3:0.25", help="a:b:step or a,b,c (m/s)")
    q.add_argument("--thruster", default="t200-16", help="t200-16, t200-20, or a CSV file (power_w, thrust_kgf or thrust_n, rpm)")
    q.add_argument("--count", type=int, default=1, help="thrusters that push forward")
    q.add_argument("--v-max", type=float, help="kn, advance speed of zero thrust at full power (default 7.5 for the T200)")
    q.add_argument("--thruster-voltage", type=float, help="V of a thruster CSV (for the note)")
    q.add_argument("--battery-kwh", type=float, required=True)
    q.add_argument("--voltage", type=float, default=14.8)
    q.add_argument("--chemistry", default="nmc", help="lfp, nmc or lead")
    q.add_argument("--dod", type=float, help="usable depth of discharge, percent (default from the chemistry)")
    q.add_argument("--reserve", type=float, default=10.0, help="energy kept back, percent")
    q.add_argument("--hotel", type=float, default=0.0, help="hotel load (electronics, sensors), W")
    q.add_argument("--wake", type=float, default=0.0, help="wake fraction w")
    q.add_argument("--thrust-deduction", type=float, default=0.0, help="thrust deduction t")
    q.set_defaults(fn=cmd_performance)

    q = sub.add_parser("dof", help="6-DOF model in the Fossen form: M_RB, M_A, damping, lift (UW-60 to UW-64)")
    _common(q)
    q.add_argument("--depth", type=float, default=0.0)
    q.add_argument("--speed", type=float, default=1.5, help="reference speed for X_u|u|, m/s")
    q.add_argument("--ref", dest="ref", default="cb", choices=["cb", "cg"], help="origin of the body frame: centre of buoyancy or of gravity")
    q.add_argument("--panels", type=int, default=1500, help="about this many hull panels")
    q.add_argument("--margin", type=float, default=0.0, help="drag margin, percent")
    q.add_argument("--yaml", help="also write the model as YAML")
    q.add_argument("--cfd", help="a cfd-import result (JSON): its form factor and lift derivatives (UW-52)")
    q.set_defaults(fn=cmd_dof)

    q = sub.add_parser("allocation", help="thrust allocation, force in each direction, speeds, tether drag (UW-44, UW-35)")
    _common(q)
    q.add_argument("--depth", type=float, default=0.0)
    q.add_argument("--ref", dest="ref", default="cg", choices=["cg", "cb"], help="moment origin: centre of gravity or of buoyancy")
    q.add_argument("--margin", type=float, default=0.0, help="drag margin, percent")
    q.add_argument("--thruster", default="t200-16", help="the design thruster: t200-16, t200-20, or a CSV file")
    q.add_argument("--count", type=int, default=1, help=argparse.SUPPRESS)
    q.add_argument("--v-max", type=float, help="kn, advance speed of zero thrust (CSV)")
    q.add_argument("--thruster-voltage", type=float, help="V of a thruster CSV (for the note)")
    for k in ("surge", "sway", "heave"):
        q.add_argument(f"--cd-{k}", type=float, help=f"C_D·A (m²) for {k}, in place of the drag model")
    q.add_argument("--dofs", type=int, default=4, choices=[4, 6], help="4: roll and pitch free (stable by BG); 6: all pure")
    q.add_argument("--tether", help="diameter (mm),length in the water (m)")
    q.add_argument("--current", type=float, default=0.5, help="current for the tether drag, m/s")
    q.set_defaults(fn=cmd_allocation)

    q = sub.add_parser("housing", help="pressure housing checks, ABS 2025 Section 6 (UW-80 to UW-84)")
    _common(q)
    q.add_argument("--depth", type=float, default=100.0, help="the depth to check, m")
    q.add_argument("--safety", type=float, default=1.5, help="safety factor for flat plates (not in ABS Section 6)")
    q.set_defaults(fn=cmd_housing)

    q = sub.add_parser("cfd-case", help="a one-phase OpenFOAM case for the hull and fins (UW-50, UW-51, UW-53)")
    _common(q)
    q.add_argument("folder", help="the case folder to write")
    q.add_argument("--depth", type=float, default=0.0, help="depth for the water density, m")
    q.add_argument("--speeds", default="1,1.5,2", help="speeds, m/s (a:b:step or a,b,c)")
    q.add_argument("--angle", action="append", help="alpha,beta (degrees) at the design speed; more than once")
    q.add_argument("--design-speed", type=float, help="m/s, for the angles and the mesh study (default the top speed)")
    q.add_argument("--cells", type=float, default=12.0, help="background cubes per hull length")
    q.add_argument("--iterations", type=int, default=1500)
    q.add_argument("--processors", type=int, default=1)
    q.add_argument("--mesh-study", action="store_true", help="add a coarse and a fine mesh at the design speed")
    q.set_defaults(fn=cmd_cfd_case)

    q = sub.add_parser("cfd-import", help="forces, form factor and lift derivatives of a CFD case (UW-52, UW-53)")
    q.add_argument("folder")
    q.add_argument("--out", help="JSON result (give it to drag, performance and dof with --cfd)")
    q.set_defaults(fn=cmd_cfd_import)

    q = sub.add_parser("ballast", help="tanks, equilibrium polygon, diving GM, drop weight, flooding, criteria (UW-70 to UW-76)")
    _common(q)
    q.add_argument("loading", help="loading JSON: items, tanks (with kind), conditions, compartments, downflooding")
    q.add_argument("--condition", help="one condition (default: all)")
    q.add_argument("--depth", type=float, default=0.0, help="depth for the water density, m")
    q.add_argument("--x-ref", type=float, help="the station (m) for the moments; default the mean x of B")
    q.add_argument("--steps", type=int, default=10, help="steps of main tank fill for the diving curve")
    q.add_argument("--no-diving", action="store_true", help="no diving curve (it floats the craft at each step)")
    q.add_argument("--criteria", help="abs-submersible, abs-auv, or a JSON file (UW-75, UW-76)")
    q.add_argument("--people", type=int, default=0, help="people on board, for ABS 11/31.9")
    q.add_argument("--cabin", type=float, default=0.0, help="interior length of the main cabin, m (ABS 11/31.9)")
    q.add_argument("--passenger", action="store_true", help="passenger submersible: 72.5 kg a person")
    q.add_argument("--alpha", type=float, default=25.0, help="the largest safe trim angle, degrees (ABS 11/31.9)")
    q.add_argument("--roll", type=float, help="the roll (degrees) in the design sea state, for ABS 11/31.7")
    q.set_defaults(fn=cmd_ballast)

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
