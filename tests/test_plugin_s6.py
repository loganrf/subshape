"""S6: the plugin entry housing (ABS 2025 Section 6) against the Python package."""

from __future__ import annotations

from pathlib import Path

import pytest

from subshape import assembly, housing
from subshape.water import SEAWATER

from conftest import component

PKG = Path(__file__).resolve().parents[1] / "plugin" / "subshape"
if not (PKG / "subshape.wasm").exists():
    pytest.skip("the plugin is not built (plugin/build.sh)", allow_module_level=True)


def entry(cad, which, **params):
    approval = cad.call("plugin.inspect", path=str(PKG))["approval"]
    r = cad.call("plugin.run", path=str(PKG), approval=approval, entry=which, params=params)
    return r.get("result", r)


def test_housing_matches_python(cad):
    component(cad, "Shell", {"subshape.role": "envelope", "subshape.housing": "cylinder", "subshape.wall_mm": "4",
                             "subshape.material": "al6061-t6", "subshape.frame_spacing_mm": "75",
                             "subshape.frame_web_mm": "5", "subshape.frame_depth_mm": "8", "subshape.frame_side": "internal"},
              lambda c: c.box("Can", 300, 100, 100, [0, -50, -50]))
    component(cad, "Cap", {"subshape.role": "solid", "subshape.housing": "plate", "subshape.material": "custom",
                           "subshape.yield_mpa": "240", "subshape.e_gpa": "70", "subshape.nu": "0.33", "subshape.edge": "simple"},
              lambda c: c.box("Lid", 12, 100, 100, [300, -50, -50]))
    r = entry(cad, "housing", water="seawater", depth=300, safety=1.8, note=True)
    py = housing.from_design(assembly.read(cad), SEAWATER, 300, safety=1.8)
    assert [h["name"] for h in r["housings"]] == [h["name"] for h in py["housings"]] == ["Can", "Lid"]
    for a, b in zip(r["housings"], py["housings"]):
        assert a["governing"] == b["governing"]
        assert a["allowable"] == pytest.approx(b["allowable"], rel=1e-9)
        assert len(a["modes"]) == len(b["modes"])
        for x, y in zip(a["modes"], b["modes"]):
            assert x["clause"] == y["clause"] and x["limit"] == pytest.approx(y["limit"], rel=1e-9)
        assert [q["ok"] for q in a["requirements"]] == [q["ok"] for q in b["requirements"]]
        assert a["allowable_depth"] == pytest.approx(b["allowable_depth"], rel=1e-4)
        assert a["ok"] == b["ok"]
        assert a["housing"]["wall"] == pytest.approx(b["housing"]["wall"], rel=1e-9)
    assert r["governing"] == py["governing"]
    doc = cad.call("storage.get", plugin="subshape")["document"]
    assert doc["housing"]["safety"] == 1.8
