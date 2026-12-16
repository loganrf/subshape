"""The S2 commands end to end on a REMUS hull with fins: drag and performance."""

from __future__ import annotations

import json
import math
import os

import pytest

from subshape.cli import main
from subshape.myring import REMUS, Myring


@pytest.fixture(scope="module")
def design(tmp_path_factory):
    if os.environ.get("SUBSHAPE_SKIP_CAD"):
        pytest.skip("SUBSHAPE_SKIP_CAD is set")
    d = tmp_path_factory.mktemp("s2")
    path = d / "remus.sc"
    fins = json.dumps({"span": 80, "root_chord": 100, "tip_chord": 60, "x": 150, "thickness": 0.12})
    assert main(["myring", "--save", str(path), "--fins", fins]) == 0
    return path


def test_drag_reads_hull_and_fins(design, tmp_path):
    out = tmp_path / "drag.json"
    assert main(["drag", str(design), "--speeds", "1,1.5", "--margin", "5", "--out", str(out)]) == 0
    r = json.loads(out.read_text())
    m = r["model"]
    h = Myring(**REMUS).integrals()
    assert m["hull"]["length"] == pytest.approx(h["length"], rel=1e-6)
    assert m["hull"]["diameter"] == pytest.approx(0.191, rel=1e-6)
    # The fin cuts take a little of the hull surface away and add the slot faces.
    assert m["hull"]["area"] == pytest.approx(h["area"], rel=0.01)
    assert len(m["fins"]) == 4
    for f in m["fins"]:
        assert f["tc"] == pytest.approx(0.12)
        assert f["chord"] == pytest.approx(0.080)
    # Cruciform: two fins in the side view, two in the plan view.
    side = sorted(f["side"] for f in m["fins"])
    plan = sorted(f["plan"] for f in m["fins"])
    assert side[2] > 5 * side[1] and plan[2] > 5 * plan[1]
    assert sum(side) == pytest.approx(sum(plan), rel=0.02)
    assert not r["warnings"] or all("no material" in w for w in r["warnings"])
    a, b = r["rows"]
    assert b["total"] == pytest.approx(1.05 * (b["hull"] + b["fins"]))
    assert 0.12 < a["cd_frontal"] < 0.2
    assert r["cross_flow"][0]["sway"] > 0


def test_performance(design, tmp_path):
    out = tmp_path / "perf.json"
    assert main(["performance", str(design), "--speeds", "0.5:2.5:0.25", "--battery-kwh", "1", "--voltage", "29.6",
                 "--count", "1", "--hotel", "15", "--out", str(out)]) == 0
    r = json.loads(out.read_text())
    assert r["best"] and 0.5 < r["best"]["speed"] < 2.5
    assert [lv["pct"] for lv in r["levels"]] == [10, 25, 50, 75, 100]
    assert all(row["drag"] > 0 for row in r["rows"])
    assert r["thruster"]["voltage"] == 16
