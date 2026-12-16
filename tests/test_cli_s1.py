"""The S1 commands end to end: myring, hydro, depth, water."""

from __future__ import annotations

import json
import os

import pytest

from subshape.cli import main


@pytest.fixture
def design(workdir):
    if os.environ.get("SUBSHAPE_SKIP_CAD"):
        pytest.skip("SUBSHAPE_SKIP_CAD is set")
    path = workdir / "remus.sc"
    fins = json.dumps({"span": 80, "root_chord": 100, "tip_chord": 60, "x": 150, "sweep": 20})
    assert main(["myring", "--save", str(path), "--fins", fins, "--out", str(workdir / "myring.json")]) == 0
    return path


def test_myring_hydro_depth(design, workdir):
    m = json.loads((workdir / "myring.json").read_text())
    assert m["hull"]["length"] == pytest.approx(1.386)
    assert len(m["fins"]["bodies"]) == 4
    # Hull and fins only: the mass is the fins' Default material, so G is on the axis with B
    # and the craft is not stable (exit code 1).
    out = workdir / "hydro.json"
    assert main(["hydro", str(design), "--out", str(out)]) == 1
    h = json.loads(out.read_text())
    assert h["volume"] == pytest.approx(0.0317 + 4 * 4.1e-5, rel=0.01)
    assert h["stable"] is False
    assert any("no material" in w for w in h["warnings"])
    csv_out = workdir / "depth.csv"
    assert main(["depth", str(design), "--depths", "0,500", "--out", str(csv_out)]) == 0
    lines = csv_out.read_text().splitlines()
    assert len(lines) == 1 + 4 and lines[0].startswith("water,depth")


def test_water(workdir, capsys):
    out = workdir / "water.json"
    assert main(["water", "--water", "10,4", "--depths", "0:200:100", "--out", str(out)]) == 0
    w = json.loads(out.read_text())
    assert [r["depth"] for r in w["rows"]] == [0, 100, 200]
    assert w["rows"][2]["density"] > w["rows"][0]["density"]
