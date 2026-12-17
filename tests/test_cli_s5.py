"""The ballast command end to end on the V-39 box submarine with a drop weight."""

from __future__ import annotations

import json
import os

import pytest

from subshape.cli import main

from test_v39_ballast import DATA, _box_sub


def test_ballast_cli(tmp_path):
    if os.environ.get("SUBSHAPE_SKIP_CAD"):
        pytest.skip("SUBSHAPE_SKIP_CAD is set")
    from marinekit.cad import Cad

    path = tmp_path / "box.sc"
    with Cad.headless(allow_paths=[tmp_path]) as cad:
        _box_sub(cad, drop=True)
        cad.save(path)
    data = dict(DATA, compartments=[{"name": "Bow", "box": {"x": [3.0, 3.5]}}], downflooding={"Hatch": [2.0, 0.0, 1.0]})
    loading = tmp_path / "loading.json"
    loading.write_text(json.dumps(data))
    out = tmp_path / "ballast.json"
    rc = main(["ballast", str(path), str(loading), "--origin", "0,0,0", "--water", "35,10", "--steps", "2",
               "--criteria", "abs-auv", "--roll", "10", "--out", str(out)])
    r = json.loads(out.read_text())
    assert [p["name"] for p in r["polygon"]["points"]] == ["Light", "Payload", "Heavy"]
    assert len(r["diving"]["Light"]["rows"]) == 3
    assert r["emergency"]["drop"]["released_kg"] > 0 and r["emergency"]["flooded"][0]["name"] == "Bow flooded"
    assert r["surface"]["heights"]["Hatch"] > 0
    assert [c["id"] for c in r["criteria"]["checks"]] == ["19/19 under water", "19/19 surface", "19/21"]
    assert rc == (0 if r["criteria"]["ok"] else 1)
