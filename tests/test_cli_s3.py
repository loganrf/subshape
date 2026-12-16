"""The dof command end to end on a REMUS hull with fins and a battery item."""

from __future__ import annotations

import json
import os

import pytest

from subshape.cli import main


def test_dof(tmp_path):
    if os.environ.get("SUBSHAPE_SKIP_CAD"):
        pytest.skip("SUBSHAPE_SKIP_CAD is set")
    path = tmp_path / "remus.sc"
    fins = json.dumps({"span": 80, "root_chord": 100, "tip_chord": 60, "x": 150})
    assert main(["myring", "--save", str(path), "--fins", fins]) == 0
    out, yml = tmp_path / "dof.json", tmp_path / "dof.yaml"
    assert main(["dof", str(path), "--out", str(out), "--yaml", str(yml), "--speed", "1.5"]) == 0
    d = json.loads(out.read_text())
    c = d["coefficients"]
    # The hull alone gives about 31 kg in sway and heave (V-37: Prestero −35.5 kg with his fins).
    assert -36 < c["Z_wdot"] < -28 and c["Y_vdot"] == pytest.approx(c["Z_wdot"], rel=0.01)
    assert d["frame"].startswith("body frame") and d["origin"] == "cb"
    assert d["r_b"] == [0.0, 0.0, 0.0]
    assert d["B"] == pytest.approx(1025.9 * 9.80665 * d["volume"], rel=1e-3)
    assert "M_A:" in yml.read_text()
