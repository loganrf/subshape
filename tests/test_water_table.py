"""The plugin's TEOS-10 table (plugin/subshape-src/src/water_table.rs) is the one that
subshape.water makes (run `python -m subshape.water > plugin/subshape-src/src/water_table.rs`)."""

from pathlib import Path

from subshape.water import table_rust


def test_table_is_current():
    path = Path(__file__).resolve().parents[1] / "plugin" / "subshape-src" / "src" / "water_table.rs"
    assert path.read_text() == table_rust()
