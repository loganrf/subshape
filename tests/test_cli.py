import pytest

from subshape import __version__
from subshape.cli import main


def test_version(capsys):
    with pytest.raises(SystemExit) as e:
        main(["--version"])
    assert e.value.code == 0
    assert capsys.readouterr().out.strip() == f"subshape {__version__}"


def test_marinekit_is_there():
    import marinekit.units as u

    assert u.MM == 1e-3
