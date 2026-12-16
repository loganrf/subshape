from __future__ import annotations

import os
from pathlib import Path

import pytest


@pytest.fixture(scope="session")
def workdir(tmp_path_factory) -> Path:
    return tmp_path_factory.mktemp("subshape")


@pytest.fixture
def cad(workdir):
    """A new headless SolidCraft design for one test."""
    if os.environ.get("SUBSHAPE_SKIP_CAD"):
        pytest.skip("SUBSHAPE_SKIP_CAD is set")
    from marinekit.cad import Cad

    with Cad.headless(allow_paths=[workdir]) as c:
        yield c


def component(cad, name: str, props: dict, make=None):
    """A component with properties; ``make(cad)`` makes its bodies while it is active."""
    c = cad.call("component.create", name=name, activate=True)
    if make:
        make(cad)
    cad.call("component.activate.parent")
    if props:
        cad.call("component.metadata.set", component=c["component"], properties={k: str(v) for k, v in props.items()})
    return c["component"]
