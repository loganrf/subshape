"""The ``subshape`` command line. The analyses come in phase S1 of the specification."""

from __future__ import annotations

import argparse

from . import __version__


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="subshape", description="Naval architecture of submerged craft.")
    ap.add_argument("--version", action="version", version=f"subshape {__version__}")
    ap.parse_args(argv)
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
