"""Compatibility entry point. Implementation lives in medchem_scout.pipelines.activity_from_parse."""
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from medchem_scout.pipelines import activity_from_parse as _implementation


def __getattr__(name):
    return getattr(_implementation, name)


def main():
    return _implementation.main()


if __name__ == "__main__":
    raise SystemExit(main())
