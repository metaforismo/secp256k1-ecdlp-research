"""Pytest configuration: make the src-layout package importable.

The maintainer installs the package via ``pyproject.toml`` in CI; this fallback
keeps the suite runnable from a bare checkout (``uv pip install numpy pytest``).
"""

import sys
from pathlib import Path

_SRC = Path(__file__).resolve().parents[1] / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))
