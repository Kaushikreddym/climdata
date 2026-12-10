"""Load local, git-ignored secrets (e.g. SAIA_API_KEY) from a ``.env`` file.

Searched in order; the first value found for a key wins, and variables already
set in the process environment are never overridden:

1. ``.env`` next to ``climdata_gui.exe`` (frozen build)
2. ``%USERPROFILE%/.climdata/.env`` (per-user, survives app updates)
3. ``.env`` at the repository root (running from source)

The file is plain ``KEY=value`` lines; ``#`` comments and blank lines are
ignored. Values are never logged. ``.env`` is git-ignored and is not bundled
by the PyInstaller specs, so a key cannot ship inside the executable.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import List


def _candidates() -> List[Path]:
    paths: List[Path] = []
    if getattr(sys, "frozen", False):
        paths.append(Path(sys.executable).resolve().parent / ".env")
    paths.append(Path.home() / ".climdata" / ".env")
    # climdata_gui/utils/secrets.py -> repository root
    paths.append(Path(__file__).resolve().parents[2] / ".env")
    return paths


def load_local_env() -> List[str]:
    """Populate ``os.environ`` from the first ``.env`` files found.

    Returns:
        The names (never the values) of the variables that were set.
    """
    loaded: List[str] = []
    for path in _candidates():
        if not path.is_file():
            continue
        try:
            lines = path.read_text(encoding="utf-8").splitlines()
        except OSError:
            continue
        for raw in lines:
            line = raw.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            if line.startswith("export "):
                line = line[len("export "):]
            key, value = line.split("=", 1)
            key, value = key.strip(), value.strip().strip('"').strip("'")
            if key and key not in os.environ:
                os.environ[key] = value
                loaded.append(key)
    return loaded
