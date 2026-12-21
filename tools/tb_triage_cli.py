#!/usr/bin/env python3
"""Lightweight compatibility wrapper for `tb_triage_guardrail.cli:main`."""

from __future__ import annotations

import sys
from pathlib import Path

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from tb_triage_guardrail.cli import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
