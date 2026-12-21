"""Module entrypoint for `python -m tb_triage_guardrail`."""

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
