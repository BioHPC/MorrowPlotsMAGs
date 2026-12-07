#!/usr/bin/env python3
"""Locations for the Morrow Plots study inputs.

Set MORROW_WORKDIR to the existing Revision directory. Optional path aliases
allow new runs to replace the dated study directories without editing scripts.
"""

import json
import os
from functools import lru_cache
from pathlib import Path


def workdir():
    return (
        Path(os.environ.get("MORROW_WORKDIR", Path(__file__).resolve().parents[1]))
        .expanduser()
        .resolve()
    )


@lru_cache(maxsize=1)
def aliases():
    default = Path(__file__).resolve().parents[1] / "config/path_aliases.json"
    path = Path(os.environ.get("MORROW_PATH_ALIASES", default))
    return json.loads(path.read_text()) if path.is_file() else {}


def configured_path(value):
    return "/".join((aliases().get(part, part) for part in value.split("/")))
