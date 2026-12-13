"""Shared helpers: reading nebulae.json and working out folder names."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CONFIG_FILE = ROOT / "nebulae.json"


def load_nebula(name):
    """Return the settings for one nebula from nebulae.json."""
    config = json.loads(CONFIG_FILE.read_text(encoding="utf-8"))
    choices = [k for k in config if not k.startswith("_")]
    if name not in config:
        sys.exit(f"Unknown nebula '{name}'. Choose one of: {', '.join(choices)}")
    neb = dict(config[name])
    neb["key"] = name
    return neb


def nebula_name_from_args():
    if len(sys.argv) < 2:
        config = json.loads(CONFIG_FILE.read_text(encoding="utf-8"))
        choices = [k for k in config if not k.startswith("_")]
        sys.exit(f"Say which nebula, e.g.  python {Path(sys.argv[0]).name} orion_a\n"
                 f"Available: {', '.join(choices)}")
    return sys.argv[1]


def data_dir(neb):
    p = ROOT / "data" / neb["key"]
    p.mkdir(parents=True, exist_ok=True)
    return p


def output_dir(neb):
    p = ROOT / "output" / neb["key"]
    p.mkdir(parents=True, exist_ok=True)
    return p


def wrap_l(l, neb):
    """Put galactic longitude near the nebula's own range (handles the 0/360 wrap),
    so that e.g. l=353 becomes -7 for a box running from -10 to 2."""
    import numpy as np
    centre = 0.5 * (neb["l_min"] + neb["l_max"])
    return centre + ((np.asarray(l, float) - centre + 180.0) % 360.0 - 180.0)
