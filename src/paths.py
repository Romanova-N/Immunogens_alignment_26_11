"""Project paths and reference files.

Project folders are found relative to this file, so the project can be moved anywhere.
Reference files outside the project are read from ~/refs.env (or the file in $REFS_FILE).
"""

import os
import sys
from pathlib import Path

import yaml

# A Jupyter kernel doesn't activate its conda environment, so the environment's tools (datasets, miniprot, ...)
# are not on PATH. Put the environment's bin/ folder first.
os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"]

ROOT = Path(__file__).resolve().parents[1]

CONFIG = ROOT / "config"
DATA_RAW = ROOT / "data" / "raw"
INTERIM = ROOT / "data" / "interim"
PROCESSED = ROOT / "data" / "processed"
FIGURES = ROOT / "results" / "figures"
TABLES = ROOT / "results" / "tables"
LOGS = ROOT / "logs"

REFS_FILE = Path(os.environ.get("REFS_FILE", Path.home() / "refs.env"))


def load_refs(path=REFS_FILE):
    """Read KEY=value lines from refs.env, expand ${VAR} and ~, return a dict of Paths.

    Also exports them to os.environ, so !shell commands in notebooks see them too.
    Empty values are skipped, so a missing reference never looks like the current folder.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb (through REFS)
    """
    refs = {}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.removeprefix("export ").strip()
        value = value.strip().strip('"').strip("'")
        if not value:
            continue
        os.environ[key] = os.path.expanduser(os.path.expandvars(value))
        refs[key] = Path(os.environ[key])
    return refs


REFS = load_refs() if REFS_FILE.exists() else {}


def load_params(path=CONFIG / "params.yaml"):
    """Read config/params.yaml into a dict.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    with open(path) as f:
        return yaml.safe_load(f)


def resolve_path(value):
    """Turn a genome/annotation entry from the species table into a Path, or None if empty.

    "$NAME" (or "${NAME}") means the variable NAME from refs.env; anything else is relative to the project root.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    value = str(value).strip() if value is not None else ""
    if value in ("", "nan", "None"):
        return None
    if value.startswith("$"):
        name = value.lstrip("$").strip("{}")
        if name not in REFS:
            raise KeyError(f"{name} is not set in {REFS_FILE}")
        return REFS[name]
    path = Path(value)
    return path if path.is_absolute() else ROOT / path
