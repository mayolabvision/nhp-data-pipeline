"""
Session metadata: load and check a session's metadata.json.

Every recording session folder holds a metadata.json describing the recording
(who, which monkey, and where each probe went). On the rig it is written by
the metadata form that post_rec opens (show_metadata_form in the PowerShell
profile, examples/profiles/data_windows_profile.txt).

`load_session_metadata` returns the flat dictionary the pipeline has always used:

    {"sess_name": ..., "monkey": ..., "experimenter": ...,
     "probe_label": [...], "probe_type": [...], "probe_config": [...],
     "hardware_config": [...], "probe_depth_mm": [...], "probe_gridHole": [...],
     "HEeye_VEeye_diode_pupil": [...]}

Problems found by `validate` are printed as warnings and never stop loading,
so older sessions keep working.

Command line (no pipeline imports needed, so this also runs on a laptop):

    python pipeline/metadata.py check <session_folder>   # list any problems
"""

import json
import re
import sys
import warnings
from pathlib import Path

JSON_NAME = "metadata.json"

SESSION_KEYS = ["sess_name", "monkey", "experimenter"]
PROBE_KEYS = ["probe_label", "probe_type", "probe_config",
              "hardware_config", "probe_depth_mm", "probe_gridHole"]
CHANNEL_KEY = "HEeye_VEeye_diode_pupil"
KNOWN_PROBE_TYPES = ["neuropixel", "plexon", "fhc"]
# Names end up in folder/file names, so only these characters are allowed
# (same rule as the metadata form on the rig).
SAFE_NAME = re.compile(r"^[A-Za-z0-9_.\-]+$")


def load_session_metadata(session_dir, quiet=False):
    """Read <session_dir>/metadata.json, warning about any problems."""
    path = Path(session_dir) / JSON_NAME
    if not path.exists():
        raise FileNotFoundError(f"Metadata file not found at {path}")
    with open(path, "r") as f:
        try:
            metadata = json.load(f)
        except json.JSONDecodeError as e:
            raise ValueError(f"Could not read {path}: {e}") from e

    problems = validate(metadata)
    if problems and not quiet:
        warnings.warn("Metadata problems in " + str(path) + ":\n  - " + "\n  - ".join(problems))
    return metadata


def _is_number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def validate(metadata):
    """Return a list of plain-language problems (empty list = looks fine)."""
    problems = []

    for k in SESSION_KEYS:
        v = metadata.get(k)
        if not isinstance(v, str) or not v.strip():
            problems.append(f"`{k}` is missing or empty.")
        elif not SAFE_NAME.match(v):
            problems.append(f"`{k}` {v!r} has a forbidden character (use letters, numbers, _ - . only).")

    lists = {}
    for k in PROBE_KEYS:
        v = metadata.get(k, [])
        if v is None:
            v = []
        if not isinstance(v, list):
            problems.append(f"`{k}` should be a list (one entry per probe), got {v!r}.")
            v = []
        lists[k] = v

    lengths = {k: len(v) for k, v in lists.items()}
    n = max(lengths.values()) if lengths else 0
    if len(set(lengths.values())) > 1:
        detail = ", ".join(f"{k} has {lengths[k]}" for k in PROBE_KEYS)
        problems.append(f"Probe lists have different lengths ({detail}). Each needs one entry per probe.")

    def get(k, i):
        return lists[k][i] if i < lengths[k] else None

    hardware_seen = {}
    for i in range(n):
        name = f"probe {i}"
        if get("probe_label", i):
            name += f" ({get('probe_label', i)})"

        ptype = get("probe_type", i)
        if not isinstance(ptype, str) or ptype.lower() not in KNOWN_PROBE_TYPES:
            problems.append(f"{name}: probe_type is {ptype!r}; expected one of {', '.join(KNOWN_PROBE_TYPES)}.")
            ptype = None
        else:
            ptype = ptype.lower()

        for k in ["probe_label", "probe_config", "hardware_config"]:
            v = get(k, i)
            if not isinstance(v, str) or not v.strip():
                problems.append(f"{name}: {k} is missing or not text.")
            elif not SAFE_NAME.match(v):
                problems.append(f"{name}: {k} {v!r} has a forbidden character (use letters, numbers, _ - . only).")

        hw = get("hardware_config", i)
        if isinstance(hw, str):
            if ptype == "neuropixel" and not re.fullmatch(r"imec\d+", hw):
                problems.append(f"{name}: neuropixel probes use hardware_config imec0, imec1, ...; got {hw!r}.")
            if ptype in ("plexon", "fhc") and not re.fullmatch(r"elec[A-D]", hw):
                problems.append(f"{name}: {ptype} probes use hardware_config elecA to elecD; got {hw!r}.")
            if hw in hardware_seen:
                problems.append(f"{name}: hardware_config {hw!r} is also used by probe {hardware_seen[hw]}.")
            hardware_seen[hw] = i

        depth = get("probe_depth_mm", i)
        ok_depth = _is_number(depth) or (
            isinstance(depth, list) and depth and all(_is_number(d) for d in depth))
        if not ok_depth:
            problems.append(f"{name}: probe_depth_mm should be a number (or a list of numbers for fhc); got {depth!r}.")

        hole = get("probe_gridHole", i)
        if isinstance(hole, list) and any(isinstance(h, str) and not SAFE_NAME.match(h) for h in hole):
            problems.append(f"{name}: probe_gridHole {hole!r} has a forbidden character.")
        if not (isinstance(hole, list) and all(isinstance(h, str) for h in hole)):
            problems.append(f"{name}: probe_gridHole should be a list of text like [\"a1\", \"m1\"]; got {hole!r}.")

    ch = metadata.get(CHANNEL_KEY)
    if not (isinstance(ch, list) and len(ch) == 4 and all(isinstance(c, str) for c in ch)):
        problems.append(f"`{CHANNEL_KEY}` should be 4 channel IDs in quotes, like [\"10241\", \"10242\", \"10243\", \"10244\"]; got {ch!r}.")

    return problems


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Check a session's metadata.json.")
    ap.add_argument("command", choices=["check"])
    ap.add_argument("session_folder")
    args = ap.parse_args(argv)

    folder = Path(args.session_folder)
    metadata = load_session_metadata(folder, quiet=True)
    problems = validate(metadata)
    if problems:
        print(f"Found {len(problems)} problem(s) in {folder / JSON_NAME}:")
        for p in problems:
            print("  -", p)
        return 1
    print(f"{folder / JSON_NAME}: looks good ({len(metadata.get('probe_type') or [])} probe(s)).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
