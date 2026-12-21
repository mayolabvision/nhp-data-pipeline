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

    python pipeline/metadata.py check <session_folder>   # check metadata.json AND the folder's files
    python pipeline/metadata.py check --metadata-only <session_folder>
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
            if ptype == "plexon" and not re.fullmatch(r"elec[A-D]", hw):
                problems.append(f"{name}: plexon probes use hardware_config elecA to elecD; got {hw!r}.")
            if ptype == "fhc" and not re.fullmatch(r"elec[A-D]_\d+", hw):
                problems.append(f"{name}: fhc probes use hardware_config port + channel, e.g. elecA_12 "
                                f"(PROCESS_RECORDING.m needs the channel); got {hw!r}.")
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

    notes = metadata.get("notes")
    if notes is not None and not isinstance(notes, str):
        problems.append(f"`notes` should be text; got {notes!r}.")

    return problems


def _probes_path():
    """PROBES_PATH from config.py (the cluster's probe-map folder), or None."""
    try:
        root = str(Path(__file__).resolve().parents[1])
        if root not in sys.path:
            sys.path.insert(0, root)
        from config import PROBES_PATH
        return Path(PROBES_PATH)
    except Exception:
        return None


def check_folder(session_dir, metadata):
    """Check that the session folder holds the files the metadata says it should.

    Returns (problems, warnings): problems will make a pipeline step fail;
    warnings are worth a look but may be fine.
    """
    folder = Path(session_dir)
    problems, notes = [], []

    # Folder name vs sess_name (Neuropixel folders end in _g0)
    sess = metadata.get("sess_name")
    if isinstance(sess, str) and folder.name not in (sess, sess + "_g0"):
        notes.append(f"Folder is named {folder.name!r} but sess_name is {sess!r}; "
                     f"expected the folder to be {sess!r} or {sess + '_g0'!r}.")

    # Ripple files: every session has behavior recorded on the Ripple
    ns5 = sorted(folder.glob("*.ns5"))
    if not ns5:
        problems.append("No .ns5 files in the folder (Ripple data is needed for every session).")
    for f in ns5:
        if not f.with_suffix(".nev").exists():
            problems.append(f"{f.name} has no matching {f.stem}.nev.")
        if f.stat().st_size == 0:
            problems.append(f"{f.name} is empty (0 bytes); the copy may have failed.")
    for f in sorted(folder.glob("*.nev")):
        if not f.with_suffix(".ns5").exists():
            notes.append(f"{f.name} has no matching {f.stem}.ns5, so it will be skipped.")
    if ns5 and not list(folder.glob("*.xfg")):
        notes.append("No .xfg file (Ripple settings) in the folder.")

    types = metadata.get("probe_type") or []
    hws = metadata.get("hardware_config") or []
    cfgs = metadata.get("probe_config") or []
    probes_path = _probes_path()
    for i, ptype in enumerate(types):
        if not isinstance(ptype, str):
            continue
        ptype = ptype.lower()
        hw = hws[i] if i < len(hws) else None
        cfg = cfgs[i] if i < len(cfgs) else None
        name = f"probe {i} ({hw})"

        if ptype == "neuropixel" and isinstance(hw, str):
            # pipeline/neuropixel.py reads <folder>/<folder>_<imecN>/
            sub = folder / f"{folder.name}_{hw}"
            if not sub.is_dir():
                problems.append(f"{name}: Neuropixel folder {sub.name}/ is missing.")
            else:
                if not list(sub.glob(f"*.{hw}.ap.bin")):
                    problems.append(f"{name}: no *.{hw}.ap.bin file in {sub.name}/.")
                if not list(sub.glob(f"*.{hw}.ap.meta")):
                    problems.append(f"{name}: no *.{hw}.ap.meta file in {sub.name}/.")
                # matlab/PROCESS_RECORDING.m reads <folder>_t0.<imecN>.lf.meta
                lf = sub / f"{folder.name}_t0.{hw}.lf.meta"
                if not lf.exists():
                    notes.append(f"{name}: {lf.name} not found in {sub.name}/ (the MATLAB step reads it).")

        if ptype == "plexon" and isinstance(cfg, str) and probes_path is not None and probes_path.is_dir():
            # The Ripple steps load the probe map by its config name
            for ext in (".json", ".mat"):
                if not (probes_path / f"{cfg}{ext}").exists():
                    problems.append(f"{name}: probe map {cfg}{ext} is not in {probes_path}.")

    # Neuropixel sessions need the CatGT sync-pulse files that line the
    # Neuropixel data up with the Ripple (read by matlab/PROCESS_RECORDING.m)
    if any(isinstance(t_, str) and t_.lower() == "neuropixel" for t_ in types):
        catgt = folder / f"catgt_{folder.name}"
        if not catgt.is_dir():
            problems.append(f"CatGT folder {catgt.name}/ is missing (it holds the sync pulses for matching Neuropixel to Ripple).")
        else:
            for suffix in ("bfv_8_0_9.txt", "bft_8_0_9.txt"):
                f = catgt / f"{folder.name}_tcat.nidq.{suffix}"
                if not f.exists():
                    problems.append(f"{catgt.name}/{f.name} is missing (sync pulses for the MATLAB step).")

    return problems, notes


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Check a session's metadata.json.")
    ap.add_argument("command", choices=["check"])
    ap.add_argument("session_folder")

    ap.add_argument("--metadata-only", action="store_true",
                    help="check only metadata.json, not the other files in the folder")
    args = ap.parse_args(argv)

    folder = Path(args.session_folder)
    if not (folder / JSON_NAME).exists():
        print(f"Found 1 problem(s) in {folder}:\n  - No {JSON_NAME} in the folder.")
        return 1
    try:
        metadata = load_session_metadata(folder, quiet=True)
    except ValueError as e:
        print(f"Found 1 problem(s) in {folder}:\n  - {e}")
        return 1
    problems = validate(metadata)
    folder_notes = []
    if not args.metadata_only:
        folder_problems, folder_notes = check_folder(folder, metadata)
        problems += folder_problems

    for n in folder_notes:
        print("  note:", n)
    if problems:
        print(f"Found {len(problems)} problem(s) in {folder}:")
        for p in problems:
            print("  -", p)
        return 1
    print(f"{folder}: looks good ({len(metadata.get('probe_type') or [])} probe(s)).")
    return 0


if __name__ == "__main__":
    # Exit codes: 0 = looks good, 1 = problems found, 2 = the check itself failed.
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception as e:
        print(f"The metadata check could not run: {e!r}")
        sys.exit(2)
