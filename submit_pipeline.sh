#!/bin/bash
# Submit one pipeline stage with one job per probe, however many probes the
# session has. The number of probes is read from the session's metadata.json.
#
#   bash submit_pipeline.sh <STAGE> <SESSION> <PROTOCOL>
#   bash submit_pipeline.sh preprocess kendra_scrappy_0136a_g0 np-ks4
#
# STAGE: preprocess, trimming, sorting, postprocess, widgets or cleanup.
# cleanup deletes the temporary preprocessed recording, so run it last.
# The SLURM script for each stage is in slurm/.
# (matlabTbl handles all probes in one job, so submit that one directly:
#   sbatch slurm/submit_matlabTbl.sh <SESSION> <PROTOCOL>)

STAGE="$1"
SESSION="$2"
PROTOCOL="$3"

case "$STAGE" in
    preprocess|trimming|sorting|postprocess|widgets|cleanup) ;;
    *) echo "STAGE must be preprocess, trimming, sorting, postprocess, widgets or cleanup (got '$STAGE')"; exit 1 ;;
esac
if [ -z "$SESSION" ] || [ -z "$PROTOCOL" ]; then
    echo "Usage: bash submit_pipeline.sh <STAGE> <SESSION> <PROTOCOL>"
    exit 1
fi

# The scripts in slurm/ expect to be run from the repository folder
cd "$(dirname "$0")" || exit 1

# Count the probes: one entry per probe in "probe_type"
N_PROBES=$(python3 - "$SESSION" <<'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, ".")
from config import RAW_DATA_PATH
with open(Path(RAW_DATA_PATH) / sys.argv[1] / "metadata.json") as f:
    print(len(json.load(f).get("probe_type") or []))
PY
) || { echo "Could not read metadata.json for $SESSION, nothing submitted."; exit 1; }

if [ "$N_PROBES" -eq 0 ]; then
    echo "$SESSION has no probes (behavior only), nothing submitted."
    exit 1
fi

echo "$SESSION: $N_PROBES probe(s), submitting $STAGE"
# --array given here overrides the #SBATCH --array line inside the script
sbatch --array=0-$((N_PROBES - 1)) "slurm/submit_${STAGE}.sh" "$SESSION" "$PROTOCOL"
