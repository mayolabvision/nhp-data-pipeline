#!/bin/bash
# Submit one pipeline stage with one job per probe, however many probes the
# session has. The number of probes is read from the session's metadata.json.
#
#   bash submit_pipeline.sh <STAGE> <SESSION> <PROTOCOL>
#   bash submit_pipeline.sh preprocess kendra_scrappy_0136a_g0 np-ks4
#
# STAGE: preprocess, trimming, sorting, postprocess or widgets.
# The SLURM script for each stage is in slurm/.
# (matlabTbl handles all probes in one job, so submit that one directly:
#   sbatch slurm/submit_matlabTbl.sh <SESSION> <PROTOCOL>)

STAGE="$1"
SESSION="$2"
PROTOCOL="$3"

case "$STAGE" in
    preprocess|trimming|sorting|postprocess|widgets) ;;
    *) echo "STAGE must be preprocess, trimming, sorting, postprocess or widgets (got '$STAGE')"; exit 1 ;;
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

# Partitions this stage can run on. If there is more than one, ask Slurm when the
# job would start on each and use the earliest (H2P doesn't accept a list of
# partitions). If a stage isn't listed here, its own #SBATCH --partition is used.
case "$STAGE" in
    preprocess) PARTITIONS="smp high-mem" ;;
    *)          PARTITIONS="" ;;
esac

SCRIPT="slurm/submit_${STAGE}.sh"
ARRAY="--array=0-$((N_PROBES - 1))"   # overrides the #SBATCH --array line in the script
PARTITION_ARG=()
BEST=""
for P in $PARTITIONS; do
    # --test-only submits nothing, it only prints the estimated start time
    START=$(sbatch --test-only "$ARRAY" --partition="$P" "$SCRIPT" "$SESSION" "$PROTOCOL" 2>&1 \
            | grep -oE "start at [0-9T:-]+" | head -1 | cut -d' ' -f3)
    echo "  $P: estimated start ${START:-unknown}"
    if [ -n "$START" ] && { [ -z "$BEST" ] || [[ "$START" < "$BEST" ]]; }; then
        BEST="$START"
        PARTITION_ARG=(--partition="$P")
    fi
done

echo "$SESSION: $N_PROBES probe(s), submitting $STAGE ${PARTITION_ARG[*]}"
sbatch "$ARRAY" "${PARTITION_ARG[@]}" "$SCRIPT" "$SESSION" "$PROTOCOL"
