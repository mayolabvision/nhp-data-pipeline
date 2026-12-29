#!/bin/bash -l
#SBATCH --cluster=smp
#SBATCH --partition=smp
#SBATCH --job-name=behavPlots
#SBATCH --error=/ix1/pmayo/outfiles/out_%A.out
#SBATCH --output=/ix1/pmayo/outfiles/out_%A.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=200G
#SBATCH --mail-type=fail
#SBATCH --mail-user=knoneman@pitt.edu
#SBATCH --time=0-02:59:59

# Behavior plots from the processed table. Run after submit_matlabTbl.sh, with the same inputs:
#   sbatch slurm/submit_behavPlots.sh <SESSION> <PROTOCOL>
# Figures go to <SESSION>/figs/behavior/ (behavior is the same whatever the sorting).

echo "Job started at $(date)"

module purge
module load matlab/R2023a
module load python/ondemand-jupyter-python3.11

ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

RAW_DATA_PATH=$(python -c "import config; print(config.RAW_DATA_PATH)")
HELPERS_PATH=$(python -c "import config; print(config.HELPERS_PATH)")

# ----- Specify inputs -----
echo "======================================================"

SESSION="${1}"
PROTOCOL="${2:-np-ks4}"

echo "SESSION    =  $SESSION"
echo "PROTOCOL   =  $PROTOCOL"

echo "======================================================"

#################################################################
################### FIND THE TABLE ##############################

# Same names as PROCESS_RECORDING.m saves:
#   <SESSION>-<SHORT_HASH>.mat  sorted with SpikeInterface
#   <SESSION>-nasnet.mat        no sorting in the protocol (FHC)
#   <SESSION>.mat               behavior only
TABLES="${RAW_DATA_PATH}/${SESSION}/tables"
SHORT_HASH="None"

if [ "$PROTOCOL" != "behav" ]; then
    echo "Retrieving protocol path........................"
    SHORT_HASH=$($CONDA_PREFIX/bin/python -c "
from main_pipeline import profile_to_mat

sorter_path, short_path = profile_to_mat('${SESSION}', protocol='${PROTOCOL}.json')
print(sorter_path, short_path)
" | tail -n 1 | awk '{print $2}')
fi

if [ "$PROTOCOL" == "behav" ]; then
    DATA_PATH="${TABLES}/${SESSION}.mat"
elif [ -n "$SHORT_HASH" ] && [ "$SHORT_HASH" != "None" ]; then
    DATA_PATH="${TABLES}/${SESSION}-${SHORT_HASH}.mat"
else
    DATA_PATH="${TABLES}/${SESSION}-nasnet.mat"
fi

# A session with no probes is saved as behavior only, whatever the protocol
if [ ! -f "$DATA_PATH" ] && [ -f "${TABLES}/${SESSION}.mat" ]; then
    echo "No $DATA_PATH, using the behavior-only table"
    DATA_PATH="${TABLES}/${SESSION}.mat"
fi

FIG_PATH="${RAW_DATA_PATH}/${SESSION}/figs/behavior"

echo "DATA_PATH: $DATA_PATH"
echo "FIG_PATH: $FIG_PATH"
echo "======================================================"

if [ ! -f "$DATA_PATH" ]; then
    echo "Table not found, so no plots were made. Run submit_matlabTbl.sh first."
    exit 1
fi

#################################################################
################### BEHAVIOR PLOTS ##############################

# The table is loaded once and every plot uses it. To add a plot, add its ia_ function
# after ia_trialOutcomes. If one plot has an error, the ones after it still run.
matlab -nodisplay <<EOF
addpath(genpath('matlab'));
addpath(genpath('$HELPERS_PATH'));
fprintf('Loading table for $SESSION\n');
load('$DATA_PATH', 'S');

fprintf('Running ia_trialOutcomes\n');
ia_trialOutcomes(S, 'FIG_PATH', '$FIG_PATH');
exit
EOF

####################################################################
bash slurm/share_with_lab.sh "$SESSION"
echo "DONE"
crc-job-stats
