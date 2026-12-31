#!/bin/bash -l
#SBATCH --cluster=smp
#SBATCH --partition=smp
#SBATCH --job-name=taskPlots
#SBATCH --error=/ix1/pmayo/outfiles/out_%A.out
#SBATCH --output=/ix1/pmayo/outfiles/out_%A.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --mail-type=fail
#SBATCH --mail-user=knoneman@pitt.edu
#SBATCH --time=0-05:59:59

# Task-specific plots for every cluster on every probe, from the processed table. Run after
# submit_matlabTbl.sh, with the same inputs:
#   sbatch slurm/submit_taskPlots.sh <SESSION> <PROTOCOL>
# One job for the whole session: the table is loaded once, ia_taskPlots.m (in helperfunctions)
# looks at which xml files were run, and the clusters are shared over all 32 cores. To add
# plots for a task, edit the TASKS list in ia_taskPlots.m.
# Figures go to <SESSION>/figs/<SHORT_HASH>/<probe>/.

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
TABLES="${RAW_DATA_PATH}/${SESSION}/tables"
SHORT_HASH="None"
FIG_NAME="nasnet"

if [ "$PROTOCOL" == "behav" ]; then
    echo "Behavior-only sessions have no clusters to plot."
    exit 0
else
    echo "Retrieving protocol path........................"
    SHORT_HASH=$($CONDA_PREFIX/bin/python -c "
from main_pipeline import profile_to_mat

sorter_path, short_path = profile_to_mat('${SESSION}', protocol='${PROTOCOL}.json')
print(sorter_path, short_path)
" | tail -n 1 | awk '{print $2}')
fi

if [ -n "$SHORT_HASH" ] && [ "$SHORT_HASH" != "None" ]; then
    DATA_PATH="${TABLES}/${SESSION}-${SHORT_HASH}.mat"
    FIG_NAME="$SHORT_HASH"
else
    DATA_PATH="${TABLES}/${SESSION}-nasnet.mat"
fi

FIG_PATH="${RAW_DATA_PATH}/${SESSION}/figs/${FIG_NAME}"

echo "DATA_PATH: $DATA_PATH"
echo "FIG_PATH: $FIG_PATH"
echo "======================================================"

if [ ! -f "$DATA_PATH" ]; then
    echo "Table not found, so no plots were made. Run submit_matlabTbl.sh first."
    exit 1
fi

#################################################################
##################### TASK PLOTS ################################

matlab -nodisplay <<EOF
try
    addpath(genpath('matlab'));
    addpath(genpath('$HELPERS_PATH'));
    ia_taskPlots('$DATA_PATH', 'FIG_PATH', '$FIG_PATH');
catch err
    fprintf('%s\n', getReport(err, 'extended', 'hyperlinks', 'off'));
    exit(1);
end
exit(0);
EOF
STATUS=$?

####################################################################
bash slurm/share_with_lab.sh "$SESSION"
[ $STATUS -eq 0 ] && echo "DONE" || echo "FAILED, see the error above"

crc-job-stats
exit $STATUS   # so Slurm shows FAILED (and emails) if any plots failed
