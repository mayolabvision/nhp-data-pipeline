#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=0-23:59:59
#SBATCH --cluster=smp
#SBATCH --partition=smp
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --job-name=matlab
#SBATCH --error=/ix1/pmayo/outfiles/out_%A.out
#SBATCH --output=/ix1/pmayo/outfiles/out_%A.out
#SBATCH --mail-type=done,fail
#SBATCH --mail-user=mayolab@pitt.edu

# ----- Load environment -----
module purge
module load matlab/R2023a
module load python/ondemand-jupyter-python3.11

ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

# ----- Specify inputs -----
echo "======================================================"

SESSION="${1}"
PROTOCOL="${2:-np-ks4}"

echo "SESSION    =  '$SESSION'"
echo "PROTOCOL   =  $PROTOCOL"

echo "======================================================"

BEHAVIOR_ARG=""
if [ "$PROTOCOL" == "behav" ]; then
    BEHAVIOR_ARG=", 'BEHAVIOR_ONLY', true"
fi

#################################################################
################### RUN SI to get PROFILE #######################

if [ "$PROTOCOL" == "behav" ]; then
    echo "Skipping SI protocol retrieval (BEHAVIOR ONLY)........................"
    SORTER_HASH=""
    SHORT_HASH=""
else
    echo "Retrieving protocol path........................"
    RESULT=$($CONDA_PREFIX/bin/python -c "
from main_pipeline import profile_to_mat

sorter_path, short_path = profile_to_mat('${SESSION}', protocol='${PROTOCOL}.json')
print(sorter_path, short_path)
" | tail -n 1)

    SORTER_HASH=$(echo "$RESULT" | awk '{print $1}')
    SHORT_HASH=$(echo "$RESULT" | awk '{print $2}')

    echo "SORTER_HASH = '$SORTER_HASH'"

    # Without this, MATLAB would save a table with no spikes ('None' is fine: no sorting in this protocol)
    if [ -z "$SORTER_HASH" ]; then
        echo "Could not get the sorting folder from protocol '$PROTOCOL', so no table was made."
        exit 1
    fi
fi

#################################################################
################### RUN MATLAB SCRIPT #######################

RAW_PATH=$(python -c "import config; print(config.RAW_DATA_PATH)")
OUT_PATH=$(python -c "import config; print(config.RAW_DATA_PATH)")
PROC_PATH=$(python -c "import config; print(config.PROCESSED_DATA_PATH)")
NEV_PATH=$(python -c "import config; print(config.NEVUTIL_PATH)")
NET_PATH=$(python -c "import config; print(config.NASNET_PATH)")
HELP_PATH=$(python -c "import config; print(config.HELPERS_PATH)")

echo "Running matlab pipeline........................"
matlab -nodisplay <<EOF
addpath(genpath('matlab'));   % add the subdirectory to path
fprintf('Running process_recording for $1\n');
PROCESS_RECORDING('${SESSION}', ...
    'RAW_DATA_PATH', '$RAW_PATH', ...
    'OUT_DATA_PATH', '$OUT_PATH', ...
    'PROC_DATA_PATH', '$PROC_PATH', ...
    'NEVUTIL_PATH', '$NEV_PATH', ... 
    'NASNET_PATH', '$NET_PATH', ...
    'HELPERS_PATH', '$HELP_PATH', ...
    'SORTER_HASH', '$SORTER_HASH'$BEHAVIOR_ARG);
exit
EOF

#################################################################
bash slurm/share_with_lab.sh "$SESSION"

crc-job-stats
