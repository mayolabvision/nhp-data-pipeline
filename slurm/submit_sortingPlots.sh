#!/bin/bash -l
#SBATCH --cluster=smp
#SBATCH --partition=smp
#SBATCH --job-name=sortPlots
#SBATCH --error=/ix1/pmayo/outfiles/out_%A_%a.out
#SBATCH --output=/ix1/pmayo/outfiles/out_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --mail-type=fail
#SBATCH --mail-user=knoneman@pitt.edu
#SBATCH --time=0-02:59:59
#SBATCH --array=0-1

# Sorting quality plots for the whole probe and for every cluster. Run after postprocess (the
# MATLAB table isn't needed). One task per probe, which shares its clusters over all 32 cores:
#   bash submit_pipeline.sh sortingPlots <SESSION> <PROTOCOL>

echo "Job started at $(date)"

# ----- Load environment -----
module purge
module load python/ondemand-jupyter-python3.11

ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

# ----- Specify inputs -----
echo "======================================================"

SESSION="${1}"
PROTOCOL="${2:-np-ks4}"
PROBE_ID=$SLURM_ARRAY_TASK_ID

echo "SESSION    =  $SESSION"
echo "PROBE_ID   =  $PROBE_ID"
echo "PROTOCOL   =  $PROTOCOL"

echo "======================================================"

#################################################################
##################### SORTING QUALITY PLOTS #####################

$CONDA_PREFIX/bin/python -u -c "
from main_pipeline import run_sortingPlots

run_sortingPlots(
    '${SESSION}',
    probe_id=int('$PROBE_ID'),
    protocol='${PROTOCOL}.json'
)"
STATUS=$?

echo "======================================================"

#################################################################
bash slurm/share_with_lab.sh "$SESSION"
[ $STATUS -eq 0 ] && echo "DONE" || echo "FAILED, see the error above"

crc-job-stats
exit $STATUS   # so Slurm shows FAILED (and emails) if the plots failed
