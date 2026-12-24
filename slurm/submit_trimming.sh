#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=0-23:59:59
#SBATCH --cluster=smp
#SBATCH --partition=smp
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --job-name=shake
#SBATCH --error=/ix1/pmayo/outfiles/out_%A_%a.out
#SBATCH --output=/ix1/pmayo/outfiles/out_%A_%a.out
#SBATCH --mail-type=done,fail
#SBATCH --mail-user=mayolab@pitt.edu
#SBATCH --array=0-1

date +"[%H:%M:%S] job started"

# ----- Load environment -----
module purge
module load python/ondemand-jupyter-python3.11

ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

# ----- Specify inputs -----
echo "======================================================"

SESSION="${1}"
PROTOCOL="${2:-np_med-ks4}"
PROBE_ID=$SLURM_ARRAY_TASK_ID

echo "SESSION    =  $SESSION"
echo "PROBE_ID   =  $PROBE_ID"
echo "PROTOCOL   =  $PROTOCOL"

echo "======================================================"

#################################################################
##################### RUN MOTION ESTIMATION ########################

echo "Running shake trimming pipeline........................"
date +"[%H:%M:%S] starting python"
$CONDA_PREFIX/bin/python -u -c "
from main_pipeline import run_shakeTrimming

run_shakeTrimming(
    '${SESSION}', 
    probe_id=int('${PROBE_ID}'),
    protocol='${PROTOCOL}.json' 
)"

echo "======================================================"

#################################################################
bash slurm/share_with_lab.sh "$SESSION"
date +"[%H:%M:%S] DONE"
crc-job-stats
