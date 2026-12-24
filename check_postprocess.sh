#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=0-04:00:00
#SBATCH --cluster=smp
#SBATCH --partition=smp
#SBATCH --ntasks-per-node=1
#SBATCH --mem=200G
#SBATCH --job-name=check_postprocess
#SBATCH --output=/ix1/pmayo/outfiles/check_postprocess_%j.out

# Temporary test: which postprocessing steps are slow, and do more cores help?
#   bash check_postprocess.sh <SESSION> <PROTOCOL> [PROBE_ID]
# Sorting must be finished. Submits one job with 32 cores and one with 64.

if [ -z "$SLURM_JOB_ID" ]; then
    if [ -z "$1" ] || [ -z "$2" ]; then
        echo "Usage: bash check_postprocess.sh <SESSION> <PROTOCOL> [PROBE_ID]"; exit 1
    fi
    cd "$(dirname "$0")" || exit 1
    for CORES in 32 64; do
        sbatch --cpus-per-task=$CORES check_postprocess.sh "$@"
    done
    exit
fi

module purge
module load python/ondemand-jupyter-python3.11
ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

TEST_PATH="$(python -c "import config; print(config.PROCESSED_DATA_PATH.parent)")/postprocess_test_${SLURM_JOB_ID}"
mkdir "$TEST_PATH" || exit 1

date +"[%H:%M:%S] start"
squeue -M smp -j "$SLURM_JOB_ID" --noheader -o "partition %P, submitted %V, started %S"
$CONDA_PREFIX/bin/python -u check_postprocess.py "$TEST_PATH" "$1" "$2" "${3:-0}"

# Deleted here, once Python has closed its files
rm -rf "$TEST_PATH"
date +"[%H:%M:%S] DONE"
