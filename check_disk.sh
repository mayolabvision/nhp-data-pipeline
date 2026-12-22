#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --time=0-01:00:00
#SBATCH --cluster=smp
#SBATCH --partition=smp
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=200G
#SBATCH --job-name=check_disk
#SBATCH --output=/ix1/pmayo/outfiles/check_disk_%j.out

# Temporary test: is /vast faster than /ix1?  sbatch check_disk.sh <SESSION> <PROTOCOL> [PROBE]
module purge
module load python/ondemand-jupyter-python3.11
ENV_PATH=$(python -c "import config; print(config.ENV_PATH)")
source activate "$ENV_PATH"

date +"[%H:%M:%S] start"
$CONDA_PREFIX/bin/python -u check_disk.py "$1" "$2" "${3:-imec0}"
date +"[%H:%M:%S] DONE"
