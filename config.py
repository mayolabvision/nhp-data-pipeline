from pathlib import Path

ENV_PATH = "/vast/pmayo/envs/NHPipe"
PROTOCOLS_PATH = "/ix1/pmayo/protocols"
PROBES_PATH = "/ix1/pmayo/probes"

NEVUTIL_PATH="/vast/pmayo/packages/nevutils"
NASNET_PATH="/vast/pmayo/packages/nasnet"
HELPERS_PATH="/vast/pmayo/packages/HelperFunctions"
CATGT_PATH="/vast/pmayo/packages/CatGT-linux"

# Central config for data path
RAW_DATA_PATH = Path("/ix1/pmayo/lab_NHPdata")

# Neuropixel processing files (motion, trimming, sorting, postprocessing). Raw data, tables and
# figs stay in RAW_DATA_PATH.
PROCESSED_DATA_PATH = Path("/vast/pmayo/lab_NHPdata")
