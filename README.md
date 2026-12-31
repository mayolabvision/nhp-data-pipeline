# nhp-data-pipeline

Custom neural and behavioral data processing pipeline for the **Mayo/Smith Lab** at the University of Pittsburgh. Designed to handle multi-probe recordings from non-human primates, automate spike sorting and postprocessing, and compile analysis-ready tables — all running on the **H2P CRC Pitt cluster** via SLURM.

---

## Overview

This pipeline takes raw electrophysiology and behavior recordings from the lab's NHP setups and processes them through a standardized, reproducible workflow. Processing parameters are defined in JSON **protocol files**, and outputs are organized using content-based hashes so that results are always traceable back to the exact parameters that produced them.

The pipeline handles two classes of neural recordings:

- **Neuropixel probes** — recorded with IMEC hardware via SpikeGLX (`.bin` / `.meta` format)
- **Plexon / FHC probes** — recorded with a Ripple Grapevine system (`.ns5` / `.nev` format)

Behavioral data (eye position, task events, reward signals, etc.) is also recorded with the **Ripple Grapevine** and processed alongside the neural data.

---

## Pipeline Stages

Each stage is submitted as a separate SLURM job, allowing flexible resource allocation (CPUs for preprocessing, GPUs for sorting, etc.).

### 1. Preprocessing — `slurm/submit_preprocess.sh`
Loads raw data for a given session and probe, converts Ripple files to binary if needed, and applies a preprocessing chain via [SpikeInterface](https://spikeinterface.readthedocs.io/en/latest/). Steps include bandpass filtering, common-median referencing, and motion correction. Outputs are saved under a hash derived from the preprocessing parameters.

For Neuropixels, this stage saves the bad channels, the spikes and motion trace (if the protocol has motion correction), and the full preprocessed recording. Sorting, postprocessing and the cluster plots read that recording. It is about as big as the raw data and is not deleted automatically.

> Runs on: **SMP cluster, smp partition** (32 CPUs, 200 GB)

### 2. Shake Trimming — `slurm/submit_trimming.sh`
Estimates probe drift across the recording and flags or removes epochs where motion exceeds a stability threshold. This is an optional step controlled by the protocol file (`shake_trimming`).

It suggests where to end the recording and draws `probe_motion_cutoff.png` in the session's `figs` folder. It uses only its own settings from the protocol, separate from motion correction in preprocessing.

To pick your own times, put a `trim_times.json` in the session folder with `[start, end]` in seconds for each probe. `null`, or leaving a probe out, keeps the automatic value:

```json
{"imec0": [0, 3450], "imec1": [600, null]}
```

Sorting and postprocessing then use those times. Changing them gives a new output folder, so all probes need to be sorted again.

> Runs on: **SMP cluster, smp partition** (32 CPUs, 200 GB)

### 3. Spike Sorting — `slurm/submit_sorting.sh`
Runs **Kilosort 4** (via SpikeInterface) on the recording saved by preprocessing, between the trimmed start and end. GPU-accelerated. Supports per-probe parallelism via SLURM array jobs.

> Runs on: **GPU cluster, rtx6k partition** (1 GPU, 16 CPUs, 200 GB)

### 4. Postprocessing — `slurm/submit_postprocess.sh`
Builds a SpikeInterface `SortingAnalyzer` from the sorting output. Computes waveforms, templates, principal components, correlograms, and unit quality metrics. Saves a protocol-to-hash mapping for downstream tracking.

> Runs on: **SMP cluster, smp partition** (32 CPUs, 200 GB)

### 5. Sorting Plots — `slurm/submit_sortingPlots.sh`
Plots sorting quality from the `SortingAnalyzer` (no recording or MATLAB table needed), with the clusters shared over all cores:

- `sorting_summary.png`: the whole probe (drift map, firing rate and amplitude stability, template similarity, quality metrics)
- `sorting_waveforms.png`: mean waveform of every cluster
- `clusters/clust0001_sorting.png`: one page per cluster (waveforms and their stability, amplitudes, firing rate, autocorrelogram, isolation, metrics)

```bash
bash submit_pipeline.sh sortingPlots <SESSION> <PROTOCOL>
```

> Runs on: **SMP cluster, smp partition** (32 CPUs, 200 GB)

Task plots for each cluster come from the MATLAB table, in stage 8.

### 6. MATLAB Table Compilation — `slurm/submit_matlabTbl.sh`
Runs `PROCESS_RECORDING.m` to parse sorting output and behavior data into a unified `.mat` table per session. Handles spike time binning, event alignment, LFP extraction, sync pulse matching (Ripple ↔ Neuropixel), and task-specific formatting.

> Runs on: **SMP cluster, smp partition** (8 CPUs, 200 GB, MATLAB R2023a)

### 7. Behavior Plots — `slurm/submit_behavPlots.sh`
Loads the finished table, finds which tasks were run, and saves behavior figures in `figs/behavior/`. For now this is one figure, `session_trialOutcomes.png`: a pie chart per task with the percent of trials that ended in each result (CORRECT, BROKE_FIX, ...). The plotting functions (`ia_*.m`) are in the helperfunctions repository.

> Runs on: **SMP cluster, smp partition** (4 CPUs, 200 GB, MATLAB R2023a)

### 8. Task Plots — `slurm/submit_taskPlots.sh`
Loads the finished table once, finds which tasks (xml files) were run, and makes each task's plots for every cluster on every probe, with the clusters shared over all cores. Figures go to `figs/<SHORT_HASH>/<probe>/`.

- `rfMapping_dots`, `rfMapping_movie`: RF map over time, in `rfmp_heatmaps/`, with one folder per set of stimulus settings (settings interleaved in one recording are separated)
- `dirmem_withhelp`, `dirmem_withhelp_varDelays`: rasters aligned to the target and to the saccade
- `pursuit_task`: rasters aligned to target motion and to pursuit onset

To add plots for a task, edit the `TASKS` list in `ia_taskPlots.m` in the helperfunctions repository.

> Runs on: **SMP cluster, smp partition** (32 CPUs, 200 GB, MATLAB R2023a)

---

## Recording Profiles

The pipeline uses an abstract `RecordingProfile` class with hardware-specific subclasses:

| Profile | Hardware | File Format |
|---|---|---|
| `NeuropixelProfile` | IMEC Neuropixel | SpikeGLX `.bin` / `.meta` |
| `PlexonProfile` | Ripple Grapevine + Plexon headstage | `.ns5` / `.nev` |
| `FHCProfile` | Ripple Grapevine + FHC microdrive | `.ns5` / `.nev` |
| `BehaviorProfile` | Ripple Grapevine (behavior only) | `.ns5` / `.nev` |

The correct profile is selected automatically based on session metadata.

---

## Session Metadata

Every session folder needs a `metadata.json` saying who recorded it, which monkey, and what each probe was (label, type, config, hardware port, depth, grid hole). Examples are in `examples/metadata/`.

**On the rig:** `post_rec` opens a metadata form with dropdowns filled from past sessions on the server (monkeys, experimenters, probe labels, configs, grid holes) and help text for every field. Clicking **Save** checks the entries and writes `metadata.json` into the session folder. Re-running `post_rec` on a session reopens the form with what was saved. The form lives in the PowerShell profile (`examples/profiles/data_windows_profile.txt`, functions `show_metadata_form` and `metadata_*`).

The form also has an optional **Notes** box (saved as `"notes"` in `metadata.json`) for anything worth knowing later, like "lost eye tracking in mdir2". The pipeline doesn't use it, but it travels with the data into the MATLAB struct (`S.metadata.notes`).

**Checking a session:** the pipeline loads metadata through `pipeline/metadata.py`, which prints a warning for anything that looks wrong (it never stops a run). `check` also looks at the folder itself: every `.ns5` has its `.nev` and isn't empty, each Neuropixel probe has its `<folder>_imecN/` with `.ap.bin`/`.ap.meta`, the `catgt_<folder>/` sync-pulse files are there, Plexon probe maps exist in `/ix1/pmayo/probes`, and `sess_name` matches the folder name. To run it (on the cluster or any machine with Python):

```bash
python3 pipeline/metadata.py check <session_folder>                   # metadata.json + folder contents
python3 pipeline/metadata.py check --metadata-only <session_folder>   # metadata.json only
```

### Adding a new probe

**A new model of a probe type we already use** (a new Plexon probe, a different Neuropixel config, a new FHC electrode): no code changes.

- Type the new name into the **Probe config** box in the metadata form. After one session is saved with it, it appears in the dropdown for everyone (the dropdowns are built from past sessions' `metadata.json` on the server).
- For a new Plexon probe, also put its probe map (`<config name>.json` and `<config name>.mat`) in `/ix1/pmayo/probes`. The Ripple steps load the map by that name (`pipeline/ripple_probe_maker.py`, `matlab/rawRipple_to_binaryFile.m`). `notebooks/ProbeMaker.ipynb` can help build one.

**A brand new probe type** (not `neuropixel`, `plexon` or `fhc`):

1. **Metadata form** (`examples/profiles/data_windows_profile.txt`, top of the metadata form section): add the type to `$script:MetadataProbeTypes`, its hardware names to `$script:MetadataHardware` and their pattern to `$script:MetadataHardwarePattern` / `$script:MetadataHardwareHint`, and at least one config to `$script:MetadataDefaultConfigs`. Then re-copy the profile on the rig (`Copy-Item ... $PROFILE -Force` and `. $PROFILE`).
2. **Checker** (`pipeline/metadata.py`): add the type to `KNOWN_PROBE_TYPES`. If its hardware names don't follow the `imec0`, `elecA` or `elecA_12` patterns, add a rule next to the existing ones in `validate`.
3. **Python processing** (`pipeline/`): write a new `RecordingProfile` subclass (copy `fhc.py` or `plexon.py` as a starting point) and register it in `RECORDING_PROFILE_MAP` in `pipeline/__init__.py`, keyed by the new `probe_type`.
4. **MATLAB** (`matlab/PROCESS_RECORDING.m`): add a branch for the new type next to the existing `neuropixel` / `plexon` / `fhc` ones.
5. Test on one session, then run `python pipeline/metadata.py check <session_folder>` on it.

Steps 1 and 2 are quick. Steps 3 and 4 are where the real work for new hardware goes.

---

## Protocol Files

Processing parameters are defined in `.json` protocol files stored at `/ix1/pmayo/protocols/`. A protocol specifies the preprocessing chain, motion correction settings, spike sorter parameters, and optional trimming thresholds. Example protocols live in `examples/protocols/`.

Outputs are organized by a hash computed from the protocol parameters, ensuring that results are reproducible and parameter changes automatically produce new output directories.

---

## Repository Structure

```
nhp-data-pipeline/
├── main_pipeline.py          # Entry points: preprocess, sort, postprocess, etc.
├── config.py                 # Cluster paths (data, envs, packages)
├── pipeline/
│   ├── base.py               # Abstract RecordingProfile base class
│   ├── neuropixel.py         # Neuropixel-specific processing
│   ├── plexon.py             # Plexon/Ripple processing
│   ├── fhc.py                # FHC/Ripple processing
│   ├── behavior.py           # Behavior-only processing
│   ├── si_tools.py           # SpikeInterface utilities
│   ├── sorting_plots.py      # Sorting quality plots
│   ├── si_plots.py           # SpikeInterface visualization
│   ├── ks_tools.py           # Kilosort output utilities
│   ├── path_utils.py         # Hash-based path management
│   ├── metadata.py           # Loads and checks metadata.json
│   └── catgt_utils.py        # CatGT preprocessing utilities
├── matlab/
│   ├── PROCESS_RECORDING.m   # Main MATLAB entry point
│   ├── parse_SortingToTbl.m  # Parse sorting output into table
│   ├── extract_lfpData.m     # LFP extraction
│   ├── match_syncPulses_RipToNP.m  # Ripple ↔ Neuropixel sync
│   └── ...                   # Additional helper scripts
├── submit_pipeline.sh        # Submits a stage, one job per probe
├── slurm/                    # SLURM script for each stage
│   ├── submit_preprocess.sh  # SLURM: preprocessing
│   ├── submit_trimming.sh    # SLURM: shake trimming
│   ├── submit_sorting.sh     # SLURM: spike sorting (GPU)
│   ├── submit_postprocess.sh # SLURM: postprocessing + metrics
│   ├── submit_sortingPlots.sh # SLURM: sorting quality plots
│   ├── submit_widgets.sh     # SLURM: SpikeInterface widgets (old)
│   ├── submit_plots.sh       # SLURM: task plots (old, replaced by submit_taskPlots.sh)
│   ├── submit_matlabTbl.sh   # SLURM: MATLAB table compilation
│   ├── submit_behavPlots.sh  # SLURM: behavior plots from the table
│   ├── submit_taskPlots.sh   # SLURM: task plots for every cluster from the table
│   └── share_with_lab.sh     # Gives the lab's group access to a session's files
├── examples/
│   ├── protocols/            # Example protocol JSON files
│   ├── metadata/             # Example session metadata files
│   ├── profiles/             # Windows rig PowerShell profile (post_rec, metadata form)
│   └── probes/               # Example probe geometry files
└── notebooks/                # Development and testing notebooks
```

---

## Cluster Setup

All jobs run on the **University of Pittsburgh H2P CRC cluster**. Raw data, tables and figs live at `/ix1/pmayo/lab_NHPdata/`. Neuropixel processing files live at `/vast/pmayo/lab_NHPdata/` (`PROCESSED_DATA_PATH` in `config.py`). The conda environment is at `/vast/pmayo/envs/NHPipe`.

To submit a full pipeline run for a session, run these from the repository folder, waiting for each stage to finish before starting the next. `submit_pipeline.sh` reads `metadata.json` and starts one job per probe:

```bash
# 1. Preprocess
bash submit_pipeline.sh preprocess <SESSION> <PROTOCOL>

# 2. Spike sort (GPU)
bash submit_pipeline.sh sorting <SESSION> <PROTOCOL>

# 3. Postprocess + quality metrics
bash submit_pipeline.sh postprocess <SESSION> <PROTOCOL>

# 4. Compile MATLAB table (one job for all probes)
sbatch slurm/submit_matlabTbl.sh <SESSION> <PROTOCOL>

# 5. Behavior plots (needs the finished table)
sbatch slurm/submit_behavPlots.sh <SESSION> <PROTOCOL>

# 6. Task plots for every cluster (needs the finished table)
sbatch slurm/submit_taskPlots.sh <SESSION> <PROTOCOL>
```

The SLURM settings for each stage (cores, GPUs, time) are in its script in `slurm/`.

Each stage ends by giving the lab's group read and write access to the session's folders on `/ix1` and `/vast` (`slurm/share_with_lab.sh`).

---

## Coming Soon

- Automated pipeline chaining (submit full workflow as a DAG with SLURM dependencies)
- Drift-corrected LFP extraction for Neuropixel recordings
- More thorough debugging jupyter notebook
- Full installation/debugging tutorials
- "Quick" versions of the pipeline for behavior only 
- Improved probe geometry tooling for custom FHC array configurations

---

## Questions?

For questions about this pipeline, contact **Kendra Noneman** — knoneman@andrew.cmu.edu
