# si_utils.py
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import copy
import json
from pathlib import Path
import numpy as np
import pandas as pd
import math
from scipy.signal import savgol_filter
from scipy.ndimage import gaussian_filter1d

from .path_utils import print_time, get_peaks_path, save_params
from spikeinterface.core import set_global_job_kwargs, BaseRecording
from spikeinterface.extractors import get_neo_streams, read_spikeglx
from spikeinterface.preprocessing import apply_preprocessing_pipeline, bandpass_filter, compute_motion
from spikeinterface.core.motion import Motion
from spikeinterface.core.template_tools import get_template_extremum_channel
from spikeinterface.qualitymetrics import get_quality_metric_list
from spikeinterface.sortingcomponents.peak_detection import detect_peaks
from spikeinterface.sortingcomponents.peak_localization import localize_peaks
from spikeinterface.sortingcomponents.motion import estimate_motion, correct_motion_on_peaks, InterpolateMotionRecording

cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
global_job_kwargs = dict(n_jobs=int(cpus - 1), chunk_duration='5s', progress_bar=True)
set_global_job_kwargs(**global_job_kwargs)

def load_or_compute_peaks(preprocess_path, recording, protocol):
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
    job_kwargs = dict(chunk_duration="2s", n_jobs=int(cpus - 1), progress_bar=True)

    peaks_folder = get_peaks_path(preprocess_path, protocol)
    peaks_path = peaks_folder / "peaks.npy"
    peak_locs_path = peaks_folder / "peak_locations.npy"
    params_path = peaks_folder / "params.json"   # written last, so it means both files are complete

    if params_path.exists():
        print("Loading existing peaks and peak locations (same detection and localization settings).")
        peaks = np.load(peaks_path, allow_pickle=True)
        peak_locations = np.load(peak_locs_path, allow_pickle=True)
    else:
        print("Calculating peaks and peak locations...")
        peaks = detect_peaks(recording=recording, **protocol['detect_kwargs'], **job_kwargs)
        peak_locations = localize_peaks(recording, peaks, **protocol['localize_peaks_kwargs'], **job_kwargs)
        
        os.makedirs(peaks_folder, exist_ok=True)
        np.save(peaks_path, peaks)
        np.save(peak_locs_path, peak_locations)
        save_params(params_path, {key: protocol[key] for key in ("detect_kwargs", "localize_peaks_kwargs")})
        print_time(f"{len(peaks)} peaks found and saved")

    return peaks, peak_locations

def detect_motion_cutoffs(recording, self):
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
    job_kwargs = dict(chunk_duration="2s", n_jobs=int(cpus - 2), progress_bar=True)
    
    save_path = Path(self.shake_path)
    if not (save_path / 'motion.npy').is_file():
        depths = recording.get_channel_locations()
        max_depth = int(depths.max(axis=0)[1]) 

        est_kwargs = dict(self.protocol["shake_trimming"].get("estimate_motion_kwargs", {}))
        est_kwargs["win_scale_um"] = max_depth
        preset = est_kwargs.pop("method", "medicine")

        # Uses only the shake_trimming settings, separate from motion correction in preprocessing
        pp_recording = apply_preprocessing_pipeline(recording, self.protocol["shake_trimming"]["preprocessing"])
        motion = compute_motion(pp_recording,
                    preset=preset,
                    detect_kwargs=self.protocol["shake_trimming"].get("detect_kwargs", {}),
                    localize_peaks_kwargs=self.protocol["shake_trimming"].get("localize_peaks_kwargs", {}),
                    estimate_motion_kwargs=est_kwargs, **job_kwargs
                    )

        print_time("motion estimated")
        np.save(save_path / 'motion.npy', motion.displacement[0])
        np.save(save_path / 'time_bins.npy', motion.temporal_bins_s[0])
        np.save(save_path / 'depth_bins.npy', motion.spatial_bins_um)
    
    motion = np.load(save_path / 'motion.npy')
    time_bins = np.load(save_path / 'time_bins.npy')
    depth_bins = np.load(save_path / 'depth_bins.npy')

    time_bins = time_bins - time_bins[0]       # start time (in sec) at 0
    motion = (motion - motion[0]).squeeze()    # initial motion at 0 µm

    crop_endSec = find_motion_window(time_bins, motion, **self.protocol["shake_trimming"]["window_params"])

    return crop_endSec

def find_motion_window(time_bins, motion,
                       min_duration=1800,
                       ratio_threshold=6,
                       smooth_sigma=50,
                       padding_sec=5,
                       min_jump_um=10):
    """
    Find the motion window based on large jumps in the motion trace.
    - end_time is determined by the first jump that exceeds the threshold
      while respecting min_duration.
    """
    time_bins = np.asarray(time_bins)
    motion = np.asarray(motion).squeeze()

    motion_s = gaussian_filter1d(motion, sigma=smooth_sigma)
    dm = np.abs(np.diff(motion_s))

    typical = np.median(dm)
    if typical == 0:
        typical = np.mean(dm)

    jump_idx = np.where(dm > ratio_threshold * typical)[0]

    # always start at the first time bin
    start_time = time_bins[0]
    end_time = time_bins[-1]

    if len(jump_idx) == 0:
        return time_bins[-1]

    for idx in jump_idx:
        if idx < 10:
            continue

        jump_time = time_bins[idx]

        # compute mean motion before and after the jump
        mean_before = np.mean(motion_s[max(0, idx-1000):idx])
        mean_after  = np.mean(motion_s[idx:min(len(motion_s), idx+1000)])

        if abs(mean_after - mean_before) < min_jump_um:
            continue  # ignore small jumps

        # enforce minimum duration
        if jump_time - start_time >= min_duration:
            end_time = jump_time
            break

    # final safeguard
    if end_time - start_time < min_duration:
        return time_bins[-1]

    return end_time - padding_sec
 
def run_motion_correction(raw_recording, protocol, preprocess_path):
    """Estimate the motion and save it. get_preprocessed_recording is what applies it."""
    os.makedirs(preprocess_path, exist_ok=True)
    
    if not (preprocess_path / 'motion.npy').exists():
        pp_recording1 = apply_preprocessing_pipeline(raw_recording, protocol['motion_correction']['preprocessing'])

        peaks, peak_locations = load_or_compute_peaks(preprocess_path, pp_recording1, protocol['motion_correction'])

        if (protocol['motion_correction']['estimate_motion_kwargs']).get('win_scale_um') == 666:
            prb = raw_recording.get_probe().to_dataframe()
            prb = prb.sort_values('y')
            yp = np.diff(prb.y.values)
            ypitch = float(yp[yp > 0].min())
            print(f"ypitch = {ypitch} um")
            
            win_scale_um = math.ceil((prb.y.values.max() - prb.y.values.min()) / 2)
            protocol['motion_correction']['estimate_motion_kwargs']['win_scale_um'] = win_scale_um
            print(f"win_scale_um = {win_scale_um} um")

        motion_object = estimate_motion(
                            recording=pp_recording1,
                            peaks=peaks,
                            peak_locations=peak_locations,
                            **protocol['motion_correction']['estimate_motion_kwargs'])

        print_time("motion estimated")
        np.save(preprocess_path / 'motion.npy', motion_object.displacement)
        np.save(preprocess_path / 'time_bins.npy', motion_object.temporal_bins_s)
        np.save(preprocess_path / 'depth_bins.npy', motion_object.spatial_bins_um)

        mc_peak_locations = correct_motion_on_peaks(
                                peaks=peaks,
                                peak_locations=peak_locations,
                                motion=motion_object,
                                recording=pp_recording1)
        np.save(preprocess_path / 'mc_peak_locations.npy', mc_peak_locations)
        print_time("motion-corrected peak locations saved")

def get_preprocessed_recording(raw_recording, protocol, preprocess_path):
    """
    The recording with the protocol's preprocessing steps, and motion correction if it has any.
    Nothing is computed until the recording is saved or read.
    """
    steps = copy.deepcopy(protocol["preprocessing"])

    # Finding bad channels uses random pieces of the recording, so save the answer. Otherwise
    # making the recording again could remove different channels.
    bad_channels_path = Path(preprocess_path).parent.parent / "bad_channels.json"
    finds_bad_channels = "detect_and_remove_bad_channels" in steps
    if finds_bad_channels and bad_channels_path.is_file():
        with open(bad_channels_path) as f:
            steps["detect_and_remove_bad_channels"]["bad_channel_ids"] = json.load(f)

    pp_recording = apply_preprocessing_pipeline(raw_recording, steps)

    if finds_bad_channels and not bad_channels_path.is_file():
        bad_channels = np.setdiff1d(raw_recording.channel_ids, pp_recording.channel_ids).tolist()
        print(f"Bad channels removed: {bad_channels}")
        with open(bad_channels_path, "w") as f:
            json.dump(bad_channels, f)

    if not protocol.get("motion_correction"):
        return pp_recording

    motion = np.load(preprocess_path / 'motion.npy')
    time_bins = np.load(preprocess_path / 'time_bins.npy')
    depth_bins = np.load(preprocess_path / 'depth_bins.npy')
    motion_object = Motion(
        displacement=[motion[0]],
        temporal_bins_s=[time_bins[0]],
        spatial_bins_um=depth_bins,
    )

    # Use interpolation to correct for estimated motion
    return InterpolateMotionRecording(
        pp_recording.astype(float),
        motion_object,
        **protocol['motion_correction']['interpolate_motion_kwargs']
    )


def apply_pp_pipeline(raw_recording, protocol):
    pp_recording = apply_preprocessing_pipeline(raw_recording, protocol["preprocessing"])
    pp_recording = pp_recording.astype(float)

    return pp_recording

def save_processed_recording(recording, preprocess_path):
    recording = recording.astype(int)
    recording = recording.save(folder=preprocess_path, format='binary', dtype='int16', overwrite=True)
    print_time("preprocessed recording saved")
    
    return recording


def get_mean_waveforms(analyzer):
    """
    Returns mean waveform on the best (largest) channel for each unit.
    Output shape per unit: (n_samples,)
    """
    wf_ext = analyzer.get_extension("waveforms")
    best_channels = get_template_extremum_channel(analyzer, outputs="index")
    mean_wfs = {}

    for unit_id in analyzer.unit_ids:
        # Only the channels near the unit are saved, in the probe's channel order
        wfs = wf_ext.get_waveforms_one_unit(unit_id)  # (n_spikes, n_samples, n_channels_sparse)

        if wfs is None or wfs.shape[0] == 0:
            mean_wfs[unit_id] = np.array([])
            continue

        if analyzer.sparsity is None:
            best = best_channels[unit_id]
        else:
            saved_channels = analyzer.sparsity.unit_id_to_channel_indices[unit_id]
            best = list(saved_channels).index(best_channels[unit_id])
        mean_wfs[unit_id] = wfs[:, :, best].mean(axis=0)

    return mean_wfs


def get_mean_templates(analyzer, operator="average"):
    """
    Returns the mean template on the best (largest) channel for each unit.
    Output shape per unit: (n_samples,)
    """
    tmpl_ext = analyzer.get_extension("templates")
    best_channels = get_template_extremum_channel(analyzer, outputs="index")
    mean_tmpls = {}

    for unit_id in analyzer.unit_ids:
        # (n_samples, n_channels), with every channel on the probe
        tmpl = tmpl_ext.get_unit_template(unit_id, operator=operator)

        if tmpl is None or tmpl.shape[0] == 0:
            mean_tmpls[unit_id] = np.array([])
            continue

        mean_tmpls[unit_id] = tmpl[:, best_channels[unit_id]]

    return mean_tmpls

######################################################################################################

def update_metric_names(quality_metrics):
    """
    SpikeInterface 0.104 computes l_ratio and isolation_distance together, as "mahalanobis", and
    stops with an error if a protocol uses the old names. The output columns are still called
    l_ratio and isolation_distance. Older versions of SpikeInterface get the protocol as it is.
    """
    if "mahalanobis" not in get_quality_metric_list():
        return dict(quality_metrics)

    renamed = {}
    for name, params in quality_metrics.items():
        name = "mahalanobis" if name in ("l_ratio", "isolation_distance") else name
        renamed[name] = {**renamed.get(name, {}), **params}
    return renamed

######################################################################################################

def find_missing_extensions(extensions_dir, requested_extensions):
    """
    Compare the requested extensions against the existing ones in `extensions_dir`
    and return a dictionary of the missing extensions.
    """
    # Get all folder names in the extensions directory
    existing = {name for name in os.listdir(extensions_dir)
                if os.path.isdir(os.path.join(extensions_dir, name))}
    
    # Keep only requested ones that are NOT in existing
    missing = {k: v for k, v in requested_extensions.items() if k not in existing}
    
    return missing

######################################################################################################
def add_extension_arrays_to_metrics(extensions_path: Path, metrics: pd.DataFrame) -> pd.DataFrame:
    """
    Loop through extension directories in `extensions_path`, find .npy files
    whose shape[0] matches the number of rows in `metrics`, and add them as new columns.

    Each .npy filename (without extension) becomes the column name.
    If the file has extra dimensions beyond the first, the row stores that subarray.
    """
    n_rows = metrics.shape[0]

    skip_dirs = {"templates", "correlograms", "principal_components"}

    for ext_dir in extensions_path.iterdir():
        if ext_dir.is_dir() and ext_dir.name not in skip_dirs:
            for npy_file in ext_dir.glob("*.npy"):
                data = np.load(npy_file, allow_pickle=True)

                # Only add if first dimension matches
                if data.shape[0] == n_rows:
                    col_name = npy_file.stem  # filename without ".npy"

                    # If data is more than 1D, keep row-wise slices as arrays
                    if data.ndim > 1:
                        metrics.loc[:, col_name] = [row for row in data]
                    else:
                        metrics[col_name] = data

    return metrics


def select_sparse_contacts(recording, target_spacing_um=200, column=None):
    """
    Select contacts spaced ~target_spacing_um apart vertically, to emulate a probe
    recorded at a sparser electrode pitch (e.g. pretending a densely-recorded probe
    only has contacts every target_spacing_um microns).

    Parameters
    ----------
    recording : SpikeInterface Recording
    target_spacing_um : float
        Desired vertical spacing between kept rows of contacts.
    column : str or None
        'left' or 'right' to restrict the kept rows to a single probe column.
        Default (None) considers every column, keeping all contacts (from any
        column) that land on a selected row.

    Returns
    -------
    keep_channel_ids
    remove_channel_ids
    """

    probe = recording.get_probe()
    channel_ids = recording.channel_ids

    positions = probe.contact_positions
    xs = positions[:, 0]
    ys = positions[:, 1]

    # ---------------------------
    # 1. Which contacts' y-positions define the candidate rows
    # ---------------------------
    if column is not None:
        unique_x = np.unique(xs)

        if len(unique_x) < 2:
            raise ValueError("Probe does not appear to have multiple columns.")

        if column == "left":
            row_mask = np.isclose(xs, np.min(unique_x))
        elif column == "right":
            row_mask = np.isclose(xs, np.max(unique_x))
        else:
            raise ValueError("column must be 'left', 'right', or None")
    else:
        row_mask = np.ones(len(channel_ids), dtype=bool)

    # ---------------------------
    # 2. Select rows (unique y-positions) ~target_spacing_um apart
    # ---------------------------
    row_ys = np.unique(ys[row_mask])

    keep_ys = [row_ys[0]]
    for y in row_ys[1:]:
        if (y - keep_ys[-1]) >= target_spacing_um:
            keep_ys.append(y)
    keep_ys = np.array(keep_ys)

    # ---------------------------
    # 3. Keep every contact (any column) that lands on a selected row
    # ---------------------------
    keep_mask = np.isin(ys, keep_ys)
    keep_channel_ids = channel_ids[keep_mask]
    remove_channel_ids = channel_ids[~keep_mask]

    return keep_channel_ids, remove_channel_ids
