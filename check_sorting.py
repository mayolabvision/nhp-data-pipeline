"""
Which GPU, and how many cores, should sorting use? Temporary test, run with check_sorting.sh.

1. Makes the preprocessed recording for 10 minutes of a session, as the sorting stage does.
2. Runs the sorting stage on it and measures how busy the GPUs and cores were.

The session's own results are not touched. Test files go in a new folder, deleted at the end.
"""
import os
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import pipeline.neuropixel as npx
from config import PROCESSED_DATA_PATH, PROTOCOLS_PATH
from main_pipeline import get_recording_profile, use_all_cores_in_workers
from spikeinterface.core import load

PIECE_START_SEC = 1800
PIECE_SEC = 600
CORES = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))


def core_seconds():
    usage = [resource.getrusage(who) for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    return sum(u.ru_utime + u.ru_stime for u in usage)


def main(session, protocol, probe_id):
    use_all_cores_in_workers()
    probe_id = int(probe_id)
    protocol_path = Path(PROTOCOLS_PATH) / f"{protocol}.json"
    profile = get_recording_profile(session, probe_id)(session, probe_id, protocol_path)
    profile.load_metadata()
    profile.load_protocol()
    profile.prep_session_data()
    if not (profile.preprocess_path / "params.json").is_file():
        raise RuntimeError("Run the preprocess stage first")

    raw = npx.read_spikeglx(profile.data_path, stream_name=f"imec{probe_id}.ap", load_sync_channel=False)
    fs = raw.get_sampling_frequency()
    full_sec = raw.get_num_samples() / fs
    piece_sec = int(min(PIECE_SEC, full_sec))
    start = int(min(PIECE_START_SEC, full_sec - piece_sec) * fs)
    end = start + int(piece_sec * fs)

    test_path = Path(PROCESSED_DATA_PATH).parent / f"sorting_test_{os.environ.get('SLURM_JOB_ID', os.getpid())}"
    test_path.mkdir()   # stops here if the folder already exists
    times = {}
    try:
        # Read the raw piece first, so jobs sharing /ix1 don't change the timing below
        clock = time.perf_counter()
        for s in range(start, end, int(fs)):
            raw.get_traces(start_frame=s, end_frame=min(s + int(fs), end)).sum()
        times["read raw data"] = time.perf_counter() - clock

        clock = time.perf_counter()
        recording = npx.get_preprocessed_recording(raw, profile.protocol, profile.preprocess_path)
        recording = profile._drop_sparse_channels(recording).frame_slice(start, end)
        npx.save_processed_recording(recording, test_path / "recording")
        times["make recording"] = time.perf_counter() - clock

        # Point the real sorting code at the piece and the test folder
        profile._load_preprocessed = lambda: load(test_path / "recording")
        profile.crop_startSec, profile.crop_endSec = 0, piece_sec
        profile.sorter_path = test_path / "sorting"
        profile.figs_path = test_path / "figs"
        profile.figs_path.mkdir()
        (profile.figs_path / "probe_motion_cutoff.png").touch()   # so it doesn't draw this plot

        gpu_log = test_path / "gpu.csv"
        with open(gpu_log, "w") as f:
            monitor = subprocess.Popen(["nvidia-smi", "--query-gpu=index,name,utilization.gpu,memory.used",
                                        "--format=csv,noheader,nounits", "-l", "1"], stdout=f)
        try:
            cpu, clock = core_seconds(), time.perf_counter()
            profile.spike_sorting()
            times["sort"] = time.perf_counter() - clock
            cores_used = (core_seconds() - cpu) / times["sort"]
        finally:
            monitor.terminate()
            monitor.wait()

        samples = {}
        for line in gpu_log.read_text().splitlines():
            parts = [p.strip() for p in line.split(",")]
            if len(parts) == 4 and parts[2].isdigit() and parts[3].isdigit():
                samples.setdefault((parts[0], parts[1]), []).append((int(parts[2]), int(parts[3])))
        n_units = len(np.unique(np.load(profile.sorter_path / "sorter_output" / "spike_clusters.npy")))
    finally:
        shutil.rmtree(test_path)

    print("\n================ RESULT ================")
    print(f"{os.environ.get('SLURM_JOB_PARTITION')}, {len(samples)} GPU(s), {CORES} cores, {piece_sec / 60:.0f} min of recording")
    for step, seconds in times.items():
        print(f"{step:15s} {seconds:6.0f} s")
    print(f"cores busy while sorting: {cores_used:.1f} of {CORES}")
    print(f"units found: {n_units}")
    print(f"most memory in main process: {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2:.0f} GB")
    for (index, name), values in samples.items():
        busy, memory = np.array(values).T
        print(f"GPU {index} ({name}): busy {busy.mean():.0f}% of the time, most memory {memory.max() / 1024:.1f} GB")


if __name__ == "__main__":
    main(*sys.argv[1:4])
