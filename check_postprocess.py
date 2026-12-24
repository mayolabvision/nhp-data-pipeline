"""
Which postprocessing steps are slow? Temporary test, run with check_postprocess.sh.

Runs each step in the protocol on its own, on 10 minutes of a sorted session, and measures
its time, how many cores were busy, and the most memory in use. The session's own files are
only read. Everything new goes in the test folder, which check_postprocess.sh deletes.
"""
import os
import resource
import sys
import threading
import time
from pathlib import Path

import psutil

from config import PROTOCOLS_PATH
from main_pipeline import get_recording_profile, use_all_cores_in_workers
from spikeinterface.core import create_sorting_analyzer, load
from spikeinterface.core.sortinganalyzer import _sort_extensions_by_dependency
from spikeinterface.qualitymetrics import compute_quality_metrics

PIECE_START_SEC = 1800
PIECE_SEC = 600
CORES = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
results = []


def core_seconds():
    usage = [resource.getrusage(who) for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    return sum(u.ru_utime + u.ru_stime for u in usage)


def memory_in_use():
    """GB used by this process and its workers, counting shared memory once."""
    total = 0
    me = psutil.Process()
    for process in [me] + me.children(recursive=True):
        try:
            total += process.memory_full_info().pss
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass   # a worker that just finished
    return total / 1024**3


def measure(name, function):
    most_memory = [0]
    finished = threading.Event()

    def watch():
        while not finished.is_set():
            most_memory[0] = max(most_memory[0], memory_in_use())
            finished.wait(2)

    watcher = threading.Thread(target=watch, daemon=True)
    cpu, clock = core_seconds(), time.perf_counter()
    watcher.start()
    error = ""
    try:
        return function()
    except Exception as e:   # keep going, so one bad step doesn't lose the rest
        error = f"  FAILED: {type(e).__name__}: {e}"
    finally:
        seconds = time.perf_counter() - clock
        finished.set()
        watcher.join()
        line = f"{name:22s} {seconds:7.0f} s   {(core_seconds() - cpu) / seconds:5.1f} cores busy   {most_memory[0]:5.0f} GB{error}"
        results.append(line)
        print(f"\nSTEP {line}", flush=True)


def main(test_path, session, protocol, probe_id):
    use_all_cores_in_workers()
    probe_id = int(probe_id)
    profile = get_recording_profile(session, probe_id)(session, probe_id, Path(PROTOCOLS_PATH) / f"{protocol}.json")
    profile.load_metadata()
    profile.load_protocol()
    profile.prep_session_data()
    if not (profile.sorter_path / "params.json").is_file():
        raise RuntimeError("Run the sorting stage first")
    if not (profile.recording_path / "params.json").is_file():
        raise RuntimeError("Run the preprocess stage first")

    recording = load(profile.recording_path)
    sorting = load(profile.sorter_path)
    fs = recording.get_sampling_frequency()
    n_samples = recording.get_num_samples()
    n_piece = min(int(PIECE_SEC * fs), n_samples)
    start = min(int(PIECE_START_SEC * fs), n_samples - n_piece)
    recording = recording.frame_slice(start, start + n_piece)
    sorting = sorting.frame_slice(start, start + n_piece).remove_empty_units()
    n_spikes = sum(sorting.count_num_spikes_per_unit(outputs="dict").values())
    print(f"{n_piece / fs / 60:.0f} min of {n_samples / fs / 60:.0f}, {sorting.get_num_units()} units, {n_spikes} spikes, "
          f"{recording.get_num_channels()} channels, {CORES} cores")

    analyzer = measure("create analyzer", lambda: create_sorting_analyzer(
        sorting=sorting, recording=recording, format="binary_folder", sparse=True,
        return_in_uV=True, folder=Path(test_path) / "analyzer"))
    if analyzer is None:
        return

    job_kwargs = dict(n_jobs=CORES - 1, chunk_duration="1s", progress_bar=True)
    for name, params in _sort_extensions_by_dependency(profile.protocol["postprocessing"]).items():
        measure(name, lambda: analyzer.compute({name: params}, **job_kwargs))

    if profile.protocol.get("quality_metrics"):
        params = profile.protocol["quality_metrics"]
        measure("quality metrics", lambda: compute_quality_metrics(analyzer, metric_names=list(params), metric_params=params))

    print("\n================ RESULT ================")
    print(f"{CORES} cores, {n_piece / fs / 60:.0f} min of recording, {sorting.get_num_units()} units, {n_spikes} spikes")
    print("\n".join(results))


if __name__ == "__main__":
    main(*sys.argv[1:5])
