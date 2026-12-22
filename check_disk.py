"""
Is /vast faster than /ix1 for our jobs? Temporary test, run with check_disk.sh.

1. Preprocesses 10-minute pieces of a real recording, saving half to each disk.
2. Reads those saved pieces back, which is what sorting and postprocessing do.

Raw data is only read. Test files go in new folders, which are deleted at the end.
"""
import json
import os
import shutil
import sys
import time
from multiprocessing import Pool
from pathlib import Path

from main_pipeline import use_all_cores_in_workers
from config import RAW_DATA_PATH, PROTOCOLS_PATH
from spikeinterface.extractors import read_spikeglx
from spikeinterface.preprocessing import apply_preprocessing_pipeline

DISKS = {"ix1": "/ix1/pmayo", "vast": "/vast/pmayo"}
ORDER = ["ix1", "vast", "vast", "ix1"]   # so a slow spell doesn't hit only one disk
PIECE_SEC = 600
N_JOBS = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")) - 1
READ_SIZE = 64 * 1024**2


def forget_file(path):
    """Finish writing the file, then drop this node's in-memory copy so reads come from the disk."""
    fd = os.open(path, os.O_RDWR)
    os.fsync(fd)
    os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
    os.close(fd)


def read_piece(args):
    path, start = args
    with open(path, "rb", buffering=0) as f:
        f.seek(start)
        return len(f.read(READ_SIZE))


def main(session, protocol, probe):
    use_all_cores_in_workers()
    data_path = Path(RAW_DATA_PATH) / session / f"{session}_{probe}"
    with open(Path(PROTOCOLS_PATH) / f"{protocol}.json") as f:
        steps = json.load(f)["preprocessing"]

    raw = read_spikeglx(data_path, stream_name=f"{probe}.ap", load_sync_channel=False)
    fs = raw.get_sampling_frequency()
    # A different piece each time, so no run gets raw data that is already in memory
    piece_sec = min(PIECE_SEC, raw.get_total_duration() / len(ORDER))
    recording = apply_preprocessing_pipeline(raw, steps).astype(int)

    folder_name = f"disk_test_{os.environ.get('SLURM_JOB_ID', os.getpid())}"
    folders = {disk: Path(root) / folder_name for disk, root in DISKS.items()}
    speeds = {disk: {"save": [], "read": []} for disk in DISKS}

    made = []
    try:
        for folder in folders.values():
            folder.mkdir()   # stops here if the folder already exists
            made.append(folder)

        saved = []
        for i, disk in enumerate(ORDER):
            piece = recording.frame_slice(int(i * piece_sec * fs), int((i + 1) * piece_sec * fs))
            out = folders[disk] / f"piece{i}"
            start = time.perf_counter()
            piece.save(folder=out, format="binary", dtype="int16", n_jobs=N_JOBS, chunk_duration="5s", progress_bar=False)
            files = list(out.glob("*.raw"))
            for file in files:
                forget_file(file)
            seconds = time.perf_counter() - start
            size = sum(file.stat().st_size for file in files)
            speeds[disk]["save"].append(size / 1e6 / seconds)
            saved.append((disk, files[0], size))
            print(f"preprocess + save to {disk:5s} {size / 1e9:5.1f} GB in {seconds:6.1f} s = {size / 1e6 / seconds:6.0f} MB/s", flush=True)

        with Pool(N_JOBS) as pool:
            for disk, file, size in saved:
                start = time.perf_counter()
                n_read = sum(pool.imap_unordered(read_piece, [(file, s) for s in range(0, size, READ_SIZE)]))
                seconds = time.perf_counter() - start
                assert n_read == size, f"only read {n_read} of {size} bytes"
                speeds[disk]["read"].append(size / 1e6 / seconds)
                print(f"read back from       {disk:5s} {size / 1e9:5.1f} GB in {seconds:6.1f} s = {size / 1e6 / seconds:6.0f} MB/s", flush=True)
    finally:
        for folder in made:
            shutil.rmtree(folder)

    print("\nAVERAGE (MB/s, higher is faster)")
    for step in ("save", "read"):
        ix1, vast = (sum(speeds[d][step]) / len(speeds[d][step]) for d in ("ix1", "vast"))
        print(f"{step}:  ix1 {ix1:6.0f}   vast {vast:6.0f}   vast is {vast / ix1:.1f}x the speed of ix1")


if __name__ == "__main__":
    main(*sys.argv[1:4])
