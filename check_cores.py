# Checks how many cores parallel workers really get, before and after loading the pipeline.
import os, sys, time
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

def busy(_):
    """Use one core for 5 s; return the CPU seconds this worker actually got."""
    t, c = time.time(), time.process_time()
    while time.time() - t < 5:
        pass
    return time.process_time() - c

def check(label):
    n = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")) - 1
    with ProcessPoolExecutor(n, mp_context=mp.get_context("fork")) as ex:
        cores = sum(ex.map(busy, range(n))) / 5
    print(f"{label}: {n} workers got {cores:.1f} cores in total; "
          f"allowed cores = {len(os.sched_getaffinity(0))}", flush=True)

if __name__ == "__main__":
    print({k: v for k, v in os.environ.items() if k.startswith(("OMP", "KMP", "MKL", "GOMP", "SLURM_CPU"))})
    check("1. before loading anything")
    sys.path.insert(0, os.getcwd())
    import main_pipeline
    check("2. after loading the pipeline")
    import numpy as np, torch
    a = np.random.rand(3000, 3000); a @ a
    torch.rand(3000, 3000) @ torch.rand(3000, 3000)
    check("3. after some matrix math")
