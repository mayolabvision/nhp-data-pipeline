# Checks how many cores parallel workers really get, before and after loading the pipeline.
# check_cores.sh runs this several times, each with a different possible fix.
import os, sys, time
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

def busy(_):
    """Use one core for 5 s; return the CPU seconds this worker got and its number of allowed cores."""
    t, c = time.time(), time.process_time()
    while time.time() - t < 5:
        pass
    return time.process_time() - c, len(os.sched_getaffinity(0))

def check(label, **pool_kwargs):
    n = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")) - 1
    with ProcessPoolExecutor(n, mp_context=mp.get_context("fork"), **pool_kwargs) as ex:
        results = list(ex.map(busy, range(n)))
    cores = sum(r[0] for r in results) / 5
    print(f"  {label}: {n} workers got {cores:.1f} cores (each worker is allowed "
          f"{min(r[1] for r in results)}-{max(r[1] for r in results)})", flush=True)

if __name__ == "__main__":
    print("KMP_AFFINITY =", os.environ.get("KMP_AFFINITY", "(not set)"), flush=True)
    sys.path.insert(0, os.getcwd())
    import main_pipeline
    check("pipeline loaded")
    if "KMP_AFFINITY" not in os.environ:
        everything = os.sched_getaffinity(0)
        check("pipeline loaded, workers reset", initializer=os.sched_setaffinity, initargs=(0, everything))
        with open("/proc/self/maps") as f:
            libs = {line.split()[-1] for line in f if "omp" in os.path.basename(line.split()[-1])}
        print("  OpenMP libraries:", *sorted(libs), sep="\n    ", flush=True)
