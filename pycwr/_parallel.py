"""Bound per-volume parallelism and allow callers to opt out."""
import os


def worker_count():
    value = os.environ.get("PYCWR_NUM_THREADS")
    if value is not None:
        try:
            workers = int(value)
        except ValueError:
            workers = 0
        if workers < 1:
            raise ValueError("PYCWR_NUM_THREADS must be a positive integer")
        return min(workers, 32)
    count = getattr(os, "process_cpu_count", os.cpu_count)() or 1
    if hasattr(os, "sched_getaffinity"):
        try:
            count = min(count, len(os.sched_getaffinity(0)))
        except OSError:
            pass  # Affinity queries can be restricted in containers.
    return max(1, min(count, 4))
