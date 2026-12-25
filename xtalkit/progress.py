"""Progress lines and worker pools for long batch jobs."""

from __future__ import annotations

import concurrent.futures as cf
import multiprocessing as mp
import os
import sys
import time


def _clock(seconds: float) -> str:
    seconds = int(seconds)
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    if hours:
        return f"{hours}h{minutes:02d}m"
    return f"{minutes}m{secs:02d}s"


class Progress:
    """``label: done/total (percent) elapsed, remaining`` on stderr.

    A terminal gets one line rewritten in place; a redirected stream gets a new
    line at most every ``every`` seconds, so log files stay short.
    """

    def __init__(self, label: str, total: int, every: float = 10.0, stream=None):
        self.label, self.total, self.every = label, max(int(total), 1), every
        self.stream = stream or sys.stderr
        self.tty = bool(getattr(self.stream, "isatty", lambda: False)())
        self.start = time.monotonic()
        self.last = self.start
        self.done = 0
        self._write(final=False)

    def _write(self, final: bool) -> None:
        elapsed = time.monotonic() - self.start
        text = (f"[进度] {self.label}: {self.done}/{self.total} "
                f"({100 * self.done / self.total:.0f}%)，已用 {_clock(elapsed)}")
        if 0 < self.done < self.total:
            left = elapsed * (self.total - self.done) / self.done
            text += f"，预计还需 {_clock(left)}"
        if self.tty:
            self.stream.write(f"\r\033[K{text}" + ("\n" if final else ""))
        else:
            self.stream.write(text + "\n")
        self.stream.flush()

    def update(self, done: int) -> None:
        done = min(int(done), self.total)
        now = time.monotonic()
        final = done >= self.total and self.done < self.total
        self.done = done
        if final or now - self.last >= (0.5 if self.tty else self.every):
            self.last = now
            self._write(final)


def worker_count(jobs: int) -> int:
    """``--jobs`` value to a number of processes; 0 means every core."""
    if jobs < 0:
        raise ValueError("--jobs must be >= 0")
    if jobs:
        return jobs
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def process_pool(workers: int, initializer=None, initargs=()):
    """A process pool whose workers each use a single linear-algebra thread.

    Workers are spawned, so the thread limits are in place before they import
    numpy; otherwise many workers times many threads would swamp the machine.
    """
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    return cf.ProcessPoolExecutor(
        max_workers=workers, mp_context=mp.get_context("spawn"),
        initializer=initializer, initargs=initargs)
