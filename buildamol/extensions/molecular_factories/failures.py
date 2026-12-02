"""
Opt-in recording of failed pipeline runs in the optimisers.

By default the optimisers are forgiving: a parameter vector whose pipeline run (or scoring)
raises an error is skipped and only counted (``optimizer.n_failures``). With
``record_failures=True`` every failure is kept with its parameter vector, the error and the
trace of the run, so it can be inspected afterwards::

    opt = mf.Optimizer(pipeline, score, record_failures=True)
    opt.run("pso", steps=50)
    print(opt.failure_summary())          # where and why runs failed, most frequent first
    opt.failures[0].explain()             # the trace of one failed run
    pipeline.explain(opt.failures[0].params)  # re-run it
"""

from __future__ import annotations

import threading
import traceback as _traceback
from collections import Counter

import numpy as np

from . import trace as _tr

__all__ = ["Failure", "FailureLog"]


class Failure:
    """
    One failed evaluation of an optimiser.

    Attributes
    ----------
    params : np.ndarray or None
        The parameter vector of the run (pass it to ``pipeline.explain(params)`` to re-run it).
    stage : str
        ``"pipeline"`` if the pipeline raised the error, ``"scoring"`` if the scoring
        (or objectives) function did.
    error : BaseException
        The exception (without its traceback frames, see ``traceback`` for the text).
    traceback : str
        The formatted traceback.
    trace : Trace or None
        The trace of the pipeline run (None if tracing is switched off, or for batch scoring).
    """

    __slots__ = ("params", "stage", "error", "traceback", "trace")

    def __init__(self, params, stage, error, trace=None):
        self.params = None if params is None else np.array(params)
        self.stage = stage
        self.traceback = "".join(
            _traceback.format_exception(type(error), error, error.__traceback__)
        )
        # the frames keep every local variable of the failed run alive (molecules, contexts ...)
        error.__traceback__ = None
        self.error = error
        self.trace = trace

    @property
    def location(self) -> str:
        """Where the error was raised, e.g. ``Connect > FindLinkerAtoms('any')`` or ``scoring``."""
        if self.stage != "pipeline":
            return self.stage
        if self.trace is not None and self.trace.failed is not None:
            return self.trace.failed.path
        return "pipeline"

    @property
    def message(self) -> str:
        return f"{type(self.error).__name__}: {_tr._first_line(self.error)}"

    def explain(self, file=None):
        """Print the trace of the failed run (or the error, if there is no trace)."""
        import sys

        file = file or sys.stdout
        if self.trace is not None:
            self.trace.show(file=file)
            if self.stage != "pipeline":
                print(f"\nFAILED in {self.stage}: {self.message}", file=file)
        else:
            print(f"FAILED in {self.location}: {self.message}", file=file)

    def __repr__(self):
        return f"Failure({self.location}: {self.message})"


class FailureLog:
    """
    The failures recorded by an optimiser (a list of `Failure`).

    Parameters
    ----------
    limit : int, optional
        Keep at most this many failures (the first ones). All failures are still counted
        in the summary.
    """

    def __init__(self, limit: int = None):
        self.limit = limit
        self.records: list[Failure] = []
        self.counts: Counter = Counter()
        self._lock = threading.Lock()

    def add(self, params, stage, error, trace=None):
        failure = Failure(params, stage, error, trace)
        with self._lock:
            self.counts[(failure.location, type(error).__name__)] += 1
            if self.limit is None or len(self.records) < self.limit:
                self.records.append(failure)
        return failure

    def clear(self):
        with self._lock:
            self.records.clear()
            self.counts.clear()

    @property
    def total(self) -> int:
        """The number of failures (including those not kept because of the limit)."""
        return sum(self.counts.values())

    def where(self, location: str) -> list:
        """The recorded failures raised in the given location (a substring of it)."""
        return [f for f in self.records if location in f.location]

    def summary(self, n: int = 10) -> str:
        """The most frequent failure locations and errors, with an example message each."""
        total = self.total
        if not total:
            return "no failures"
        lines = [f"{total} failed evaluations"]
        width = max(len(loc) for loc, _ in self.counts) if self.counts else 0
        width = min(width, 70)
        for (location, error), count in self.counts.most_common(n):
            example = next(
                (
                    f
                    for f in self.records
                    if f.location == location and type(f.error).__name__ == error
                ),
                None,
            )
            message = f"  e.g. {_tr._first_line(example.error)}" if example else ""
            lines.append(f"  {count:>6}  {location:<{width}}  {error}{message}")
        if len(self.counts) > n:
            lines.append(f"  ... and {len(self.counts) - n} other kinds")
        return "\n".join(lines)

    def __len__(self):
        return len(self.records)

    def __iter__(self):
        return iter(list(self.records))

    def __getitem__(self, index):
        return self.records[index]

    def __repr__(self):
        return self.summary()


class FailureRecording:
    """Mixin for the optimisers: count failed evaluations and optionally record them."""

    def _init_failures(self, record_failures):
        self._failure_lock = threading.Lock()
        self.n_failures = 0
        self.failures = None
        self.record_failures = record_failures

    @property
    def record_failures(self):
        """
        Whether failed evaluations are recorded in ``failures`` (``True``, or an int to keep at
        most that many). Can be switched on or off between runs.
        """
        return self._record_failures

    @record_failures.setter
    def record_failures(self, value):
        if value is None:
            value = False
        if isinstance(value, bool):
            limit = None
        else:
            limit = int(value)
            value = limit > 0
        self._record_failures = value
        if value:
            if self.failures is None:
                self.failures = FailureLog(limit)
            else:
                self.failures.limit = limit

    def _failed(self, params, stage, error, trace=None):
        with self._failure_lock:
            self.n_failures += 1
        if self._record_failures:
            self.failures.add(params, stage, error, trace)

    def failure_summary(self, n: int = 10) -> str:
        """Where and why evaluations failed (requires ``record_failures``)."""
        if self.failures is None:
            return (
                f"{self.n_failures} failed evaluations (create the optimiser with "
                "record_failures=True to see where and why)"
            )
        return self.failures.summary(n)
