"""Lightweight phase timer for the ASSMD pipeline."""

from __future__ import annotations

import time
from contextlib import contextmanager
from typing import Generator


class Timer:
    """Context-manager-based phase timer.

    Usage::

        timer = Timer(enabled=True, fine=False)
        with timer.phase("ssm_load"):
            ...
        print(timer.report())   # {"ssm_load": 0.42}

    Coarse phases (``phase``) and fine phases (``phase_fine``) are recorded in
    separate accumulators so nesting them does not cause double-counting.

    When *fine* is False, :meth:`phase_fine` is a no-op so per-(i, sigma)
    inner-loop overhead is zero.

    GPU synchronize is NOT handled here; a subclass hook :meth:`_sync` can
    be overridden if GPU sync is needed before stopping the clock.
    """

    def __init__(self, enabled: bool = True, fine: bool = False) -> None:
        self._enabled = enabled
        self._fine = fine
        self._times: dict[str, float] = {}
        self._times_fine: dict[str, float] = {}

    @contextmanager
    def phase(self, name: str) -> Generator[None, None, None]:
        """Measure a named coarse phase.  No-op when Timer is disabled."""
        if not self._enabled:
            yield
            return
        self._sync()
        t0 = time.perf_counter()
        try:
            yield
        finally:
            self._sync()
            elapsed = time.perf_counter() - t0
            self._times[name] = self._times.get(name, 0.0) + elapsed

    @contextmanager
    def phase_fine(self, name: str) -> Generator[None, None, None]:
        """Fine-grained per-(i, sigma) phase measurement.

        Recorded in a separate accumulator (``_times_fine``) so that nesting
        inside a ``phase`` block does not inflate the coarse totals.

        No-op when *fine* is False or Timer is disabled, eliminating
        inner-loop overhead.
        """
        if not self._enabled or not self._fine:
            yield
            return
        self._sync()
        t0 = time.perf_counter()
        try:
            yield
        finally:
            self._sync()
            elapsed = time.perf_counter() - t0
            self._times_fine[name] = self._times_fine.get(name, 0.0) + elapsed

    def report(self) -> dict[str, float]:
        """Return accumulated phase durations in seconds.

        Coarse phases are returned at the top level; fine phases are nested
        under the ``"fine"`` key so callers can distinguish them.
        """
        result: dict = dict(self._times)
        if self._times_fine:
            result["fine"] = dict(self._times_fine)
        return result

    def _sync(self) -> None:  # noqa: PLR6301
        """GPU synchronize hook.  Override in a GPU-aware subclass."""
