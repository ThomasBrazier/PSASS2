"""Progress of the analysis: contigs done and share of the genome length analysed."""

from __future__ import annotations

import logging
import sys
from collections import Counter
from collections.abc import Iterable
from types import TracebackType

from tqdm import tqdm

log = logging.getLogger("pypsass")

LOG_STEP = 0.05  # without a terminal, a log line every 5% of the genome


class Progress:
    """Counts the chunks done; a contig is done when all its chunks are.

    On a terminal, shows a bar. Otherwise (e.g. a cluster job log), logs a line every
    ``LOG_STEP`` of the genome length. ``enabled=False`` shows nothing.
    """

    def __init__(self, chunks: Iterable[tuple[str, int]], enabled: bool = True) -> None:
        """``chunks``: the ``(contig, bp)`` of every chunk to analyse."""
        chunks = list(chunks)
        self._left = Counter(contig for contig, _ in chunks)
        self.n_contigs = len(self._left)
        self.total_bp = sum(bp for _, bp in chunks)
        self.contigs_done = 0
        self.bp_done = 0
        self._enabled = enabled
        self._next_log = LOG_STEP
        self._bar = tqdm(
            total=self.total_bp,
            unit="bp",
            unit_scale=True,
            file=sys.stderr,
            dynamic_ncols=True,
            disable=not (enabled and sys.stderr.isatty()),
            bar_format="{percentage:5.1f}% |{bar}| {n_fmt}/{total_fmt} bp{postfix} "
            "[{elapsed}<{remaining}]",
            postfix=self._contigs(),
        )

    def _contigs(self) -> str:
        return f"contig {self.contigs_done}/{self.n_contigs}"

    @property
    def fraction(self) -> float:
        return self.bp_done / self.total_bp if self.total_bp else 1.0

    def chunk_done(self, contig: str, bp: int) -> None:
        self.bp_done += bp
        self._left[contig] -= 1
        if self._left[contig] == 0:
            self.contigs_done += 1
        if not self._bar.disable:
            self._bar.set_postfix_str(self._contigs(), refresh=False)
            self._bar.update(bp)
        elif self._enabled and (self.fraction >= self._next_log or self.bp_done == self.total_bp):
            log.info("progress: %s, %.1f%% of %s bp", self._contigs(), 100 * self.fraction,
                     f"{self.total_bp:,}")  # fmt: skip
            while self._next_log <= self.fraction:
                self._next_log += LOG_STEP

    def close(self) -> None:
        self._bar.close()

    def __enter__(self) -> Progress:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc: BaseException | None,
        tb: TracebackType | None,
    ) -> None:
        self.close()
