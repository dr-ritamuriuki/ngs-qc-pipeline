"""FASTQ reading and writing, with gzip support and strict record checking."""
from __future__ import annotations

import gzip
from collections.abc import Iterator
from pathlib import Path
from typing import IO


def _open(path: Path, mode: str) -> IO:
    if str(path).endswith(".gz"):
        return gzip.open(path, mode + "t")
    return open(path, mode)


def read_fastq(path: Path) -> Iterator[tuple[str, str, str]]:
    """Yield (name, sequence, quality) for each record.

    Records are validated as they are read: a truncated file is a common and
    quiet failure, and silently dropping its last record would change counts
    downstream without saying so.
    """
    with _open(Path(path), "r") as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            header = header.rstrip("\n")
            seq = fh.readline().rstrip("\n")
            plus = fh.readline().rstrip("\n")
            qual = fh.readline().rstrip("\n")
            if not qual and (seq or plus):
                raise ValueError(f"{path}: truncated record at {header[:40]!r}")
            if not header.startswith("@"):
                raise ValueError(f"{path}: record header does not start with '@': {header[:40]!r}")
            if not plus.startswith("+"):
                raise ValueError(f"{path}: third line does not start with '+' for {header[:40]!r}")
            if len(seq) != len(qual):
                raise ValueError(
                    f"{path}: sequence and quality differ in length for {header[:40]!r}")
            yield header[1:].split()[0], seq, qual


def write_fastq(path: Path, reads: list[tuple[str, str, str]]) -> int:
    """Write records, returning how many were written."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with _open(path, "w") as fh:
        for name, seq, qual in reads:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")
    return len(reads)
