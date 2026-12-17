"""Liftover of genomic coordinates through UCSC chain files.

The library reports what corresponded and what did not, and decides nothing else.
A mapping carries every chain the query fell under, plus the source sub-ranges no
chain covered; whether a fragmented or ambiguous result is acceptable is the
caller's judgement, not the library's.

    >>> import treadle
    >>> chains = treadle.load("hg19ToHg38.over.chain.gz")
    >>> hit = chains.map_position("chr1", 1_000_000)
    >>> hit.correspondences[0].dest_start
    1064620

All coordinates are 0-based half-open on both sides, matching the chain format.
Nothing here converts between conventions; callers working in another one convert
at their own boundary.
"""

from __future__ import annotations

import gzip
import pathlib
from collections.abc import Iterable

from treadle._treadle import ChainParseError, ChainSet, Correspondence, Mapping

__all__ = [
    "ChainParseError",
    "ChainSet",
    "Correspondence",
    "Mapping",
    "lift_all",
    "load",
    "loads",
]


def loads(text: str) -> ChainSet:
    """Parse chain-format text.

    Args:
        text: The contents of a chain file.

    Returns:
        The parsed, indexed chain set.

    Raises:
        ChainParseError: If the text is not a well-formed chain file. The reader is
            strict: a malformed record is an error rather than a skipped line,
            because a silently dropped chain becomes a silently unmappable region
            much later.
    """
    return ChainSet.from_text(text)


def load(path: str | pathlib.Path) -> ChainSet:
    """Read and parse a chain file, decompressing it if it is gzipped.

    Decompression happens here, in the standard library, rather than in the
    extension. That is what lets the Rust core carry no dependencies at all.

    Args:
        path: Path to a chain file, optionally gzipped. A `.gz` suffix selects
            decompression.

    Returns:
        The parsed, indexed chain set.

    Raises:
        ChainParseError: If the file is not a well-formed chain file.
        OSError: If the file cannot be read.
    """
    p = pathlib.Path(path)
    if p.suffix == ".gz":
        with gzip.open(p, "rt") as fh:
            return loads(fh.read())
    return loads(p.read_text())


def lift_all(chains: ChainSet, queries: Iterable[tuple[str, int]]) -> list[Mapping]:
    """Map many `(sequence, position)` pairs in one call into the extension.

    Saves the per-call overhead of a Python loop, which is a small share of each
    lookup; most of the cost is building the results.

    Args:
        chains: The chain set to map through.
        queries: `(sequence, position)` pairs.

    Returns:
        One mapping per query, in the order given.
    """
    return chains.map_many(list(queries))
