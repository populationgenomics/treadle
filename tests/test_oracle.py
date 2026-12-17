"""Differential test against `liftover`, an independent C++ implementation.

This is the check behind the README's validation table. It needs the `oracle`
dependency group and a real chain file, named by `TREADLE_ORACLE_CHAIN`, and skips
without either:

    TREADLE_ORACLE_CHAIN=hg19ToHg38.over.chain.gz uv run --group oracle pytest tests/test_oracle.py
"""

from __future__ import annotations

import gzip
import os
import pathlib
import random
from collections.abc import Iterator

import pytest

import treadle

liftover = pytest.importorskip("liftover")

_CHAIN = os.environ.get("TREADLE_ORACLE_CHAIN")
pytestmark = pytest.mark.skipif(not _CHAIN, reason="TREADLE_ORACLE_CHAIN is not set")

_RANDOM_POSITIONS = 200_000


def _chain_text() -> str:
    path = pathlib.Path(_CHAIN or "")
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as fh:
            return fh.read()
    return path.read_text()


def _sizes_and_boundaries(text: str) -> tuple[dict[str, int], list[tuple[str, int]]]:
    """Source sequence sizes, and positions at and either side of every block edge, plus each gap's midpoint."""
    sizes: dict[str, int] = {}
    edges: set[tuple[str, int]] = set()
    name, cursor = "", 0
    for line in text.splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == "chain":
            name, cursor = f[2], int(f[5])
            sizes[name] = int(f[3])
            continue
        start, cursor = cursor, cursor + int(f[0])
        gap = int(f[1]) if len(f) == 3 else 0
        for p in (start - 1, start, start + 1, cursor - 1, cursor, cursor + 1, cursor + gap // 2):
            if 0 <= p < sizes[name]:
                edges.add((name, p))
        cursor += gap
    return sizes, sorted(edges)


def _random_positions(sizes: dict[str, int], n: int) -> Iterator[tuple[str, int]]:
    rng = random.Random(1)
    names = sorted(sizes)
    weights = [sizes[s] for s in names]
    for name in rng.choices(names, weights, k=n):
        yield name, rng.randrange(sizes[name])


def _disagreements(queries: list[tuple[str, int]]) -> list[tuple[str, int, object, object]]:
    oracle = liftover.ChainFile(_CHAIN)
    chains = treadle.load(_CHAIN or "")
    bad: list[tuple[str, int, object, object]] = []
    for (name, pos), hit in zip(queries, chains.map_many(queries), strict=True):
        want = sorted((c, p, s) for c, p, s, *_ in oracle[name][pos])
        got = sorted((c.dest_name, c.dest_start, c.strand) for c in hit.correspondences)
        if want != got:
            bad.append((name, pos, want, got))
    return bad


@pytest.fixture(scope="module")
def chain_geometry() -> tuple[dict[str, int], list[tuple[str, int]]]:
    return _sizes_and_boundaries(_chain_text())


def test_random_positions_agree_with_the_oracle(chain_geometry: tuple[dict[str, int], list[tuple[str, int]]]) -> None:
    sizes, _ = chain_geometry
    bad = _disagreements(list(_random_positions(sizes, _RANDOM_POSITIONS)))
    assert not bad, f"{len(bad)} disagreements, first: {bad[:5]}"


def test_every_block_and_gap_boundary_agrees_with_the_oracle(
    chain_geometry: tuple[dict[str, int], list[tuple[str, int]]],
) -> None:
    _, edges = chain_geometry
    bad = _disagreements(edges)
    assert not bad, f"{len(bad)} disagreements, first: {bad[:5]}"
