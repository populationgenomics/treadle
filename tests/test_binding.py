"""The Python surface: loading, the error type, and the properties the binding adds.

The mapping itself is tested in the Rust crate. These tests cover what only exists on
this side of the boundary: `load`/`loads`, gzip handling, the exception hierarchy, the
getters implemented in the binding, and the batch entry points.
"""

from __future__ import annotations

import gzip
import pathlib

import pytest

import treadle

# Three blocks with a 20-base source gap against a 30-base destination gap.
GAPPED = """\
chain 100 chr1 1000 + 10 210 chrA 2000 + 100 310 1
50 20 30
100 0 0
30
"""

MINUS = """\
chain 90 chr2 500 + 0 100 chrB 1000 - 200 300 2
100
"""

# Two chains over the same source span.
OVERLAPPING = """\
chain 500 chr3 900 + 0 100 chrC 900 + 0 100 7
100

chain 400 chr3 900 + 50 150 chrD 900 + 700 800 8
100
"""


def test_load_reads_a_gzipped_file_the_same_as_plain_text(tmp_path: pathlib.Path) -> None:
    plain = tmp_path / "x.over.chain"
    plain.write_text(GAPPED)
    packed = tmp_path / "x.over.chain.gz"
    with gzip.open(packed, "wt") as fh:
        fh.write(GAPPED)

    for path in (plain, packed, str(packed)):
        hit = treadle.load(path).map_position("chr1", 20)
        assert [(c.dest_name, c.dest_start) for c in hit.correspondences] == [("chrA", 110)]


def test_a_malformed_chain_raises_a_value_error_naming_the_line() -> None:
    with pytest.raises(treadle.ChainParseError, match="line 2"):
        treadle.loads("chain 1 chr1 100 + 0 10 chrA 100 + 0 10 1\nnot-a-number\n")
    assert issubclass(treadle.ChainParseError, ValueError)


def test_a_minus_strand_chain_reports_forward_coordinates_and_its_strand() -> None:
    (c,) = treadle.loads(MINUS).map_position("chr2", 0).correspondences
    assert c.strand == "-"
    assert (c.dest_start, c.dest_end) == (799, 800)


def test_a_gap_crossing_interval_is_fragmented_but_not_ambiguous() -> None:
    hit = treadle.loads(GAPPED).map("chr1", 55, 85)
    assert hit.is_fragmented
    assert not hit.is_ambiguous
    assert not hit.is_fully_covered
    assert hit.uncovered == [(60, 80)]
    assert hit.chain_ids == [1]
    assert hit.length_delta == 10


def test_overlapping_chains_are_ambiguous_and_both_are_reported() -> None:
    hit = treadle.loads(OVERLAPPING).map_position("chr3", 75)
    assert hit.is_ambiguous
    assert not hit.is_fragmented
    assert sorted(hit.chain_ids) == [7, 8]
    assert {c.chain_score for c in hit.correspondences} == {500, 400}
    with pytest.raises(ValueError, match="exactly one chain"):
        _ = hit.length_delta


def test_batch_entry_points_agree_with_single_lookups_in_order() -> None:
    chains = treadle.loads(GAPPED + "\n" + OVERLAPPING)
    queries = [("chr3", 75), ("chr1", 20), ("chr1", 65), ("chrZ", 1)]

    def key(m: treadle.Mapping) -> tuple[object, ...]:
        return (m.source_name, m.source_start, [(c.dest_name, c.dest_start) for c in m.correspondences], m.uncovered)

    expected = [key(chains.map_position(s, p)) for s, p in queries]
    assert [key(m) for m in chains.map_many(queries)] == expected
    assert [key(m) for m in treadle.lift_all(chains, iter(queries))] == expected
    assert [key(m) for m in chains.map_positions("chr1", [20, 65])] == expected[1:3]


@pytest.mark.parametrize(
    ("start", "end"),
    [
        (50, 50),  # empty
        (80, 20),  # inverted
        (-1, 5),  # negative
        (0, 2**32),  # past the unsigned 32-bit range
    ],
)
def test_an_interval_naming_no_sequence_is_refused(start: int, end: int) -> None:
    with pytest.raises(ValueError, match=str(start) if start < 0 else str(end)):
        treadle.loads(GAPPED).map("chr1", start, end)


@pytest.mark.parametrize("pos", [-1, 2**32 - 1, 2**32])
def test_a_position_outside_the_coordinate_space_is_refused(pos: int) -> None:
    chains = treadle.loads(GAPPED)
    with pytest.raises(ValueError, match=str(pos)):
        chains.map_position("chr1", pos)
    with pytest.raises(ValueError, match=str(pos)):
        chains.map_many([("chr1", 20), ("chr1", pos)])


def test_both_sides_report_every_sequence_with_its_length() -> None:
    chains = treadle.loads(GAPPED + "\n" + MINUS)
    assert chains.source_lengths() == {"chr1": 1000, "chr2": 500}
    assert chains.dest_lengths() == {"chrA": 2000, "chrB": 1000}


def test_a_sequence_given_two_lengths_is_refused() -> None:
    clash = GAPPED + "\nchain 1 chr1 1001 + 0 10 chrA 2000 + 0 10 9\n10\n"
    with pytest.raises(treadle.ChainParseError, match="chr1"):
        treadle.loads(clash)


def test_correspondences_are_built_once_and_each_read_gets_its_own_list() -> None:
    hit = treadle.loads(GAPPED).map("chr1", 55, 85)
    first = hit.correspondences
    first.clear()
    second = hit.correspondences
    assert len(second) == 2
    assert all(a is b for a, b in zip(second, hit.correspondences, strict=True))
