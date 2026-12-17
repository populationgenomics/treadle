# treadle

Liftover of genomic coordinates through UCSC chain files, in Rust with Python bindings.

A treadle is the pedal a weaver works to lift part of the warp; this lifts coordinates between assemblies, and is the
liftover counterpart to [weaver](https://github.com/folded/hgvs-weaver)'s transcript-based mapping.

```python
import treadle

chains = treadle.load("hg19ToHg38.over.chain.gz")
hit = chains.map_position("chr1", 1_000_000)
hit.correspondences[0].dest_start        # 1064620
```

## What it reports, and what it refuses to decide

Most liftover libraries answer "where did this go?" with a coordinate, or with nothing. That collapses three very
different outcomes — the position fell in a gap, it mapped under several chains, or it mapped cleanly — into one
answer, and the distinction is usually the thing you needed.

`treadle` splits the problem in two, and only implements the lower half.

The **mechanical layer** is a pure function of an interval and a chain set. Given those, the correspondences between
source and destination are determined, and it reports *all* of them, alongside the source sub-ranges that corresponded
to nothing:

```python
hit = chains.map("chr1", 1_000_000, 1_300_000)
hit.correspondences      # every piece that mapped, under every chain it mapped through
hit.uncovered            # [(start, end), ...] — what didn't, reported rather than implied
hit.is_fully_covered
hit.is_fragmented        # crossed a gap, so it mapped in pieces
hit.is_ambiguous         # fell under more than one chain
hit.length_delta         # destination span minus source span, under the one chain
```

Both halves are returned deliberately. A caller given only the correspondences has to reconstruct the gaps by
subtraction, and that reconstruction is where mistakes live.

Everything above that line is **policy**: whether a fragmented result is acceptable, how much length change is
tolerable, which of several chains to believe, whether the destination reference sequence still spells the same
variant. Those need context the library does not have, so they are folds over the result rather than behaviour baked
into it.

The split is not tidiness. A layer that only reports facts can be differentially tested against another
implementation; a layer with policy baked in can only be tested for agreement with someone else's choices.

## Lifting things that are not points

A chain is a run of ungapped blocks separated by gaps that differ in length on the two sides — routinely by tens of
kilobases. So an interval crossing a gap has *both* endpoints lift cleanly while the interval between them silently
changes length. Lifting the endpoints independently and taking the span will not tell you this happened.

`treadle` therefore never collapses a result. An interval that crosses a gap comes back as two correspondences with
the hole between them reported, and `length_delta` says by how much the two sides disagree. If you want the bounding
interval you can compute it, having first seen that it is an approximation.

What the right model *is* depends on what your interval denotes — a span of reference sequence, a pair of breakpoints,
or a query window — and those want different handling. The library gives all three the same faithful answer and lets
you choose.

## Coordinates

Every coordinate is **0-based half-open**, on both sides, matching the chain format itself. Nothing converts
internally. Callers working in another convention convert at their own boundary.

## Sequence names

A chain file names sequences as its producer did — `chr1`, not `NC_000001.11` — with no accession, version or assembly
name; the assembly appears only in the filename. What the file does carry is every sequence's length, and those
`ChainSet.source_lengths()` and `dest_lengths()` return, for checking against whatever assembly report you trust. On
hg19→hg38 the check is not a formality: hg19's `chrM` is 16,571 bases, the old Yoruba sequence, not the 16,569-base
revised Cambridge reference GRCh37 uses, so matching it by name alone would be wrong.

A query on a sequence the file does not name maps as wholly uncovered, the same as a region no chain covers. Treadle
does not translate names; check them against the length tables at your own boundary.

## Dependencies

The core crate, `genome-treadle`, has **none**, and a CI check keeps it that way. It parses a simple text format and
binary-searches integer arrays, which the standard library covers completely; even the error types are hand-written
rather than derived, because a derive macro is a build script running on every machine that compiles the crate. There
is nothing here to compromise through.

The Python extension cannot avoid `pyo3` and its macro toolchain, which is why it is a separate crate: a Rust consumer
of `genome-treadle` pays none of that cost.

Decompression is Python's `gzip`, not a Rust crate — `treadle.load` handles `.gz` in the standard library and hands
text across.

## Performance

Parsing and indexing a chain file, on an M-series laptop:

| Chain set | Chains | Blocks | Parse + index |
| --------- | -----: | -----: | ------------: |
| hg19→hg38 |  1,278 | 53,950 |        4.6 ms |
| hg38→hg19 | 25,374 | 185,795 |       21 ms |

Fast enough that there is no serialized index format, and no plan for one: a binary form would be larger than the
gzipped chain file it came from, and compressing it back down would forfeit the only real prize, which is `mmap`.

Lookup is a `partition_point` over flat per-sequence arrays with a running maximum end alongside, so an overlapping
block set costs a short backward scan rather than an interval tree. Per lookup, on hg19→hg38:

| Call | Time |
| ---- | ---: |
| `ChainSet::map_position` from Rust | 57 ns |
| `map_position` from Python | 110 ns |
| `map_position` from Python, reading `.correspondences` | 225 ns |
| [`liftover`](https://github.com/jeremymcrae/liftover), for comparison | 60 ns |

Most of the Python cost is creating result objects: a `Mapping` per lookup, and a `Correspondence` per piece the first
time `.correspondences` is read. That buys the uncovered ranges, chain ids and scores `liftover` does not report; a
caller that needs only point coordinates in bulk will find `liftover` faster.

## Validation

Graded against [`liftover`](https://github.com/jeremymcrae/liftover), an independent C++ implementation, with **zero
disagreements**:

| Test | Positions | Agreement |
| ---- | --------: | --------: |
| hg19→hg38, random genome-wide | 200,000 | 100% |
| hg19→hg38, block and gap boundaries | 245,006 | 100% |
| hg38→hg19, random | 200,000 | 100% |

The boundary set is the one that matters: every position at and either side of each block's start and end, plus the
midpoint of every gap, for all 53,950 blocks of the forward chain set. Agreement includes positions where both
implementations independently report no mapping.

The test is `tests/test_oracle.py`; it needs the `oracle` dependency group and a chain file:

```sh
TREADLE_ORACLE_CHAIN=hg19ToHg38.over.chain.gz uv run --group oracle pytest tests/test_oracle.py
```

## Rust

```rust
use genome_treadle::ChainSet;

let chains = ChainSet::from_text(&std::fs::read_to_string("hg19ToHg38.over.chain")?)?;
let hit = chains.map("chr1", 1_000_000, 1_300_000)?;
for c in &hit.correspondences {
    println!("{}:{}-{}", c.dest_name, c.dest_start, c.dest_end);
}
```

## Type stubs

`treadle/_treadle.pyi` is generated by `stubloom` and committed, so consumers get types from the wheel without running
anything. The docstrings in it are the Rust doc comments on the binding, so edit those, not the stub. Regenerate it
after changing the Rust surface:

```bash
stubloom generate --module treadle._treadle --package treadle-py --out treadle/_treadle.pyi --line-width 120
```

## Licence

MIT.
