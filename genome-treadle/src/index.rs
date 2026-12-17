//! The lookup structure over a parsed chain file, and the mapping primitive.
//!
//! Blocks from every chain are flattened into one array per source sequence, sorted
//! by source start, with a running maximum of the source end alongside. A query is
//! then a `partition_point` plus a short backward scan: once the running maximum
//! falls at or below the query start, nothing earlier can overlap.
//!
//! The primitive reports *every* chain a query falls under, not the best-scoring
//! one. Chains genuinely overlap — a measurable few percent of the genome — so
//! choosing among them is a decision, and decisions belong to the caller.

use crate::chain::{parse, Chain, Strand};
use crate::error::{ChainError, QueryError, Side};
use std::collections::{BTreeMap, HashMap};
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::Arc;

/// FNV-1a, for the per-sequence index. The keys are a few hundred sequence names
/// from a chain file the caller chose, so the flooding resistance the standard
/// library's keyed SipHash buys is worth nothing here, and on names this short
/// SipHash was a measurable share of each lookup.
#[derive(Debug, Clone, Copy)]
struct Fnv(u64);

impl Default for Fnv {
    fn default() -> Self {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
}

impl Hasher for Fnv {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
        }
    }

    fn finish(&self) -> u64 {
        self.0
    }
}

type FnvMap<K, V> = HashMap<K, V, BuildHasherDefault<Fnv>>;

/// Blocks for one source sequence, as parallel arrays sorted by `source_start`.
#[derive(Debug, Default)]
struct SeqIndex {
    source_start: Vec<u32>,
    source_end: Vec<u32>,
    dest_start: Vec<u32>,
    chain_idx: Vec<u32>,
    /// `max_end[i]` is the largest `source_end` at or before `i`.
    max_end: Vec<u32>,
}

/// One source sub-range and where it lands, under one chain.
#[derive(Debug, Clone)]
pub struct Correspondence {
    pub source_start: u32,
    pub source_end: u32,
    pub dest_name: Arc<str>,
    pub dest_start: u32,
    pub dest_end: u32,
    pub strand: Strand,
    pub chain_id: u32,
    pub chain_score: u64,
}

impl Correspondence {
    pub fn source_len(&self) -> u32 {
        self.source_end - self.source_start
    }
}

/// The result of mapping one interval: what corresponded, and what did not.
///
/// Both halves are reported. A caller that receives only the correspondences has to
/// reconstruct the gaps by subtraction, and that reconstruction is where mistakes
/// live.
#[derive(Debug, Clone)]
pub struct Mapping {
    pub source_name: Arc<str>,
    pub source_start: u32,
    pub source_end: u32,
    pub correspondences: Vec<Correspondence>,
    /// Source sub-ranges covered by no chain at all.
    pub uncovered: Vec<(u32, u32)>,
}

impl Mapping {
    /// Every base of the query corresponded under at least one chain.
    pub fn is_fully_covered(&self) -> bool {
        self.uncovered.is_empty()
    }

    /// The query fell under more than one chain, so which one to believe is a choice.
    pub fn is_ambiguous(&self) -> bool {
        let mut ids: Vec<u32> = self.correspondences.iter().map(|c| c.chain_id).collect();
        ids.sort_unstable();
        ids.dedup();
        ids.len() > 1
    }

    /// Some chain carried the query across a gap, so under that chain it maps in more
    /// than one piece. Several chains each mapping it whole is ambiguity, not this.
    pub fn is_fragmented(&self) -> bool {
        self.chain_ids()
            .into_iter()
            .any(|id| self.for_chain(id).len() > 1)
    }

    /// Destination span minus source span, from the first corresponded base to the
    /// last, under the one chain the query fell under. Non-zero means the query
    /// crossed a gap whose length differs between the assemblies.
    ///
    /// `None` unless exactly one chain is involved: with none there is nothing to
    /// measure, and across several chains the spans are not comparable.
    pub fn length_delta(&self) -> Option<i64> {
        let [id] = self.chain_ids()[..] else {
            return None;
        };
        let pieces = self.for_chain(id);
        let source_lo = pieces.iter().map(|c| c.source_start).min()?;
        let source_hi = pieces.iter().map(|c| c.source_end).max()?;
        let dest_lo = pieces.iter().map(|c| c.dest_start).min()?;
        let dest_hi = pieces.iter().map(|c| c.dest_end).max()?;
        Some(
            (i64::from(dest_hi) - i64::from(dest_lo))
                - (i64::from(source_hi) - i64::from(source_lo)),
        )
    }

    /// Distinct chains this query touched, in the order first seen.
    pub fn chain_ids(&self) -> Vec<u32> {
        let mut seen = Vec::new();
        for c in &self.correspondences {
            if !seen.contains(&c.chain_id) {
                seen.push(c.chain_id);
            }
        }
        seen
    }

    /// Correspondences belonging to one chain, source-ordered.
    pub fn for_chain(&self, chain_id: u32) -> Vec<&Correspondence> {
        self.correspondences
            .iter()
            .filter(|c| c.chain_id == chain_id)
            .collect()
    }
}

/// A parsed, indexed chain file.
#[derive(Debug)]
pub struct ChainSet {
    chains: Vec<Chain>,
    by_seq: FnvMap<Arc<str>, SeqIndex>,
    source_lengths: BTreeMap<String, u32>,
    dest_lengths: BTreeMap<String, u32>,
}

/// Every sequence named on one side, with the length the chains give it. A name
/// given two lengths is an error rather than whichever came first.
fn lengths<'a>(
    side: Side,
    entries: impl Iterator<Item = (&'a str, u32)>,
) -> Result<BTreeMap<String, u32>, ChainError> {
    let mut out = BTreeMap::new();
    for (name, len) in entries {
        match out.get(name) {
            None => {
                out.insert(name.to_string(), len);
            }
            Some(&first) if first != len => {
                return Err(ChainError::InconsistentLength {
                    side,
                    name: name.to_string(),
                    first,
                    second: len,
                })
            }
            Some(_) => {}
        }
    }
    Ok(out)
}

impl ChainSet {
    /// Build from chain-format text.
    pub fn from_text(text: &str) -> Result<Self, ChainError> {
        Self::from_chains(parse(text)?)
    }

    pub fn from_chains(chains: Vec<Chain>) -> Result<Self, ChainError> {
        let mut ids: Vec<u32> = chains.iter().map(|c| c.id).collect();
        ids.sort_unstable();
        if let Some(w) = ids.windows(2).find(|w| w[0] == w[1]) {
            return Err(ChainError::DuplicateChainId { id: w[0] });
        }
        let source_lengths = lengths(
            Side::Source,
            chains.iter().map(|c| (&*c.source_name, c.source_size)),
        )?;
        let dest_lengths = lengths(
            Side::Dest,
            chains.iter().map(|c| (&*c.dest_name, c.dest_size)),
        )?;
        let mut by_seq: FnvMap<Arc<str>, SeqIndex> = FnvMap::default();
        for (ci, chain) in chains.iter().enumerate() {
            let entry = by_seq.entry(chain.source_name.clone()).or_default();
            for b in &chain.blocks {
                if b.len == 0 {
                    continue;
                }
                entry.source_start.push(b.source_start);
                entry.source_end.push(b.source_end());
                entry.dest_start.push(b.dest_start);
                entry.chain_idx.push(ci as u32);
            }
        }
        for index in by_seq.values_mut() {
            let mut order: Vec<usize> = (0..index.source_start.len()).collect();
            order.sort_unstable_by_key(|&i| (index.source_start[i], index.source_end[i]));
            index.source_start = order.iter().map(|&i| index.source_start[i]).collect();
            index.source_end = order.iter().map(|&i| index.source_end[i]).collect();
            index.dest_start = order.iter().map(|&i| index.dest_start[i]).collect();
            index.chain_idx = order.iter().map(|&i| index.chain_idx[i]).collect();

            index.max_end.reserve(index.source_end.len());
            let mut running = 0u32;
            for &e in &index.source_end {
                running = running.max(e);
                index.max_end.push(running);
            }
        }
        Ok(ChainSet {
            chains,
            by_seq,
            source_lengths,
            dest_lengths,
        })
    }

    pub fn chain_count(&self) -> usize {
        self.chains.len()
    }

    pub fn block_count(&self) -> usize {
        self.by_seq.values().map(|s| s.source_start.len()).sum()
    }

    /// Every source sequence the chains name, with its length, sorted by name.
    ///
    /// Chain files name sequences without accession or version; the lengths are what
    /// let a caller check which assembly's sequences these are.
    pub fn source_lengths(&self) -> &BTreeMap<String, u32> {
        &self.source_lengths
    }

    /// Every destination sequence the chains name, with its length, sorted by name.
    pub fn dest_lengths(&self) -> &BTreeMap<String, u32> {
        &self.dest_lengths
    }

    /// Map a single position. A point is a one-base interval; there is no separate
    /// code path for it, which is why the two cannot drift apart.
    pub fn map_position(&self, seq: &str, pos: u32) -> Result<Mapping, QueryError> {
        let end = pos
            .checked_add(1)
            .ok_or(QueryError::PositionOutOfRange { pos })?;
        self.map(seq, pos, end)
    }

    /// Map a half-open source interval, reporting every chain it falls under.
    ///
    /// An empty or inverted interval is an error: it names no sequence, so there is
    /// neither a correspondence nor an uncovered range to report, and an empty
    /// answer would read as fully covered.
    pub fn map(&self, seq: &str, start: u32, end: u32) -> Result<Mapping, QueryError> {
        if end <= start {
            return Err(QueryError::EmptyInterval { start, end });
        }
        let Some((name, index)) = self.by_seq.get_key_value(seq) else {
            return Ok(Mapping {
                source_name: seq.into(),
                source_start: start,
                source_end: end,
                correspondences: Vec::new(),
                uncovered: vec![(start, end)],
            });
        };
        let mut out = Mapping {
            source_name: name.clone(),
            source_start: start,
            source_end: end,
            correspondences: Vec::new(),
            uncovered: Vec::new(),
        };

        let hi = index.source_start.partition_point(|&s| s < end);
        let mut i = hi;
        while i > 0 {
            i -= 1;
            if index.max_end[i] <= start {
                break;
            }
            let (bs, be) = (index.source_start[i], index.source_end[i]);
            if be <= start {
                continue;
            }
            let s = start.max(bs);
            let e = end.min(be);
            if e <= s {
                continue;
            }
            let chain = &self.chains[index.chain_idx[i] as usize];
            let offset = s - bs;
            let d_start = index.dest_start[i] + offset;
            let (df_start, df_end) = chain.dest_forward(d_start, d_start + (e - s));
            out.correspondences.push(Correspondence {
                source_start: s,
                source_end: e,
                dest_name: chain.dest_name.clone(),
                dest_start: df_start,
                dest_end: df_end,
                strand: chain.dest_strand,
                chain_id: chain.id,
                chain_score: chain.score,
            });
        }
        out.correspondences
            .sort_by_key(|c| (c.source_start, c.chain_id, c.dest_start));
        out.uncovered = uncovered_ranges(start, end, &out.correspondences);
        Ok(out)
    }
}

/// Source sub-ranges of `[start, end)` that no correspondence covers. `covered`
/// must be sorted by `source_start`, which `map` guarantees.
fn uncovered_ranges(start: u32, end: u32, covered: &[Correspondence]) -> Vec<(u32, u32)> {
    let mut gaps = Vec::new();
    let mut cursor = start;
    for c in covered {
        if c.source_start > cursor {
            gaps.push((cursor, c.source_start));
        }
        cursor = cursor.max(c.source_end);
    }
    if cursor < end {
        gaps.push((cursor, end));
    }
    gaps
}
