//! Python bindings for `genome-treadle`.
//!
//! The binding is deliberately thin: it exposes the same mechanical primitive the
//! core does, converting nothing and deciding nothing. Callers get every candidate
//! and the uncovered remainder, and apply their own policy on top.
//!
//! Decompression lives in Python rather than here. The stdlib `gzip` module reads a
//! `.chain.gz` perfectly well, and keeping it there is what lets the core crate
//! carry no dependencies at all — the thing a decompression crate would have cost.

use genome_treadle::{
    ChainSet as CoreChainSet, Correspondence as CoreCorrespondence, Mapping as CoreMapping,
    QueryError, Strand,
};
use pyo3::create_exception;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use std::collections::BTreeMap;

create_exception!(
    _treadle,
    ChainParseError,
    PyValueError,
    "Raised when a chain file is malformed.\n\nThe reader is strict: a record it cannot account for is an error rather than a\nskipped line, because a silently dropped chain becomes a silently unmappable region\nmuch later."
);

/// One source sub-range and where it lands, under one chain.
///
/// All coordinates are 0-based half-open. Destination coordinates are on the forward
/// strand even when the chain aligns to the minus strand; `strand` says which.
#[pyclass(frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct Correspondence {
    inner: CoreCorrespondence,
}

#[pymethods]
impl Correspondence {
    #[getter]
    fn source_start(&self) -> u32 {
        self.inner.source_start
    }

    #[getter]
    fn source_end(&self) -> u32 {
        self.inner.source_end
    }

    /// The destination sequence, named as the chain file names it.
    #[getter]
    fn dest_name(&self) -> &str {
        &self.inner.dest_name
    }

    #[getter]
    fn dest_start(&self) -> u32 {
        self.inner.dest_start
    }

    #[getter]
    fn dest_end(&self) -> u32 {
        self.inner.dest_end
    }

    /// `"+"` or `"-"`: the strand of the destination sequence this chain aligns to.
    #[getter]
    fn strand(&self) -> &'static str {
        match self.inner.strand {
            Strand::Plus => "+",
            Strand::Minus => "-",
        }
    }

    /// The id of the chain this correspondence came through, unique within the file.
    #[getter]
    fn chain_id(&self) -> u32 {
        self.inner.chain_id
    }

    /// The chain's alignment score, as the chain file gives it.
    #[getter]
    fn chain_score(&self) -> u64 {
        self.inner.chain_score
    }

    fn __repr__(&self) -> String {
        let c = &self.inner;
        format!(
            "Correspondence({}-{} -> {}:{}-{}{}, chain={})",
            c.source_start,
            c.source_end,
            c.dest_name,
            c.dest_start,
            c.dest_end,
            self.strand(),
            c.chain_id
        )
    }

    /// Bases of the source this correspondence accounts for.
    fn source_len(&self) -> u32 {
        self.inner.source_len()
    }
}

impl From<&CoreCorrespondence> for Correspondence {
    fn from(c: &CoreCorrespondence) -> Self {
        Correspondence { inner: c.clone() }
    }
}

/// The result of mapping one interval: what corresponded, and what did not.
///
/// Both halves are reported. A caller given only the correspondences would have to
/// reconstruct the gaps by subtraction, and that reconstruction is where mistakes
/// live.
// Wraps the core mapping and delegates every judgement to it, so the Rust and Python
// answers cannot drift apart. The Python correspondence objects are created on first
// access and kept, so reading the property twice does not build them twice.
#[pyclass(frozen, skip_from_py_object)]
pub struct Mapping {
    inner: CoreMapping,
    correspondences: PyOnceLock<Vec<Py<Correspondence>>>,
}

#[pymethods]
impl Mapping {
    #[getter]
    fn source_name(&self) -> &str {
        &self.inner.source_name
    }

    #[getter]
    fn source_start(&self) -> u32 {
        self.inner.source_start
    }

    #[getter]
    fn source_end(&self) -> u32 {
        self.inner.source_end
    }

    /// Every source sub-range that corresponded, under every chain, ordered by source
    /// start. Each read returns a new list of the same objects.
    #[getter]
    fn correspondences(&self, py: Python<'_>) -> PyResult<Vec<Py<Correspondence>>> {
        let objects = self.correspondences.get_or_try_init(py, || {
            self.inner
                .correspondences
                .iter()
                .map(|c| Py::new(py, Correspondence::from(c)))
                .collect::<PyResult<Vec<_>>>()
        })?;
        Ok(objects.iter().map(|o| o.clone_ref(py)).collect())
    }

    /// Source sub-ranges no chain covered, as `(start, end)` pairs.
    #[getter]
    fn uncovered(&self) -> Vec<(u32, u32)> {
        self.inner.uncovered.clone()
    }

    /// Every base of the query corresponded under at least one chain.
    #[getter]
    fn is_fully_covered(&self) -> bool {
        self.inner.is_fully_covered()
    }

    /// The query fell under more than one chain, so which to believe is a choice.
    #[getter]
    fn is_ambiguous(&self) -> bool {
        self.inner.is_ambiguous()
    }

    /// Some chain carried the query across a gap, so it maps in pieces under it.
    #[getter]
    fn is_fragmented(&self) -> bool {
        self.inner.is_fragmented()
    }

    /// Destination span minus source span under the one chain the query fell under.
    ///
    /// Measured from the first corresponded base to the last. Non-zero means the query
    /// crossed a gap whose length differs between the assemblies.
    ///
    /// Raises:
    ///     ValueError: If the query fell under no chain or under several, where there
    ///         is nothing comparable to measure.
    // Raises rather than returning None: a caller testing `if m.length_delta:` would
    // read an unmeasurable result as no change.
    #[getter]
    fn length_delta(&self) -> PyResult<i64> {
        self.inner.length_delta().ok_or_else(|| {
            PyValueError::new_err(format!(
                "length_delta needs exactly one chain; {}:{}-{} fell under {}",
                self.inner.source_name,
                self.inner.source_start,
                self.inner.source_end,
                self.inner.chain_ids().len()
            ))
        })
    }

    /// The distinct chains the query fell under, in the order first seen.
    #[getter]
    fn chain_ids(&self) -> Vec<u32> {
        self.inner.chain_ids()
    }

    fn __repr__(&self) -> String {
        format!(
            "Mapping({}:{}-{}, {} correspondence(s), {} gap(s))",
            self.inner.source_name,
            self.inner.source_start,
            self.inner.source_end,
            self.inner.correspondences.len(),
            self.inner.uncovered.len()
        )
    }
}

impl From<CoreMapping> for Mapping {
    fn from(m: CoreMapping) -> Self {
        Mapping {
            correspondences: PyOnceLock::new(),
            inner: m,
        }
    }
}

/// A parsed, indexed chain file.
#[pyclass(frozen, skip_from_py_object)]
pub struct ChainSet {
    inner: CoreChainSet,
}

#[pymethods]
impl ChainSet {
    /// Parse chain-format text. Use `treadle.load` for a path, which handles gzip.
    ///
    /// Raises:
    ///     ChainParseError: If the text is not a well-formed chain file.
    #[staticmethod]
    fn from_text(text: &str) -> PyResult<Self> {
        CoreChainSet::from_text(text)
            .map(|inner| ChainSet { inner })
            .map_err(|e| ChainParseError::new_err(e.to_string()))
    }

    /// Map a half-open source interval, reporting every chain it falls under.
    ///
    /// A sequence the chain set does not name maps as wholly uncovered, the same as a
    /// region no chain covers; `source_lengths()` tells the two apart.
    ///
    /// Raises:
    ///     ValueError: If the interval is empty or inverted, or a coordinate is outside
    ///         the unsigned 32-bit range chain files use.
    fn map(&self, seq: &str, start: i64, end: i64) -> PyResult<Mapping> {
        let mapped = self.inner.map(seq, coordinate(start)?, coordinate(end)?);
        Ok(mapped.map_err(query_error)?.into())
    }

    /// Map a single position; a point is a one-base interval.
    ///
    /// Raises:
    ///     ValueError: If the position is negative or past the last coordinate a chain
    ///         can describe.
    fn map_position(&self, seq: &str, pos: i64) -> PyResult<Mapping> {
        self.position(seq, pos)
    }

    /// Map many positions on one sequence. Raises as `map_position` does.
    fn map_positions(&self, seq: &str, positions: Vec<i64>) -> PyResult<Vec<Mapping>> {
        positions
            .into_iter()
            .map(|p| self.position(seq, p))
            .collect()
    }

    /// Map many `(sequence, position)` pairs. Raises as `map_position` does.
    ///
    /// Saves the per-call overhead of a Python loop, which is a small share of each
    /// lookup; most of the cost is building the results.
    fn map_many(&self, queries: Vec<(String, i64)>) -> PyResult<Vec<Mapping>> {
        queries
            .into_iter()
            .map(|(s, p)| self.position(&s, p))
            .collect()
    }

    /// Chains in the file.
    #[getter]
    fn chain_count(&self) -> usize {
        self.inner.chain_count()
    }

    /// Ungapped alignment blocks across every chain.
    #[getter]
    fn block_count(&self) -> usize {
        self.inner.block_count()
    }

    /// Every source sequence the chains name, with its length, sorted by name.
    ///
    /// Chain files name sequences without accession or version; the lengths are what
    /// let a caller check which assembly's sequences these are.
    fn source_lengths(&self) -> BTreeMap<String, u32> {
        self.inner.source_lengths().clone()
    }

    /// Every destination sequence the chains name, with its length, sorted by name.
    fn dest_lengths(&self) -> BTreeMap<String, u32> {
        self.inner.dest_lengths().clone()
    }

    fn __repr__(&self) -> String {
        format!(
            "ChainSet({} chains, {} blocks, {} sequences)",
            self.inner.chain_count(),
            self.inner.block_count(),
            self.inner.source_lengths().len()
        )
    }
}

impl ChainSet {
    fn position(&self, seq: &str, pos: i64) -> PyResult<Mapping> {
        let mapped = self.inner.map_position(seq, coordinate(pos)?);
        Ok(mapped.map_err(query_error)?.into())
    }
}

/// A Python int as a chain coordinate. Chain coordinates are unsigned 32-bit, and a
/// value outside that range is refused with the value named, rather than surfacing
/// as pyo3's bare integer-conversion `OverflowError`.
fn coordinate(value: i64) -> PyResult<u32> {
    u32::try_from(value).map_err(|_| {
        PyValueError::new_err(format!("coordinate {value} is outside 0..={}", u32::MAX))
    })
}

fn query_error(e: QueryError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

#[pymodule]
fn _treadle(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<ChainSet>()?;
    m.add_class::<Mapping>()?;
    m.add_class::<Correspondence>()?;
    m.add("ChainParseError", m.py().get_type::<ChainParseError>())?;
    Ok(())
}
