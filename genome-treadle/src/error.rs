//! Errors, written by hand.
//!
//! A derive macro would be shorter, but every proc-macro crate is a build script
//! that runs at compile time, and that is the surface supply-chain attacks on the
//! Rust ecosystem have used. This crate carries no dependencies, so it has nothing
//! to be compromised through; a page of `Display` impls is the price.

use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ChainError {
    BadHeader {
        line: usize,
        reason: String,
    },
    BadBlock {
        line: usize,
        reason: String,
    },
    ReverseSourceStrand {
        line: usize,
    },
    BlockOverrunsChain {
        line: usize,
    },
    SpanMismatch {
        id: u32,
        declared: u64,
        actual: u64,
    },
    /// Two chains share an id, so results naming a chain by id could not tell them apart.
    DuplicateChainId {
        id: u32,
    },
    /// Two chains give one sequence different lengths, so the file does not say which
    /// sequence it describes.
    InconsistentLength {
        side: Side,
        name: String,
        first: u32,
        second: u32,
    },
}

/// Which side of the alignment a sequence is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Source,
    Dest,
}

impl fmt::Display for Side {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Side::Source => "source",
            Side::Dest => "destination",
        })
    }
}

impl fmt::Display for ChainError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ChainError::BadHeader { line, reason } => {
                write!(f, "line {line}: malformed chain header: {reason}")
            }
            ChainError::BadBlock { line, reason } => {
                write!(f, "line {line}: malformed alignment record: {reason}")
            }
            ChainError::ReverseSourceStrand { line } => write!(
                f,
                "line {line}: source strand is '-'; UCSC over.chain files are always \
                 '+' on the source side, so this file is not what it claims to be"
            ),
            ChainError::BlockOverrunsChain { line } => {
                write!(f, "line {line}: block extends past the chain's declared source span")
            }
            ChainError::SpanMismatch { id, declared, actual } => write!(
                f,
                "chain {id}: declared span {declared} does not match the {actual} bases its blocks cover"
            ),
            ChainError::DuplicateChainId { id } => {
                write!(f, "chain id {id} appears more than once")
            }
            ChainError::InconsistentLength {
                side,
                name,
                first,
                second,
            } => write!(
                f,
                "{side} sequence {name:?} is given lengths {first} and {second} by different chains"
            ),
        }
    }
}

impl std::error::Error for ChainError {}

/// A query that names no stretch of sequence, so has no answer to report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum QueryError {
    /// `end <= start`: the interval is empty or inverted.
    EmptyInterval { start: u32, end: u32 },
    /// The position is the last value a `u32` holds, so the one-base interval
    /// starting there has no representable end.
    PositionOutOfRange { pos: u32 },
}

impl fmt::Display for QueryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            QueryError::EmptyInterval { start, end } => {
                write!(
                    f,
                    "interval {start}-{end} is empty or inverted; end must exceed start"
                )
            }
            QueryError::PositionOutOfRange { pos } => {
                write!(
                    f,
                    "position {pos} is past the last coordinate a chain can describe"
                )
            }
        }
    }
}

impl std::error::Error for QueryError {}
