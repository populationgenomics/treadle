//! Liftover of genomic coordinates through UCSC chain files.
//!
//! The crate is deliberately split in two. This layer is *mechanical*: given an
//! interval and a chain set, the correspondences between source and destination are
//! determined, and it reports all of them along with whatever did not correspond. It
//! applies no threshold, discards no candidate, and never picks a winner.
//!
//! Everything else — whether a fragmented result is acceptable, how much length
//! change is tolerable, which of several overlapping chains to believe, whether the
//! destination reference sequence still matches — is policy, and policy needs
//! context this layer does not have. Those decisions are folds over [`Mapping`].
//!
//! The split is not tidiness. This layer is a pure function of its inputs, so it can
//! be differentially tested against UCSC's own `liftOver`; a layer with policy baked
//! in can only be tested for agreement with someone else's choices.
//!
//! ```no_run
//! use genome_treadle::ChainSet;
//!
//! let text = std::fs::read_to_string("hg19ToHg38.over.chain").unwrap();
//! let chains = ChainSet::from_text(&text).unwrap();
//! let hit = chains.map("chr1", 100_000, 100_500).unwrap();
//! if hit.is_fully_covered() && !hit.is_ambiguous() {
//!     for c in &hit.correspondences {
//!         println!("{}:{}-{}", c.dest_name, c.dest_start, c.dest_end);
//!     }
//! }
//! ```
//!
//! # Coordinates
//!
//! Every coordinate in this crate is **0-based half-open**, on both sides, matching
//! the chain format itself. No conversion happens anywhere inside; callers working
//! in another convention convert at their own boundary.
//!
//! # Dependencies
//!
//! There are none, and that is a design constraint rather than an accident. The
//! crate parses a simple text format and does binary searches over integer arrays,
//! which the standard library covers completely. Nothing here needs a build script,
//! so nothing here can run one.

#![forbid(unsafe_code)]
#![deny(missing_debug_implementations)]

mod chain;
mod error;
mod index;

pub use chain::{parse, Block, Chain, Strand};
pub use error::{ChainError, QueryError, Side};
pub use index::{ChainSet, Correspondence, Mapping};
