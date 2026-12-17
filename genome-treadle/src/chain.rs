//! Reader for the UCSC chain format.
//!
//! A chain file describes an alignment between two assemblies as a set of chains,
//! each a run of ungapped blocks separated by gaps that may differ in length on the
//! two sides. The format names the side you lift *from* the "target" (`t`) and the
//! side you lift *to* the "query" (`q`), which reads backwards; this module uses
//! `source` and `dest` throughout and only speaks `t`/`q` where it parses them.
//!
//! All coordinates are 0-based half-open, on both sides, as the format defines them.

use crate::error::ChainError;
use std::collections::HashMap;
use std::sync::Arc;

/// Which strand of the destination sequence a chain aligns to.
///
/// A chain aligned to the minus strand carries its destination coordinates in the
/// reverse-complemented frame; [`Chain::dest_forward`] converts them back.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Plus,
    Minus,
}

impl Strand {
    fn parse(s: &str, line: usize) -> Result<Self, ChainError> {
        match s {
            "+" => Ok(Strand::Plus),
            "-" => Ok(Strand::Minus),
            other => Err(ChainError::BadHeader {
                line,
                reason: format!("strand must be '+' or '-', got {other:?}"),
            }),
        }
    }
}

/// One ungapped block: `len` bases of the source aligned to `len` bases of the dest.
#[derive(Debug, Clone, Copy)]
pub struct Block {
    pub source_start: u32,
    pub dest_start: u32,
    pub len: u32,
}

impl Block {
    pub fn source_end(&self) -> u32 {
        self.source_start + self.len
    }
}

/// A single chain: its two spans, plus the ungapped blocks that make it up.
#[derive(Debug, Clone)]
pub struct Chain {
    pub id: u32,
    pub score: u64,
    pub source_name: Arc<str>,
    pub source_size: u32,
    pub source_start: u32,
    pub source_end: u32,
    pub dest_name: Arc<str>,
    pub dest_size: u32,
    pub dest_strand: Strand,
    pub dest_start: u32,
    pub dest_end: u32,
    pub blocks: Vec<Block>,
}

impl Chain {
    /// Convert a destination interval from the chain's own frame to forward-strand
    /// coordinates. A minus-strand chain stores its destination coordinates against
    /// the reverse complement, so the interval is mirrored about the sequence length.
    pub fn dest_forward(&self, start: u32, end: u32) -> (u32, u32) {
        match self.dest_strand {
            Strand::Plus => (start, end),
            Strand::Minus => (self.dest_size - end, self.dest_size - start),
        }
    }
}

/// Parse a chain file. The reader is strict: anything it cannot account for is an
/// error rather than a skipped line, because a silently dropped chain becomes a
/// silently unmappable region much later.
pub fn parse(text: &str) -> Result<Vec<Chain>, ChainError> {
    let mut chains = Vec::new();
    let mut current: Option<Chain> = None;
    let mut source_cursor: u32 = 0;
    let mut dest_cursor: u32 = 0;
    // One allocation per distinct name, shared by every chain and result naming it.
    let mut names: HashMap<String, Arc<str>> = HashMap::new();

    for (idx, raw) in text.lines().enumerate() {
        let line = idx + 1;
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            if let Some(chain) = current.take() {
                finish(chain, &mut chains)?;
            }
            continue;
        }
        if trimmed.starts_with("chain") {
            if let Some(chain) = current.take() {
                finish(chain, &mut chains)?;
            }
            let chain = parse_header(trimmed, line, &mut names)?;
            source_cursor = chain.source_start;
            dest_cursor = chain.dest_start;
            current = Some(chain);
            continue;
        }

        let chain = current.as_mut().ok_or_else(|| ChainError::BadBlock {
            line,
            reason: "alignment record outside any chain".into(),
        })?;

        let fields: Vec<&str> = trimmed.split_whitespace().collect();
        let size = parse_u32(fields.first(), line, "block size")?;
        chain.blocks.push(Block {
            source_start: source_cursor,
            dest_start: dest_cursor,
            len: size,
        });
        source_cursor += size;
        dest_cursor += size;

        match fields.len() {
            1 => {}
            3 => {
                source_cursor += parse_u32(fields.get(1), line, "source gap")?;
                dest_cursor += parse_u32(fields.get(2), line, "dest gap")?;
            }
            n => {
                return Err(ChainError::BadBlock {
                    line,
                    reason: format!("expected 1 or 3 fields, got {n}"),
                })
            }
        }

        if source_cursor > chain.source_end && fields.len() == 3 {
            return Err(ChainError::BlockOverrunsChain { line });
        }
    }

    if let Some(chain) = current.take() {
        finish(chain, &mut chains)?;
    }
    Ok(chains)
}

fn finish(chain: Chain, out: &mut Vec<Chain>) -> Result<(), ChainError> {
    if let Some(last) = chain.blocks.last() {
        let covered = u64::from(last.source_end()) - u64::from(chain.source_start);
        let declared = u64::from(chain.source_end) - u64::from(chain.source_start);
        if covered != declared {
            return Err(ChainError::SpanMismatch {
                id: chain.id,
                declared,
                actual: covered,
            });
        }
    }
    out.push(chain);
    Ok(())
}

fn intern(names: &mut HashMap<String, Arc<str>>, name: &str) -> Arc<str> {
    if let Some(shared) = names.get(name) {
        return shared.clone();
    }
    let shared: Arc<str> = name.into();
    names.insert(name.to_string(), shared.clone());
    shared
}

fn parse_header(
    line_text: &str,
    line: usize,
    names: &mut HashMap<String, Arc<str>>,
) -> Result<Chain, ChainError> {
    let f: Vec<&str> = line_text.split_whitespace().collect();
    // The id is the thirteenth field. Mapping results name chains by it, so a
    // missing one is an error rather than a default every such chain would share.
    if f.len() != 13 {
        return Err(ChainError::BadHeader {
            line,
            reason: format!("expected 13 fields, the last the chain id, got {}", f.len()),
        });
    }
    if Strand::parse(f[4], line)? == Strand::Minus {
        return Err(ChainError::ReverseSourceStrand { line });
    }
    Ok(Chain {
        score: f[1].parse().map_err(|_| ChainError::BadHeader {
            line,
            reason: format!("score {:?} is not a number", f[1]),
        })?,
        source_name: intern(names, f[2]),
        source_size: parse_u32(Some(&f[3]), line, "source size")?,
        source_start: parse_u32(Some(&f[5]), line, "source start")?,
        source_end: parse_u32(Some(&f[6]), line, "source end")?,
        dest_name: intern(names, f[7]),
        dest_size: parse_u32(Some(&f[8]), line, "dest size")?,
        dest_strand: Strand::parse(f[9], line)?,
        dest_start: parse_u32(Some(&f[10]), line, "dest start")?,
        dest_end: parse_u32(Some(&f[11]), line, "dest end")?,
        id: f[12].parse().map_err(|_| ChainError::BadHeader {
            line,
            reason: format!("chain id {:?} is not a number", f[12]),
        })?,
        blocks: Vec::new(),
    })
}

fn parse_u32(v: Option<&&str>, line: usize, what: &str) -> Result<u32, ChainError> {
    v.ok_or_else(|| ChainError::BadBlock {
        line,
        reason: format!("missing {what}"),
    })?
    .parse()
    .map_err(|_| ChainError::BadBlock {
        line,
        reason: format!("{what} is not a number"),
    })
}
