use genome_treadle::ChainSet;
use std::time::Instant;

fn main() {
    let path = std::env::args().nth(1).expect("usage: load <chain file>");
    let text = std::fs::read_to_string(&path).expect("readable chain file");
    let t = Instant::now();
    let set = match ChainSet::from_text(&text) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("PARSE FAILED: {e}");
            std::process::exit(1);
        }
    };
    let elapsed = t.elapsed();
    println!(
        "parsed+indexed in {:?}: {} chains, {} blocks, {} source sequences",
        elapsed,
        set.chain_count(),
        set.block_count(),
        set.source_lengths().len()
    );

    for (seq, pos) in [
        ("chr1", 100_000u32),
        ("chr1", 1_000_000),
        ("chr7", 55_174_771),
        ("chrX", 150_649_734),
    ] {
        let hit = set.map_position(seq, pos).expect("valid position");
        match hit.correspondences.first() {
            Some(c) => println!(
                "  {seq}:{pos} -> {}:{} (chain {}, ambiguous={})",
                c.dest_name,
                c.dest_start,
                c.chain_id,
                hit.is_ambiguous()
            ),
            None => println!("  {seq}:{pos} -> unmapped ({:?})", hit.uncovered),
        }
    }
    let span = set
        .map("chr1", 1_000_000, 1_300_000)
        .expect("valid interval");
    println!(
        "  chr1:1000000-1300000 -> {} pieces, {} gaps, fully_covered={}",
        span.correspondences.len(),
        span.uncovered.len(),
        span.is_fully_covered()
    );
}
