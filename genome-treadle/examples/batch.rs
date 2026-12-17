use genome_treadle::{ChainSet, Strand};
use std::io::{self, BufRead, Write};

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: batch <chain file> < positions.tsv");
    let text = std::fs::read_to_string(&path).expect("readable chain");
    let set = ChainSet::from_text(&text).expect("parses");
    let stdin = io::stdin();
    let out = io::stdout();
    let mut w = io::BufWriter::new(out.lock());
    for line in stdin.lock().lines() {
        let line = line.unwrap();
        let mut it = line.trim().split('\t');
        let (Some(seq), Some(pos)) = (it.next(), it.next()) else {
            continue;
        };
        let pos: u32 = pos.parse().unwrap();
        let hit = set.map_position(seq, pos).unwrap();
        // Emit every candidate, sorted, so ambiguous sites compare too.
        let mut hits: Vec<String> = hit
            .correspondences
            .iter()
            .map(|c| {
                format!(
                    "{}:{}:{}",
                    c.dest_name,
                    c.dest_start,
                    if c.strand == Strand::Plus { '+' } else { '-' }
                )
            })
            .collect();
        hits.sort();
        hits.dedup();
        writeln!(
            w,
            "{seq}\t{pos}\t{}",
            if hits.is_empty() {
                "-".into()
            } else {
                hits.join(",")
            }
        )
        .unwrap();
    }
}
