use genome_treadle::{ChainError, ChainSet, QueryError, Side, Strand};

/// Three blocks with a gap between the first and second: 20 source bases against 30
/// destination bases, so anything spanning it fragments and changes length.
const GAPPED: &str = "\
chain 100 chr1 1000 + 10 210 chrA 2000 + 100 310 1
50 20 30
100 0 0
30
";

const MINUS: &str = "\
chain 90 chr2 500 + 0 100 chrB 1000 - 200 300 2
100
";

/// Two chains covering the same source span — a duplicated region.
const OVERLAPPING: &str = "\
chain 500 chr3 900 + 0 100 chrC 900 + 0 100 7
100

chain 400 chr3 900 + 50 150 chrD 900 + 700 800 8
100
";

fn set(text: &str) -> ChainSet {
    ChainSet::from_text(text).expect("fixture parses")
}

#[test]
fn maps_a_position_inside_a_block() {
    let hit = set(GAPPED).map_position("chr1", 20).unwrap();
    assert!(hit.is_fully_covered());
    assert!(!hit.is_ambiguous());
    assert_eq!(hit.correspondences.len(), 1);
    let c = &hit.correspondences[0];
    assert_eq!((c.dest_start, c.dest_end), (110, 111));
    assert_eq!(&*c.dest_name, "chrA");
}

#[test]
fn an_interval_spanning_a_gap_fragments_and_reports_the_hole() {
    let hit = set(GAPPED).map("chr1", 55, 85).unwrap();
    assert_eq!(hit.correspondences.len(), 2);
    assert_eq!(hit.uncovered, vec![(60, 80)]);
    assert!(!hit.is_fully_covered());
    // Not ambiguous: both pieces come from the same chain.
    assert!(!hit.is_ambiguous());
    assert!(hit.is_fragmented());

    let (a, b) = (&hit.correspondences[0], &hit.correspondences[1]);
    assert_eq!((a.source_start, a.source_end), (55, 60));
    assert_eq!((a.dest_start, a.dest_end), (145, 150));
    assert_eq!((b.source_start, b.source_end), (80, 85));
    assert_eq!((b.dest_start, b.dest_end), (180, 185));

    // The 20-base source gap became 30 destination bases; the caller can see that
    // because both halves are reported, not just the pieces that mapped.
    let source_span = b.source_start - a.source_end;
    let dest_span = b.dest_start - a.dest_end;
    assert_eq!((source_span, dest_span), (20, 30));
    assert_eq!(hit.length_delta(), Some(10));
}

#[test]
fn length_delta_is_zero_within_a_block_and_undefined_without_exactly_one_chain() {
    assert_eq!(
        set(GAPPED).map("chr1", 15, 40).unwrap().length_delta(),
        Some(0)
    );
    assert_eq!(
        set(MINUS).map("chr2", 0, 10).unwrap().length_delta(),
        Some(0)
    );
    assert_eq!(set(GAPPED).map("chr1", 0, 5).unwrap().length_delta(), None);
    assert_eq!(
        set(OVERLAPPING).map("chr3", 60, 70).unwrap().length_delta(),
        None
    );
}

#[test]
fn a_position_outside_every_chain_is_uncovered_not_silently_dropped() {
    let hit = set(GAPPED).map("chr1", 0, 5).unwrap();
    assert!(hit.correspondences.is_empty());
    assert_eq!(hit.uncovered, vec![(0, 5)]);
}

#[test]
fn an_unknown_sequence_is_uncovered_rather_than_an_error() {
    let hit = set(GAPPED).map("chrZZ", 0, 100).unwrap();
    assert_eq!(hit.uncovered, vec![(0, 100)]);
}

#[test]
fn a_minus_strand_chain_mirrors_destination_coordinates() {
    let hit = set(MINUS).map("chr2", 0, 10).unwrap();
    let c = &hit.correspondences[0];
    assert_eq!(c.strand, Strand::Minus);
    // The chain's own frame is [200, 210) against a 1000-base sequence.
    assert_eq!((c.dest_start, c.dest_end), (790, 800));
}

#[test]
fn overlapping_chains_are_all_reported_never_resolved_by_score() {
    let hit = set(OVERLAPPING).map("chr3", 60, 70).unwrap();
    assert!(hit.is_ambiguous());
    assert_eq!(hit.correspondences.len(), 2);
    assert_eq!(hit.chain_ids().len(), 2);
    // Both destinations survive; the higher-scoring chain is not preferred here.
    let mut dests: Vec<&str> = hit.correspondences.iter().map(|c| &*c.dest_name).collect();
    dests.sort_unstable();
    assert_eq!(dests, vec!["chrC", "chrD"]);
    assert!(hit.is_fully_covered());
}

#[test]
fn a_point_under_two_chains_is_ambiguous_but_not_fragmented() {
    let hit = set(OVERLAPPING).map_position("chr3", 75).unwrap();
    assert_eq!(hit.correspondences.len(), 2);
    assert!(hit.is_ambiguous());
    assert!(!hit.is_fragmented());
}

#[test]
fn a_point_is_just_a_one_base_interval() {
    let s = set(GAPPED);
    assert_eq!(
        format!("{:?}", s.map_position("chr1", 20).unwrap().correspondences),
        format!("{:?}", s.map("chr1", 20, 21).unwrap().correspondences)
    );
}

#[test]
fn an_empty_or_inverted_interval_is_refused() {
    let s = set(GAPPED);
    assert_eq!(
        s.map("chr1", 50, 50).unwrap_err(),
        QueryError::EmptyInterval { start: 50, end: 50 }
    );
    assert_eq!(
        s.map("chr1", 80, 20).unwrap_err(),
        QueryError::EmptyInterval { start: 80, end: 20 }
    );
}

#[test]
fn the_last_u32_position_is_refused_rather_than_wrapping() {
    assert_eq!(
        set(GAPPED).map_position("chr1", u32::MAX).unwrap_err(),
        QueryError::PositionOutOfRange { pos: u32::MAX }
    );
}

#[test]
fn a_reverse_strand_source_is_refused() {
    let bad = "chain 100 chr1 1000 - 10 210 chrA 2000 + 100 310 1\n200\n";
    assert!(ChainSet::from_text(bad).is_err());
}

#[test]
fn a_header_without_a_chain_id_is_refused() {
    let no_id = "chain 100 chr1 1000 + 0 10 chrA 1000 + 0 10\n10\n";
    assert!(matches!(
        ChainSet::from_text(no_id),
        Err(ChainError::BadHeader { line: 1, .. })
    ));
}

#[test]
fn two_chains_sharing_an_id_are_refused() {
    let dup = "chain 1 chr1 1000 + 0 10 chrA 1000 + 0 10 5\n10\n\n\
               chain 1 chr1 1000 + 20 30 chrA 1000 + 20 30 5\n10\n";
    assert_eq!(
        ChainSet::from_text(dup).unwrap_err(),
        ChainError::DuplicateChainId { id: 5 }
    );
}

#[test]
fn a_sequence_given_two_lengths_is_refused() {
    let text = "chain 1 chr1 1000 + 0 10 chrA 1000 + 0 10 1\n10\n\n\
                chain 1 chr1 1000 + 20 30 chrA 1001 + 20 30 2\n10\n";
    assert_eq!(
        ChainSet::from_text(text).unwrap_err(),
        ChainError::InconsistentLength {
            side: Side::Dest,
            name: "chrA".into(),
            first: 1000,
            second: 1001,
        }
    );
}

#[test]
fn indexing_reports_what_it_loaded() {
    let s = set(GAPPED);
    assert_eq!(s.chain_count(), 1);
    assert_eq!(s.block_count(), 3);
    assert_eq!(
        s.source_lengths().iter().collect::<Vec<_>>(),
        vec![(&"chr1".to_string(), &1000)]
    );
    assert_eq!(
        s.dest_lengths().iter().collect::<Vec<_>>(),
        vec![(&"chrA".to_string(), &2000)]
    );
}
