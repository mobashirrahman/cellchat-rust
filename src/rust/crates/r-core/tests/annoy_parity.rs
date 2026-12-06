//! `r-core::annoy` against BiocNeighbors' own `queryKNN` / `findKNN` with `AnnoyParam()`.
//!
//! The corpus (`tests/fixtures/annoy_golden.txt`, from `tests/parity/gen_annoy_golden.R`) is the
//! output of the R package itself, and the generator refuses to write it unless every search
//! gives the same answer twice. Every neighbour index and every distance is compared **bitwise**:
//! Annoy stores `f32`, so a single different rounding anywhere in the build moves a hyperplane,
//! and a moved hyperplane changes which candidates are visited -- the comparison is sensitive to
//! the whole build, not just the final distance arithmetic.

use r_core::annoy::{find_knn, query_knn, AnnoyIndex, DEFAULT_NTREES};

struct Case {
    name: String,
    n: usize,
    d: usize,
    x: Vec<f64>,
    queries: Vec<(usize, usize, Vec<f64>, Vec<usize>, Vec<f64>)>,
    finds: Vec<(usize, Vec<usize>, Vec<f64>)>,
}

fn nums(line: &str, tag: &str) -> Vec<f64> {
    let mut it = line.split('\t');
    assert_eq!(it.next(), Some(tag), "expected {tag}: {line:.80}");
    it.map(|s| s.trim().parse::<f64>().unwrap()).collect()
}

fn ints(line: &str, tag: &str) -> Vec<usize> {
    let mut it = line.split('\t');
    assert_eq!(it.next(), Some(tag), "expected {tag}: {line:.80}");
    it.map(|s| s.trim().parse::<usize>().unwrap()).collect()
}

fn load() -> Vec<Case> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../../tests/fixtures/annoy_golden.txt");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| {
        panic!(
            "{}: {e}; run tests/parity/gen_annoy_golden.R",
            path.display()
        )
    });
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let mut cases = Vec::new();
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split('\t').collect();
        assert_eq!(h[0], "CASE");
        let mut c = Case {
            name: h[1].to_string(),
            n: h[2].parse().unwrap(),
            d: h[3].parse().unwrap(),
            x: nums(lines.next().unwrap(), "X"),
            queries: Vec::new(),
            finds: Vec::new(),
        };
        loop {
            let l = lines.next().unwrap();
            let t: Vec<&str> = l.split('\t').collect();
            match t[0] {
                "QUERY" => {
                    let k = t[1].parse().unwrap();
                    let nq = t[2].parse().unwrap();
                    let q = nums(lines.next().unwrap(), "Q");
                    let i = ints(lines.next().unwrap(), "I");
                    let d = nums(lines.next().unwrap(), "D");
                    c.queries.push((k, nq, q, i, d));
                }
                "FIND" => {
                    let k = t[1].parse().unwrap();
                    let i = ints(lines.next().unwrap(), "I");
                    let d = nums(lines.next().unwrap(), "D");
                    c.finds.push((k, i, d));
                }
                "END" => break,
                other => panic!("unexpected tag {other}"),
            }
        }
        cases.push(c);
    }
    cases
}

fn first_diff(want_i: &[usize], want_d: &[f64], got_i: &[usize], got_d: &[f64]) -> Option<String> {
    if want_i.len() != got_i.len() {
        return Some(format!("length {} vs {}", want_i.len(), got_i.len()));
    }
    for r in 0..want_i.len() {
        // BiocNeighbors is 1-based.
        if want_i[r] != got_i[r] + 1 || want_d[r].to_bits() != got_d[r].to_bits() {
            return Some(format!(
                "slot {r}: want ({}, {:e}) got ({}, {:e})",
                want_i[r],
                want_d[r],
                got_i[r] + 1,
                got_d[r]
            ));
        }
    }
    None
}

#[test]
fn annoy_matches_biocneighbors_bit_for_bit() {
    let cases = load();
    assert!(cases.len() >= 20, "corpus too small: {}", cases.len());
    let mut compared = 0usize;
    let mut failures = Vec::new();
    for c in &cases {
        let idx = AnnoyIndex::build(&c.x, c.n, c.d, DEFAULT_NTREES);
        for (qi, (k, nq, q, wi, wd)) in c.queries.iter().enumerate() {
            let got = query_knn(&idx, q, *nq, *k);
            compared += wi.len();
            if let Some(why) = first_diff(wi, wd, &got.index, &got.distance) {
                failures.push(format!("{} query#{qi} k={k}: {why}", c.name));
            }
        }
        for (fi, (k, wi, wd)) in c.finds.iter().enumerate() {
            let got = find_knn(&idx, *k);
            compared += wi.len();
            if let Some(why) = first_diff(wi, wd, &got.index, &got.distance) {
                failures.push(format!("{} find#{fi} k={k}: {why}", c.name));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} of the searches differ from BiocNeighbors:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared > 10_000, "only {compared} neighbours compared");
}

/// The degenerate `load` scans, pinned by root count. With `K = d + 2` items per leaf:
/// one item makes every node a one-descendant node, so the scan runs to the start and drops one
/// (100 roots); a tree that is a single leaf finds the 50 copies and the 50 originals and drops
/// one (99); a real tree finds the 50 copies plus the last original, and drops that (50).
#[test]
fn load_rediscovers_the_roots_annoy_does() {
    let one = AnnoyIndex::build(&[1.0, 2.0], 1, 2, DEFAULT_NTREES);
    assert_eq!(one.roots().len(), 100);
    let leaf = AnnoyIndex::build(&[0.0, 0.0, 1.0, 1.0, 2.0, 0.0], 3, 2, DEFAULT_NTREES);
    assert_eq!(leaf.roots().len(), 99);
    let pts: Vec<f64> = (0..40).map(|i| (i * 7 % 13) as f64).collect();
    let real = AnnoyIndex::build(&pts, 20, 2, DEFAULT_NTREES);
    assert_eq!(real.roots().len(), 50);
}
