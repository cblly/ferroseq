//! Pairwise sequence distances (case-insensitive).

/// Number of mismatching positions; `None` if lengths differ.
#[inline]
pub fn hamming(a: &[u8], b: &[u8]) -> Option<u32> {
    if a.len() != b.len() {
        return None;
    }
    Some(
        a.iter()
            .zip(b)
            .filter(|(x, y)| !x.eq_ignore_ascii_case(y))
            .count() as u32,
    )
}

/// Levenshtein edit distance (substitutions, insertions, deletions all cost 1).
/// O(len(a) * len(b)) time, O(min) memory: intended for reads, barcodes and primers, not genomes.
pub fn levenshtein(a: &[u8], b: &[u8]) -> u32 {
    let (a, b) = if a.len() < b.len() { (b, a) } else { (a, b) };
    let mut prev: Vec<u32> = (0..=b.len() as u32).collect();
    let mut cur = vec![0u32; b.len() + 1];
    for (i, ca) in a.iter().enumerate() {
        cur[0] = i as u32 + 1;
        for (j, cb) in b.iter().enumerate() {
            let sub = prev[j] + u32::from(!ca.eq_ignore_ascii_case(cb));
            cur[j + 1] = sub.min(prev[j + 1] + 1).min(cur[j] + 1);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distances() {
        assert_eq!(hamming(b"ACGT", b"acgA"), Some(1));
        assert_eq!(hamming(b"ACG", b"ACGT"), None);
        assert_eq!(levenshtein(b"kitten", b"sitting"), 3);
        assert_eq!(levenshtein(b"", b"ACG"), 3);
        assert_eq!(levenshtein(b"ACGT", b"acgt"), 0);
    }
}
