//! k-mer extraction.

use crate::transform::reverse_complement_into;

/// Call `f` for every k-mer (window of length `k`) of `seq`.
/// With `canonical`, each k-mer is upper-cased and replaced by the lexicographically smaller of
/// itself and its reverse complement (DNA only).
pub fn for_each_kmer<F: FnMut(&[u8])>(seq: &[u8], k: usize, canonical: bool, mut f: F) {
    if k == 0 || seq.len() < k {
        return;
    }
    if !canonical {
        seq.windows(k).for_each(f);
        return;
    }
    let mut fwd = Vec::with_capacity(k);
    let mut rc = Vec::with_capacity(k);
    for w in seq.windows(k) {
        fwd.clear();
        fwd.extend(w.iter().map(u8::to_ascii_uppercase));
        rc.clear();
        reverse_complement_into(&fwd, false, &mut rc);
        f(if rc < fwd { &rc } else { &fwd });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn collect(seq: &[u8], k: usize, c: bool) -> Vec<String> {
        let mut v = Vec::new();
        for_each_kmer(seq, k, c, |x| {
            v.push(String::from_utf8(x.to_vec()).unwrap())
        });
        v
    }

    #[test]
    fn kmers() {
        assert_eq!(collect(b"ACGTA", 3, false), ["ACG", "CGT", "GTA"]);
        assert_eq!(collect(b"AC", 3, false), Vec::<String>::new());
        assert_eq!(collect(b"ACGTA", 0, false), Vec::<String>::new());
        // TTT -> canonical AAA; ACG rc CGT -> ACG
        assert_eq!(collect(b"TTT", 3, true), ["AAA"]);
        assert_eq!(collect(b"cgt", 3, true), ["ACG"]);
    }
}
