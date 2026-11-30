//! Composition statistics.

use crate::alphabet::{GC_PACKED, MASK};

/// GC fraction, matching Biopython's `gc_fraction(seq, ambiguous="remove")`:
/// `(G + C + S) / (G + C + S + A + T + U + W)`, case-insensitive. Other symbols
/// (N, other ambiguity codes, gaps) are ignored. Returns `None` when no countable base is present.
#[inline]
pub fn gc_content(seq: &[u8]) -> Option<f64> {
    // Branchless: one table lookup per base, both counts packed into one u32 (16 bits each).
    let (mut strong, mut weak) = (0u64, 0u64);
    for chunk in seq.chunks(u16::MAX as usize) {
        let acc: u32 = chunk.iter().map(|&b| GC_PACKED[b as usize]).sum();
        strong += u64::from(acc & 0xFFFF);
        weak += u64::from(acc >> 16);
    }
    let total = strong + weak;
    (total > 0).then(|| strong as f64 / total as f64)
}

/// A 256-entry membership table for [`count_bytes`].
pub fn byte_set(letters: &[u8]) -> [bool; 256] {
    let mut t = [false; 256];
    for &b in letters {
        t[b as usize] = true;
    }
    t
}

/// Number of bytes of `seq` that are in `set` (exact, case-sensitive; build `set` with [`byte_set`]).
#[inline]
pub fn count_bytes(seq: &[u8], set: &[bool; 256]) -> u32 {
    seq.iter().map(|&b| u32::from(set[b as usize])).sum()
}

/// GC skew `(G - C) / (G + C)`; `None` if the sequence has no G or C.
#[inline]
pub fn gc_skew(seq: &[u8]) -> Option<f64> {
    let (mut g, mut c) = (0i64, 0i64);
    for &b in seq {
        match b {
            b'G' | b'g' => g += 1,
            b'C' | b'c' => c += 1,
            _ => {}
        }
    }
    if g + c == 0 {
        None
    } else {
        Some((g - c) as f64 / (g + c) as f64)
    }
}

/// Supported alphabets for [`is_valid`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Alphabet {
    Dna,
    Rna,
    Protein,
}

impl Alphabet {
    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "dna" => Some(Self::Dna),
            "rna" => Some(Self::Rna),
            "protein" | "aa" | "amino" => Some(Self::Protein),
            _ => None,
        }
    }
}

/// True if every symbol belongs to the alphabet (case-insensitive).
/// With `iupac = true`, nucleotide ambiguity codes (N, R, Y, ...) and protein codes B, Z, X, J, U, O are allowed.
/// Gaps (`-`) are allowed when `allow_gaps` is true. Empty sequences are valid.
pub fn is_valid(seq: &[u8], alphabet: Alphabet, iupac: bool, allow_gaps: bool) -> bool {
    seq.iter().all(|&b| {
        if allow_gaps && (b == b'-' || b == b'.') {
            return true;
        }
        let u = b.to_ascii_uppercase();
        match alphabet {
            Alphabet::Dna | Alphabet::Rna => {
                let core = match alphabet {
                    Alphabet::Dna => matches!(u, b'A' | b'C' | b'G' | b'T'),
                    _ => matches!(u, b'A' | b'C' | b'G' | b'U'),
                };
                core || (iupac
                    && MASK[u as usize] != 0
                    && u != b'T'
                    && u != b'U'
                    && !matches!(u, b'A' | b'C' | b'G'))
            }
            Alphabet::Protein => {
                matches!(
                    u,
                    b'A' | b'C'
                        | b'D'
                        | b'E'
                        | b'F'
                        | b'G'
                        | b'H'
                        | b'I'
                        | b'K'
                        | b'L'
                        | b'M'
                        | b'N'
                        | b'P'
                        | b'Q'
                        | b'R'
                        | b'S'
                        | b'T'
                        | b'V'
                        | b'W'
                        | b'Y'
                        | b'*'
                ) || (iupac && matches!(u, b'B' | b'Z' | b'X' | b'J' | b'U' | b'O'))
            }
        }
    })
}

/// Shannon entropy (bits) of the symbol distribution, case-insensitive. `None` for empty input.
pub fn shannon_entropy(seq: &[u8]) -> Option<f64> {
    if seq.is_empty() {
        return None;
    }
    let mut counts = [0usize; 256];
    for &b in seq {
        counts[b.to_ascii_uppercase() as usize] += 1;
    }
    let n = seq.len() as f64;
    let mut h = 0.0;
    for &c in counts.iter().filter(|&&c| c > 0) {
        let p = c as f64 / n;
        h -= p * p.log2();
    }
    Some(h + 0.0) // + 0.0 turns -0.0 into 0.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gc_basic() {
        assert_eq!(gc_content(b"GGCCAATT"), Some(0.5));
        assert_eq!(gc_content(b"ggcc"), Some(1.0));
        assert_eq!(gc_content(b"NNNN"), None);
        assert_eq!(gc_content(b""), None);
        // S counts as strong, W as weak, N ignored
        assert_eq!(gc_content(b"SWNN"), Some(0.5));
        // longer than one packing chunk
        let long = [b"GC".repeat(40_000), b"AT".repeat(10_000)].concat();
        assert_eq!(gc_content(&long), Some(0.8));
    }

    #[test]
    fn counting() {
        let set = byte_set(b"GCgc");
        assert_eq!(count_bytes(b"GGccAATTNN", &set), 4);
        assert_eq!(count_bytes(b"", &set), 0);
        assert_eq!(count_bytes(b"A-C .", &byte_set(b"- .")), 3);
    }

    #[test]
    fn skew() {
        assert_eq!(gc_skew(b"GGGC"), Some(0.5));
        assert_eq!(gc_skew(b"AT"), None);
    }

    #[test]
    fn validity() {
        assert!(is_valid(b"ACGTacgt", Alphabet::Dna, false, false));
        assert!(!is_valid(b"ACGU", Alphabet::Dna, false, false));
        assert!(is_valid(b"ACGN", Alphabet::Dna, true, false));
        assert!(!is_valid(b"ACGN", Alphabet::Dna, false, false));
        assert!(is_valid(b"ACGU", Alphabet::Rna, false, false));
        assert!(!is_valid(b"ACGT", Alphabet::Rna, true, false));
        assert!(is_valid(b"AC-GT", Alphabet::Dna, false, true));
        assert!(is_valid(b"MKVL*", Alphabet::Protein, false, false));
        assert!(!is_valid(b"MKVLX", Alphabet::Protein, false, false));
    }

    #[test]
    fn entropy() {
        assert_eq!(shannon_entropy(b"AAAA"), Some(0.0));
        assert!((shannon_entropy(b"ACGT").unwrap() - 2.0).abs() < 1e-12);
    }
}
