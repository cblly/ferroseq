//! IUPAC-aware motif search. A sequence position matches a motif position when the set of
//! bases the sequence symbol can stand for is a subset of the motif's set: sequence `A` matches
//! motif `R` (A/G) or `N`, but sequence `N` does *not* match motif `A`.

use crate::alphabet::MASK;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MotifError(pub String);

impl std::fmt::Display for MotifError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for MotifError {}

#[inline]
const fn complement_mask(m: u8) -> u8 {
    ((m & 1) << 3) | ((m & 8) >> 3) | ((m & 2) << 1) | ((m & 4) >> 1)
}

/// A compiled nucleotide motif.
///
/// Motifs up to 64 bp are matched with a bit-parallel shift-and (bitap) scan: one table lookup,
/// one shift and one AND per sequence byte, independent of motif length. Longer motifs fall back
/// to a window scan.
#[derive(Debug, Clone)]
pub struct Motif {
    max_mismatches: usize,
    fwd: Vec<u8>,
    rev: Option<Vec<u8>>, // None if single-strand search or the motif is its own reverse complement
    fwd_tab: Option<Box<[u64; 256]>>,
    rev_tab: Option<Box<[u64; 256]>>,
}

/// `t[b]` has bit j set when sequence byte `b` is allowed at motif position j.
fn bitap_table(masks: &[u8]) -> Box<[u64; 256]> {
    let mut t = Box::new([0u64; 256]);
    for (b, slot) in t.iter_mut().enumerate() {
        let s = MASK[b];
        if s == 0 {
            continue;
        }
        for (j, &m) in masks.iter().enumerate() {
            if s & m == s {
                *slot |= 1 << j;
            }
        }
    }
    t
}

impl Motif {
    pub fn new(pattern: &[u8], both_strands: bool) -> Result<Self, MotifError> {
        Self::with_mismatches(pattern, both_strands, 0)
    }

    /// Compile a motif that tolerates up to `max_mismatches` substitutions (Hamming distance).
    /// A mismatch is any position where the sequence symbol is not allowed by the motif symbol.
    pub fn with_mismatches(
        pattern: &[u8],
        both_strands: bool,
        max_mismatches: usize,
    ) -> Result<Self, MotifError> {
        if pattern.is_empty() {
            return Err(MotifError("motif must not be empty".into()));
        }
        if max_mismatches >= pattern.len() {
            return Err(MotifError(format!(
                "max_mismatches ({max_mismatches}) must be smaller than the motif length ({})",
                pattern.len()
            )));
        }
        let fwd: Vec<u8> = pattern
            .iter()
            .map(|&b| match MASK[b as usize] {
                0 => Err(MotifError(format!(
                    "invalid symbol {:?} in motif; use IUPAC nucleotide codes",
                    b as char
                ))),
                m => Ok(m),
            })
            .collect::<Result<_, _>>()?;
        let rev = if both_strands {
            let r: Vec<u8> = fwd.iter().rev().map(|&m| complement_mask(m)).collect();
            (r != fwd).then_some(r)
        } else {
            None
        };
        let bitap = fwd.len() <= 64;
        let fwd_tab = bitap.then(|| bitap_table(&fwd));
        let rev_tab = if bitap {
            rev.as_deref().map(bitap_table)
        } else {
            None
        };
        Ok(Self {
            max_mismatches,
            fwd,
            rev,
            fwd_tab,
            rev_tab,
        })
    }

    pub fn len(&self) -> usize {
        self.fwd.len()
    }

    pub fn is_empty(&self) -> bool {
        self.fwd.is_empty()
    }

    #[inline]
    fn allowed(m: u8, b: u8) -> bool {
        let s = MASK[b as usize];
        s != 0 && s & m == s
    }

    #[inline]
    fn hit(masks: &[u8], window: &[u8], k: usize) -> bool {
        if k == 0 {
            return masks.iter().zip(window).all(|(&m, &b)| Self::allowed(m, b));
        }
        let mut miss = 0;
        for (&m, &b) in masks.iter().zip(window) {
            if !Self::allowed(m, b) {
                miss += 1;
                if miss > k {
                    return false;
                }
            }
        }
        true
    }

    #[inline]
    fn hit_any(&self, window: &[u8]) -> bool {
        let k = self.max_mismatches;
        Self::hit(&self.fwd, window, k)
            || self.rev.as_deref().is_some_and(|r| Self::hit(r, window, k))
    }

    /// Visit match start positions in increasing order; `f` returns `false` to stop early.
    #[inline]
    fn scan<F: FnMut(usize) -> bool>(&self, seq: &[u8], mut f: F) {
        let m = self.len();
        if seq.len() < m {
            return;
        }
        // Only the bitap paths (motifs <= 64 bp) use `high`; avoid an overflowing shift otherwise.
        let high = if m <= 64 { 1u64 << (m - 1) } else { 0 };
        if self.max_mismatches > 0 {
            if let Some(tf) = &self.fwd_tab {
                let k = self.max_mismatches;
                let mut rf = vec![0u64; k + 1];
                let mut rr = vec![0u64; if self.rev_tab.is_some() { k + 1 } else { 0 }];
                for (i, &b) in seq.iter().enumerate() {
                    let hit_f = Self::bitap_step(&mut rf, tf[b as usize]) & high != 0;
                    let hit_r = match &self.rev_tab {
                        Some(tr) => Self::bitap_step(&mut rr, tr[b as usize]) & high != 0,
                        None => false,
                    };
                    if (hit_f || hit_r) && i + 1 >= m && !f(i + 1 - m) {
                        return;
                    }
                }
            } else {
                for (i, w) in seq.windows(m).enumerate() {
                    if self.hit_any(w) && !f(i) {
                        return;
                    }
                }
            }
            return;
        }
        match (&self.fwd_tab, &self.rev_tab) {
            (Some(tf), None) => {
                let mut d = 0u64;
                for (i, &b) in seq.iter().enumerate() {
                    d = ((d << 1) | 1) & tf[b as usize];
                    if d & high != 0 && !f(i + 1 - m) {
                        return;
                    }
                }
            }
            (Some(tf), Some(tr)) => {
                let (mut df, mut dr) = (0u64, 0u64);
                for (i, &b) in seq.iter().enumerate() {
                    df = ((df << 1) | 1) & tf[b as usize];
                    dr = ((dr << 1) | 1) & tr[b as usize];
                    if (df | dr) & high != 0 && !f(i + 1 - m) {
                        return;
                    }
                }
            }
            _ => {
                for (i, w) in seq.windows(m).enumerate() {
                    if self.hit_any(w) && !f(i) {
                        return;
                    }
                }
            }
        }
    }

    /// One step of shift-and with up to `r.len() - 1` substitutions; returns the last state row.
    /// R0' = ((R0 << 1) | 1) & M;  Rj' = (((Rj << 1) | 1) & M) | ((R(j-1) << 1) | 1)
    #[inline]
    fn bitap_step(r: &mut [u64], mask: u64) -> u64 {
        let mut prev_old = r[0];
        r[0] = ((r[0] << 1) | 1) & mask;
        for slot in r.iter_mut().skip(1) {
            let old = *slot;
            *slot = (((old << 1) | 1) & mask) | ((prev_old << 1) | 1);
            prev_old = old;
        }
        r[r.len() - 1]
    }

    /// Number of (possibly overlapping) start positions where the motif matches on either searched strand.
    pub fn count(&self, seq: &[u8]) -> u32 {
        let m = self.len();
        match (
            &self.fwd_tab,
            &self.rev_tab,
            seq.len() >= m && self.max_mismatches == 0,
        ) {
            // Branch-free counting for the common exact single-strand case.
            (Some(tf), None, true) => {
                let shift = m - 1;
                let mut d = 0u64;
                let mut n = 0u32;
                for &b in seq {
                    d = ((d << 1) | 1) & tf[b as usize];
                    n += ((d >> shift) & 1) as u32;
                }
                n
            }
            _ => {
                let mut n = 0u32;
                self.scan(seq, |_| {
                    n += 1;
                    true
                });
                n
            }
        }
    }

    /// First match start position.
    pub fn find(&self, seq: &[u8]) -> Option<usize> {
        let mut first = None;
        self.scan(seq, |i| {
            first = Some(i);
            false
        });
        first
    }

    /// All match start positions (0-based).
    pub fn positions(&self, seq: &[u8]) -> Vec<u32> {
        let mut v = Vec::new();
        self.scan(seq, |i| {
            v.push(i as u32);
            true
        });
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_and_overlapping() {
        let m = Motif::new(b"AA", false).unwrap();
        assert_eq!(m.count(b"AAAA"), 3);
        assert_eq!(m.positions(b"AAAA"), vec![0, 1, 2]);
        assert_eq!(m.find(b"CCAA"), Some(2));
        assert_eq!(m.find(b"C"), None);
    }

    #[test]
    fn iupac() {
        let m = Motif::new(b"GAATTC", false).unwrap(); // EcoRI
        assert_eq!(m.count(b"xxGAATTCxxgaattc"), 2);
        let r = Motif::new(b"RGATCY", false).unwrap();
        assert_eq!(r.count(b"AGATCTGGATCC"), 2);
        // ambiguous sequence base does not satisfy a specific motif base
        assert_eq!(Motif::new(b"A", false).unwrap().count(b"N"), 0);
        assert_eq!(Motif::new(b"N", false).unwrap().count(b"ACGT"), 4);
    }

    #[test]
    fn strands() {
        let m = Motif::new(b"AAC", true).unwrap();
        assert_eq!(m.count(b"AACxxGTT"), 2);
        // palindrome counted once per position
        let p = Motif::new(b"GAATTC", true).unwrap();
        assert_eq!(p.count(b"GAATTC"), 1);
        assert!(Motif::new(b"AZ", false).is_err());
        assert!(Motif::new(b"", false).is_err());
    }

    #[test]
    fn bitap_agrees_with_window_scan() {
        // Long motif (> 64 bp) uses the window path; compare both paths on the same data.
        let seq: Vec<u8> = (0..5000u32)
            .map(|i| b"ACGTN"[((i * 7 + i / 3) % 5) as usize])
            .collect();
        for pat in [&b"ACG"[..], b"RYN", b"GTNAC", b"NNNNNNNN"] {
            for both in [false, true] {
                let fast = Motif::new(pat, both).unwrap();
                let slow_masks = &fast.fwd;
                let mut naive = Vec::new();
                for (i, w) in seq.windows(pat.len()).enumerate() {
                    if Motif::hit(slow_masks, w, 0)
                        || fast.rev.as_deref().is_some_and(|r| Motif::hit(r, w, 0))
                    {
                        naive.push(i as u32);
                    }
                }
                assert_eq!(fast.positions(&seq), naive);
                assert_eq!(fast.count(&seq) as usize, naive.len());
                assert_eq!(fast.find(&seq), naive.first().map(|&x| x as usize));
            }
        }
        let long = Motif::new(&b"A".repeat(70), false).unwrap();
        assert_eq!(long.count(&b"A".repeat(71)), 2);
    }

    #[test]
    fn mismatches() {
        let m = Motif::with_mismatches(b"GAATTC", false, 1).unwrap();
        assert_eq!(m.positions(b"GAATTC"), vec![0]);
        assert_eq!(m.positions(b"GACTTC"), vec![0]); // one substitution
        assert_eq!(m.count(b"GCCTTC"), 0); // two substitutions
        assert!(Motif::with_mismatches(b"ACG", false, 3).is_err());
        // bitap (k>0) agrees with window scan on pseudo-random data, both strands, IUPAC motifs
        let seq: Vec<u8> = (0..4000u32)
            .map(|i| b"ACGTN"[((i * 13 + i / 7 + i * i % 11) % 5) as usize])
            .collect();
        for pat in [&b"ACGTAC"[..], b"RYNNSW", b"GGATCC", b"AC"] {
            for both in [false, true] {
                for k in 1..pat.len().min(3) {
                    let fast = Motif::with_mismatches(pat, both, k).unwrap();
                    let naive: Vec<u32> = seq
                        .windows(pat.len())
                        .enumerate()
                        .filter(|(_, w)| fast.hit_any(w))
                        .map(|(i, _)| i as u32)
                        .collect();
                    assert_eq!(
                        fast.positions(&seq),
                        naive,
                        "{:?} both={both} k={k}",
                        std::str::from_utf8(pat)
                    );
                    assert_eq!(fast.count(&seq) as usize, naive.len());
                }
            }
        }
    }
}
