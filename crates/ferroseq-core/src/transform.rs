//! Sequence-to-sequence transforms. All functions write into a caller-provided buffer
//! (`*_into`) so batch code can reuse one allocation, with convenience wrappers returning `Vec<u8>`.

use crate::alphabet::{COMPLEMENT_DNA, COMPLEMENT_RNA};

#[inline]
fn table(rna: bool) -> &'static [u8; 256] {
    if rna {
        &COMPLEMENT_RNA
    } else {
        &COMPLEMENT_DNA
    }
}

/// Append the reverse complement of `seq` to `out` (IUPAC aware, case preserving).
#[inline]
pub fn reverse_complement_into(seq: &[u8], rna: bool, out: &mut Vec<u8>) {
    let t = table(rna);
    out.reserve(seq.len());
    out.extend(seq.iter().rev().map(|&b| t[b as usize]));
}

pub fn reverse_complement(seq: &[u8], rna: bool) -> Vec<u8> {
    let mut v = Vec::with_capacity(seq.len());
    reverse_complement_into(seq, rna, &mut v);
    v
}

/// Append the complement (not reversed) of `seq` to `out`.
#[inline]
pub fn complement_into(seq: &[u8], rna: bool, out: &mut Vec<u8>) {
    let t = table(rna);
    out.reserve(seq.len());
    out.extend(seq.iter().map(|&b| t[b as usize]));
}

pub fn complement(seq: &[u8], rna: bool) -> Vec<u8> {
    let mut v = Vec::with_capacity(seq.len());
    complement_into(seq, rna, &mut v);
    v
}

/// DNA -> RNA (T->U, t->u).
#[inline]
pub fn transcribe_into(seq: &[u8], out: &mut Vec<u8>) {
    out.extend(seq.iter().map(|&b| match b {
        b'T' => b'U',
        b't' => b'u',
        x => x,
    }));
}

/// RNA -> DNA (U->T, u->t).
#[inline]
pub fn back_transcribe_into(seq: &[u8], out: &mut Vec<u8>) {
    out.extend(seq.iter().map(|&b| match b {
        b'U' => b'T',
        b'u' => b't',
        x => x,
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp() {
        assert_eq!(reverse_complement(b"ACGTN", false), b"NACGT");
        assert_eq!(reverse_complement(b"acgtRYKM", false), b"KMRYacgt");
        assert_eq!(reverse_complement(b"ACGU", true), b"ACGU");
        assert_eq!(reverse_complement(b"AAC-", false), b"-GTT");
        // involution
        let s = b"ACGTRYSWKMBDHVNacgtrysykmbdhvn-";
        assert_eq!(
            reverse_complement(&reverse_complement(s, false), false),
            s.to_vec()
        );
    }

    #[test]
    fn comp_and_transcribe() {
        assert_eq!(complement(b"ACGT", false), b"TGCA");
        let mut o = Vec::new();
        transcribe_into(b"ATtg", &mut o);
        assert_eq!(o, b"AUug");
        let mut o2 = Vec::new();
        back_transcribe_into(&o, &mut o2);
        assert_eq!(o2, b"ATtg");
    }
}
