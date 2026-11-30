//! Codon translation with NCBI genetic code tables and IUPAC-ambiguity resolution.

use crate::alphabet::MASK;

/// NCBI translation tables in TCAG order (codon index = 16*b1 + 4*b2 + b3 with T=0,C=1,A=2,G=3).
pub const fn table_aas(id: u8) -> Option<&'static [u8; 64]> {
    match id {
        1 | 11 => Some(b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"),
        2 => Some(b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"),
        3 => Some(b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG"),
        4 => Some(b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"),
        5 => Some(b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG"),
        6 => Some(b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"),
        _ => None,
    }
}

/// Genetic code table ids supported by [`translate`].
pub const SUPPORTED_TABLES: [u8; 7] = [1, 2, 3, 4, 5, 6, 11];

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TranslateError {
    UnknownTable(u8),
}

impl std::fmt::Display for TranslateError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            TranslateError::UnknownTable(t) => write!(
                f,
                "unsupported genetic code table {t}; supported: {:?}",
                SUPPORTED_TABLES
            ),
        }
    }
}

impl std::error::Error for TranslateError {}

/// Map an IUPAC mask bit (A=1,C=2,G=4,T=8) to its TCAG index.
const BIT_TO_TCAG: [usize; 4] = [2, 1, 3, 0]; // A, C, G, T

#[inline]
fn bits(mask: u8) -> impl Iterator<Item = usize> {
    (0..4)
        .filter(move |i| mask & (1 << i) != 0)
        .map(|i| BIT_TO_TCAG[i])
}

/// Translate one codon. Unambiguous codons are a table lookup; codons with IUPAC ambiguity codes
/// resolve to a residue when every expansion agrees, to B/Z/J for D|N, E|Q, I|L, and otherwise `X`.
/// Codons containing non-nucleotide symbols (gaps, digits) give `X`.
#[inline]
pub fn translate_codon(codon: &[u8], aas: &[u8; 64]) -> u8 {
    let (m1, m2, m3) = (
        MASK[codon[0] as usize],
        MASK[codon[1] as usize],
        MASK[codon[2] as usize],
    );
    if m1 == 0 || m2 == 0 || m3 == 0 {
        return b'X';
    }
    if m1.is_power_of_two() && m2.is_power_of_two() && m3.is_power_of_two() {
        let i = |m: u8| BIT_TO_TCAG[m.trailing_zeros() as usize];
        return aas[16 * i(m1) + 4 * i(m2) + i(m3)];
    }
    // Collect the set of residues the codon could encode (bits 0-25 = A-Z, bit 26 = stop).
    let mut set: u32 = 0;
    for a in bits(m1) {
        for b in bits(m2) {
            for c in bits(m3) {
                let aa = aas[16 * a + 4 * b + c];
                set |= if aa == b'*' {
                    1 << 26
                } else {
                    1 << (aa - b'A')
                };
            }
        }
    }
    resolve_residue_set(set)
}

const fn aa_bit(aa: u8) -> u32 {
    1 << (aa - b'A')
}

/// Single residue -> itself; {D,N} -> B, {E,Q} -> Z, {I,L} -> J (IUPAC protein codes, as Biopython);
/// anything else, including stop/amino-acid mixes, -> X.
#[inline]
fn resolve_residue_set(set: u32) -> u8 {
    if set.count_ones() == 1 {
        let i = set.trailing_zeros() as u8;
        return if i == 26 { b'*' } else { b'A' + i };
    }
    if set == aa_bit(b'D') | aa_bit(b'N') {
        b'B'
    } else if set == aa_bit(b'E') | aa_bit(b'Q') {
        b'Z'
    } else if set == aa_bit(b'I') | aa_bit(b'L') {
        b'J'
    } else {
        b'X'
    }
}

/// Append the translation of `seq` to `out`. A trailing partial codon is ignored.
/// With `to_stop`, translation ends before the first stop codon.
#[inline]
pub fn translate_into(seq: &[u8], aas: &[u8; 64], to_stop: bool, out: &mut Vec<u8>) {
    out.reserve(seq.len() / 3);
    for codon in seq.as_chunks::<3>().0 {
        let aa = translate_codon(codon, aas);
        if to_stop && aa == b'*' {
            break;
        }
        out.push(aa);
    }
}

pub fn translate(seq: &[u8], table: u8, to_stop: bool) -> Result<Vec<u8>, TranslateError> {
    let aas = table_aas(table).ok_or(TranslateError::UnknownTable(table))?;
    let mut out = Vec::with_capacity(seq.len() / 3);
    translate_into(seq, aas, to_stop, &mut out);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard() {
        assert_eq!(
            translate(b"ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", 1, false).unwrap(),
            b"MAIVMGR*KGAR*"
        );
        assert_eq!(
            translate(b"ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", 1, true).unwrap(),
            b"MAIVMGR"
        );
        assert_eq!(translate(b"atggcc", 1, false).unwrap(), b"MA");
        assert_eq!(translate(b"AUGGCC", 1, false).unwrap(), b"MA");
        assert_eq!(translate(b"ATGGC", 1, false).unwrap(), b"M");
    }

    #[test]
    fn ambiguity() {
        assert_eq!(translate(b"GCN", 1, false).unwrap(), b"A"); // all Ala
        assert_eq!(translate(b"TAR", 1, false).unwrap(), b"*"); // TAA/TAG both stop
        assert_eq!(translate(b"NNN", 1, false).unwrap(), b"X");
        assert_eq!(translate(b"AT-", 1, false).unwrap(), b"X");
        assert_eq!(translate(b"SAARAYMTTTAN", 1, false).unwrap(), b"ZBJX");
    }

    #[test]
    fn mito() {
        assert_eq!(translate(b"TGA", 2, false).unwrap(), b"W");
        assert_eq!(translate(b"AGA", 2, false).unwrap(), b"*");
        assert!(translate(b"ATG", 99, false).is_err());
    }
}
