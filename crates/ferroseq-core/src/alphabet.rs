//! Byte-level lookup tables for nucleotide alphabets (IUPAC aware, case preserving).

/// Bit masks for IUPAC nucleotide codes: A=1, C=2, G=4, T/U=8. Non-nucleotides map to 0.
pub const fn iupac_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 1 | 4,
        b'Y' => 2 | 8,
        b'S' => 2 | 4,
        b'W' => 1 | 8,
        b'K' => 4 | 8,
        b'M' => 1 | 2,
        b'B' => 2 | 4 | 8,
        b'D' => 1 | 4 | 8,
        b'H' => 1 | 2 | 8,
        b'V' => 1 | 2 | 4,
        b'N' => 15,
        _ => 0,
    }
}

const fn build_mask_table() -> [u8; 256] {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = iupac_mask(i as u8);
        i += 1;
    }
    t
}

/// `MASK[b]` is the IUPAC bit mask of byte `b` (0 for anything that is not a nucleotide code).
pub static MASK: [u8; 256] = build_mask_table();

const fn complement_byte(b: u8, rna: bool) -> u8 {
    let lower = b.is_ascii_lowercase();
    let up = b.to_ascii_uppercase();
    let c = match up {
        b'A' => {
            if rna {
                b'U'
            } else {
                b'T'
            }
        }
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        b'N' => b'N',
        _ => return b, // gaps, '*', digits etc. pass through untouched
    };
    if lower {
        c.to_ascii_lowercase()
    } else {
        c
    }
}

const fn build_complement_table(rna: bool) -> [u8; 256] {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = complement_byte(i as u8, rna);
        i += 1;
    }
    t
}

/// DNA complement table (A<->T, C<->G, IUPAC codes complemented, case preserved).
pub static COMPLEMENT_DNA: [u8; 256] = build_complement_table(false);
/// RNA complement table (A<->U, C<->G, IUPAC codes complemented, case preserved).
pub static COMPLEMENT_RNA: [u8; 256] = build_complement_table(true);

/// Classification used by GC content: 1 = strong (G, C, S), 2 = weak (A, T, U, W), 0 = other.
const fn build_gc_table() -> [u8; 256] {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = match (i as u8).to_ascii_uppercase() {
            b'G' | b'C' | b'S' => 1,
            b'A' | b'T' | b'U' | b'W' => 2,
            _ => 0,
        };
        i += 1;
    }
    t
}

pub static GC_CLASS: [u8; 256] = build_gc_table();

/// Packed GC classification for branchless counting: strong bases add 1, weak bases add 1 << 16.
const fn build_gc_packed() -> [u32; 256] {
    let mut t = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = match build_gc_table()[i] {
            1 => 1,
            2 => 1 << 16,
            _ => 0,
        };
        i += 1;
    }
    t
}

pub static GC_PACKED: [u32; 256] = build_gc_packed();
