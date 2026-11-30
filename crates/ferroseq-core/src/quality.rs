//! Phred quality-score statistics.

/// Error probability for every byte value given an ASCII offset (33 for Sanger/Illumina 1.8+).
/// Bytes below the offset are treated as Q0.
pub fn error_table(offset: u8) -> [f64; 256] {
    let mut t = [1.0f64; 256];
    for (b, p) in t.iter_mut().enumerate() {
        let q = (b as i32 - offset as i32).max(0) as f64;
        *p = 10f64.powf(-q / 10.0);
    }
    t
}

/// Arithmetic mean of Phred scores. `None` for an empty string.
#[inline]
pub fn mean_phred(qual: &[u8], offset: u8) -> Option<f64> {
    if qual.is_empty() {
        return None;
    }
    let sum: i64 = qual
        .iter()
        .map(|&b| (b as i64 - offset as i64).max(0))
        .sum();
    Some(sum as f64 / qual.len() as f64)
}

/// Expected number of errors in the read (sum of per-base error probabilities), as used by
/// USEARCH/VSEARCH `--fastq_maxee` filtering.
#[inline]
pub fn expected_errors(qual: &[u8], table: &[f64; 256]) -> f64 {
    qual.iter().map(|&b| table[b as usize]).sum()
}

/// Phred score of the mean error probability: `-10 log10(mean p)`. This is the "probability"
/// mean quality, which (unlike the arithmetic mean) is not inflated by a few very high scores.
#[inline]
pub fn mean_error_phred(qual: &[u8], table: &[f64; 256]) -> Option<f64> {
    if qual.is_empty() {
        return None;
    }
    let p = expected_errors(qual, table) / qual.len() as f64;
    Some(-10.0 * p.log10())
}

/// Number of bases with Phred score >= `min_q`.
#[inline]
pub fn count_at_least(qual: &[u8], offset: u8, min_q: u8) -> u32 {
    let threshold = offset.saturating_add(min_q);
    qual.iter().map(|&b| u32::from(b >= threshold)).sum()
}

/// 3' quality-trimming cut point using the BWA/cutadapt algorithm: returns the length to keep.
pub fn quality_trim_index(qual: &[u8], offset: u8, threshold: i32) -> usize {
    let n = qual.len();
    let (mut s, mut max_s, mut max_i) = (0i64, 0i64, n);
    for i in (0..n).rev() {
        s += (threshold - (qual[i] as i32 - offset as i32)) as i64;
        if s < 0 {
            break;
        }
        if s > max_s {
            max_s = s;
            max_i = i;
        }
    }
    max_i
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phred() {
        // 'I' = Q40, '!' = Q0
        assert_eq!(mean_phred(b"II", 33), Some(40.0));
        assert_eq!(mean_phred(b"", 33), None);
        let t = error_table(33);
        assert!((expected_errors(b"+5", &t) - (0.1 + 0.01)).abs() < 1e-12); // Q10 + Q20
        assert!((mean_error_phred(b"++", &t).unwrap() - 10.0).abs() < 1e-9);
    }

    #[test]
    fn at_least() {
        assert_eq!(count_at_least(b"I5+!", 33, 20), 2); // Q40, Q20 count; Q10, Q0 do not
        assert_eq!(count_at_least(b"I5+!", 33, 30), 1);
    }

    #[test]
    fn trimming() {
        // Q40 x4 then Q2 x3 -> keep 4
        assert_eq!(quality_trim_index(b"IIII###", 33, 20), 4);
        assert_eq!(quality_trim_index(b"IIII", 33, 20), 4);
        assert_eq!(quality_trim_index(b"###", 33, 20), 0);
    }
}
