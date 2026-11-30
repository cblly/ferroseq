//! # ferroseq-core
//!
//! Byte-slice kernels for biological sequences. These are the engine of the `ferroseq`
//! Python package but have no Python dependency.

pub mod alphabet;
pub mod composition;
pub mod distance;
pub mod kmer;
pub mod motif;
pub mod quality;
pub mod transform;
pub mod translate;

#[cfg(feature = "io")]
pub mod io;

pub use composition::{
    byte_set, count_bytes, gc_content, gc_skew, is_valid, shannon_entropy, Alphabet,
};
pub use distance::{hamming, levenshtein};
pub use kmer::for_each_kmer;
pub use motif::{Motif, MotifError};
pub use quality::{
    count_at_least, error_table, expected_errors, mean_error_phred, mean_phred, quality_trim_index,
};
pub use transform::{
    back_transcribe_into, complement, complement_into, reverse_complement, reverse_complement_into,
    transcribe_into,
};
pub use translate::{
    table_aas, translate, translate_codon, translate_into, TranslateError, SUPPORTED_TABLES,
};
