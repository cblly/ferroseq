# Changelog

## 0.1.0 (2026-11-30)

### Library
- `.seq` namespace for Polars expressions and Series and for pandas Series (registered lazily: importing
  ferroseq no longer imports pandas).
- Kernels: GC content and skew, entropy, alphabet validation, reverse complement, complement,
  transcription, translation (NCBI tables 1–6, 11; IUPAC codons resolved like Biopython, incl. B/Z/J),
  IUPAC motif search (bitap) with up to k mismatches and both strands, k-mers, base counting,
  Hamming and Levenshtein distance, Phred statistics, Q≥n counts, 3' quality trimming.
- I/O: `read_*` with `columns`/`n_rows` and stdin/bytes/file-object sources; `scan_*` LazyFrames with
  projection, limit and predicate pushdown for streaming; `iter_batches`; writers accept LazyFrames,
  write to stdout and keep descriptions. Gzip via the pure-Rust zlib-rs backend.
- `stats()`: seqkit-stats-compatible summary in one Rust pass per file.
- Helpers: `quality_trim`, `filter_reads` (length, EE, mean Q, N fraction, GC), `kmer_counts`,
  `show_versions`.

### Command line
- `ferroseq stats | grep | filter | trim | convert | fx2tab`, streaming, stdin/stdout, gzip, and
  clean exit on closed pipes.

### Packaging
- abi3 wheels for Python 3.11+; GitHub Actions for CI and PyPI trusted publishing; Bioconda recipe in
  `packaging/bioconda/`.
