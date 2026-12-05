# Changelog

## Unreleased

### GeneFrames (new)
- `fs.GeneFrame`: a whole genome held chromosome by chromosome (2 or 200+), opened lazily from FASTA
  (uses a `.fai` if present) so each chromosome is read only when first used.
- Logged, reversible edits per chromosome: `substitute`, `insert`, `delete`, `replace`, `invert`,
  plus `knockout(gene)`, `apply_edits(table)` and `undo()`. Each edit records method, reason, author,
  tags, timestamp, the bases removed, and its position in the reference.
- Label structure for GeneFrames (species, taxon, strain, sex, ploidy, assembly…), chromosomes
  (role, topology, copy number, haplotype, aliases…), features and edits, with validation and a
  JSON Schema (`ferroseq/geneframe/geneframe.schema.json`).
- Annotations (`read_gff`, `add_features`) follow edits: coordinates shift and features are marked
  `edited` or `deleted`. `gene_sequence`, `feature_sequences` (strand-aware, ready for `.seq`).
- `.gframe` save format (FASTA + `.fai`, Parquet, JSON manifest) via `write` / `fs.read_geneframe`,
  with `verify()` to check the edit log rewinds to the reference. Exports: `to_fasta`, `to_vcf`, `to_gff`.
- `copy_gene` / `copy_region`: copy a gene or any region (even half a chromosome) into another
- `translocate` (cut-and-paste a region between or within chromosomes), `mask_region` (soft/hard
  masking), `find_sites` (locate a motif: restriction sites, CRISPR targets, PAM; both strands,
  mismatches) and `apply_vcf` (apply a VCF's variants as edits; the inverse of `to_vcf`).
  chromosome, or within one. The edit engine is a Rust piece table whose pieces share memory, so a
  copy takes ~6 µs whatever its length.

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
