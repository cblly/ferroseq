
500,000 reads x 150 bp | x86_64 | 2 CPUs | POLARS_MAX_THREADS=1 | Python 3.13.18 | polars 2.2.0

| Task | Implementation | Time (s) | ferroseq is N x faster |
|---|---|---:|---:|
| GC content | ferroseq (Polars expr) | 0.039 | — |
| GC content | Polars built-ins (str.count_matches) | 2.249 | 57.0x |
| GC content | pandas .str.count | 10.999 | 278.9x |
| GC content | Biopython gc_fraction loop | 1.797 | 45.6x |
| Reverse complement | ferroseq (Polars expr) | 0.041 | — |
| Reverse complement | Polars built-ins (reverse + replace_many) | 3.061 | 74.0x |
| Reverse complement | Python str.translate()[::-1] loop | 0.253 | 6.1x |
| Reverse complement | Biopython Seq.reverse_complement loop | 0.633 | 15.3x |
| Translate (table 1) | ferroseq (Polars expr) | 0.202 | — |
| Translate (table 1) | Biopython Seq.translate loop | 8.761 | 43.4x |
| IUPAC motif count RGATCY | ferroseq (Polars expr) | 0.076 | — |
| IUPAC motif count RGATCY | Polars built-ins (regex [AG]GATC[CT]) | 0.053 | 0.7x |
| IUPAC motif count RGATCY | Python re loop | 1.285 | 16.9x |
| Expected errors (FASTQ) | ferroseq (Polars expr) | 0.044 | — |
| Expected errors (FASTQ) | NumPy (join + reduceat) | 0.447 | 10.2x |
| Expected errors (FASTQ) | Python loop | 7.942 | 181.8x |
| Read FASTQ -> DataFrame | ferroseq.read_fastq | 0.140 | — |
| Read FASTQ -> DataFrame | Biopython FastqGeneralIterator -> pandas | 1.065 | 7.6x |
