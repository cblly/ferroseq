
500,000 reads x 150 bp | x86_64 | 2 CPUs | POLARS_MAX_THREADS=2 | Python 3.13.18 | polars 2.2.0

| Task | Implementation | Time (s) | ferroseq is N x faster |
|---|---|---:|---:|
| GC content | ferroseq (Polars expr) | 0.024 | — |
| GC content | Polars built-ins (str.count_matches) | 1.717 | 71.3x |
| GC content | pandas .str.count | 8.100 | 336.4x |
| GC content | Biopython gc_fraction loop | 1.245 | 51.7x |
| Reverse complement | ferroseq (Polars expr) | 0.021 | — |
| Reverse complement | Polars built-ins (reverse + replace_many) | 2.620 | 125.4x |
| Reverse complement | Python str.translate()[::-1] loop | 0.238 | 11.4x |
| Reverse complement | Biopython Seq.reverse_complement loop | 0.492 | 23.5x |
| Translate (table 1) | ferroseq (Polars expr) | 0.067 | — |
| Translate (table 1) | Biopython Seq.translate loop | 6.931 | 103.9x |
| IUPAC motif count RGATCY | ferroseq (Polars expr) | 0.035 | — |
| IUPAC motif count RGATCY | Polars built-ins (regex [AG]GATC[CT]) | 0.044 | 1.2x |
| IUPAC motif count RGATCY | Python re loop | 1.152 | 32.5x |
| Expected errors (FASTQ) | ferroseq (Polars expr) | 0.028 | — |
| Expected errors (FASTQ) | NumPy (join + reduceat) | 0.443 | 16.0x |
| Expected errors (FASTQ) | Python loop | 5.843 | 211.1x |
| Read FASTQ -> DataFrame | ferroseq.read_fastq | 0.128 | — |
| Read FASTQ -> DataFrame | Biopython FastqGeneralIterator -> pandas | 0.931 | 7.3x |
