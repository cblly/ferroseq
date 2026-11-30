500,000 reads x 150 bp FASTQ (158 MB plain) | 2 CPUs | ferroseq 0.1.0 | seqkit v2.13.0 | Python 3.13.18 | best of 3, wall clock incl. startup

| Task | ferroseq (s) | seqkit (s) | ratio |
|---|---:|---:|---:|
| stats -a (plain FASTQ) | 0.33 | 0.67 | 2.0x faster |
| stats -a (gzip FASTQ) | 0.72 | 0.99 | 1.4x faster |
| grep motif, both strands | 0.44 | 1.00 | 2.3x faster |
| grep motif, <=1 mismatch | 0.50 | 18.13 | 36.2x faster |
| FASTQ -> FASTA | 0.26 | 0.16 | 0.6x slower |
| quality filter (max EE 1) | 0.41 | — | — |
