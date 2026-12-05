# GeneFrames: editable, labelled genomes

A **GeneFrame** holds a whole genome chromosome by chromosome, together with:

- **labels**: which species, individual, strain, sex and reference assembly it describes, and what
  each chromosome is (autosome, sex chromosome, mitochondrion…);
- **annotations**: genes and other features, which follow your edits;
- **an edit log**: every change, with who made it, why and how, and where it falls in the reference.

A GeneFrame can hold 2 chromosomes or 200. Chromosomes load **lazily**: opening a 3 Gb genome
only indexes the file, and each chromosome is read the first time you use it.

```python
import polars as pl
import ferroseq as fs

gf = fs.GeneFrame.from_fasta(
    "GRCm39.fa",
    species="Mus musculus", taxon_id=10090, common_name="house mouse",
    strain="C57BL/6J", sex="male", assembly="GRCm39",
    assembly_accession="GCF_000001635.27", created_by="Smith lab",
    chromosome_labels={"chrX": {"copy_number": 1}, "chrY": {"copy_number": 1}},
)
gf.read_gff("GRCm39.gff3.gz")       # gene annotations (chromosome aliases are matched)
gf
# GeneFrame 'GRCm39': Mus musculus (taxon 10090), assembly GRCm39
#   61 chromosomes, 2,728,222,451 bp, 1,612,000 features, 0 edits
```

## Editing

Each chromosome has five edit operations. Coordinates are **0-based, half-open** (like Python
slices) and refer to the sequence as it is now, after earlier edits.

| Method | Does |
|---|---|
| `substitute(pos, alt)` | replace bases starting at `pos` (SNVs, MNVs, base editing) |
| `insert(pos, seq)` | insert before `pos` (knock-ins, tags) |
| `delete(start, end)` | remove `[start, end)` |
| `replace(start, end, seq)` | swap a span for a sequence of any length (allele replacement) |
| `invert(start, end)` | reverse-complement a span in place |
| `translocate(src, s, e, dest, pos)` | move (cut & paste) a region between or within chromosomes |
| `mask_region(chrom, s, e)` | soft- (lowercase) or hard- (N) mask a region |

Every method accepts the edit labels `method`, `reason`, `author` and `tags`, and returns the
edit's id. `expect=` makes the edit refuse to run unless the bases there are what you think:

```python
chr7 = gf["chr7"]
tyr = gf.locate("Tyr")                         # current coordinates, strand, status
chr7.substitute(tyr["start"] + 1236, "T", expect="G",
                method="base editor", reason="albino allele", tags=["line3"])
gf.knockout("Mc1r", method="CRISPR-Cas9")      # delete a whole gene
gf.undo()                                      # take back the last edit
```

### Copying genes and regions between chromosomes

```python
gf.copy_gene("Tyr", "chr2", 100_000_000)                 # a gene, into another chromosome
gf.copy_gene("Tyr", "chr2", 5_000, orientation="flip")   # reverse-complemented
gf.copy_region("chr1", 0, len(gf["chr1"]) // 2, "chr2", 0)   # half a chromosome
gf.copy_region("chr3", 1_000, 5_000, "chr3", 5_000)      # tandem duplication
```

Copies are logged as `insert` edits whose `source` column says where the bases came from
(`chr1:0-97500000(+)`). The new chromosome shares the source's memory, so the copy takes
microseconds whatever its length. Edits to either chromosome afterwards don't affect the other.

Edits go into a piece table written in Rust, so each costs microseconds however long the
chromosome is.

### Moving, masking, finding sites and applying variants

```python
# move (cut and paste) a region to another chromosome, or within one
gf.translocate("chr1", 1_000_000, 1_050_000, "chr2", 0)

# mask a region: soft = lowercase (repeat-masker style), hard = N
gf.mask_region("chr1", 500, 2_000, style="soft")

# find every occurrence of a motif (restriction sites, CRISPR targets, PAM)
gf.find_sites("chr1", "GAATTC", both_strands=True)        # EcoRI
gf.find_sites("chr1", "NGG", both_strands=True)           # SpCas9 PAM
gf.find_sites("chr1", "GAATTC", max_mismatches=1)         # allow one mismatch

# apply variants from a VCF (reference coordinates); the inverse of to_vcf
gf.apply_vcf("variants.vcf")
```

`find_sites` returns a DataFrame (`chrom`, `start`, `end`, `strand`, `matched`). `translocate` is
recorded as an insert plus a delete, so `undo(2)` reverses it. `apply_vcf` applies each chromosome's
variants from the 3' end back, so every `POS` lands correctly, and round-trips with `to_vcf`.
For many edits at once, pass a table to `gf.apply_edits(df)` (columns `chrom`, `op`, `start`,
`end`, `alt`, plus optional labels).

## Looking at the result

```python
gf.chromosomes          # one row per chromosome: labels, length, edit count
gf.edits                # the edit log
gf.features             # annotations in current coordinates, with status intact/edited/deleted
gf.gene_sequence("Tyr") # strand-aware sequence of one gene
gf.feature_sequences("CDS").with_columns(protein=pl.col("sequence").seq.translate())
fs.stats(gf.to_polars())                       # any ferroseq tool works on gf.to_polars()
chr7.fetch(1000, 1100)                         # current bases
chr7.reference(1000, 1100)                     # unedited reference bases
```

## Saving and sharing

```python
gf.write("mouse_line3.gframe")
gf = fs.read_geneframe("mouse_line3.gframe")   # lazy again; labels, features and edits come back
```

A `.gframe` is a directory of standard files that other tools can read without ferroseq:

| File | Contents |
|---|---|
| `manifest.json` | format version, GeneFrame labels, every chromosome's labels, lengths and MD5s |
| `sequences.fa` (+ `.fai`) | current sequences; `samtools faidx` works on it |
| `features.parquet` | annotations in reference coordinates |
| `edits.parquet` | the full edit log |

The edit log records the bases each edit removed, so the original reference can always be
recovered: `gf.verify()` rewinds every edited chromosome and checks it against the reference MD5.
`manifest.json` follows the JSON Schema in `ferroseq/geneframe/geneframe.schema.json`.

Export to the usual formats:

```python
gf.to_fasta("line3.fa.gz")      # edited genome
gf.to_vcf("line3_edits.vcf")    # edits against the reference, 1-based, VCF 4.3
gf.to_gff("line3.gff3")         # annotations in edited coordinates, with status
```

An edit made on top of an earlier edit (say, a substitution inside an inserted sequence) has no
position in the reference, so it is left out of the VCF with a warning. It stays in the edit log.

## The label structure

### GeneFrame labels (`gf.labels`)

| Field | Required | Meaning |
|---|---|---|
| `name` | yes | short identifier (defaults to the FASTA file name) |
| `species` | yes | scientific name, e.g. `Mus musculus` |
| `common_name` | | e.g. `house mouse` |
| `taxon_id` | | NCBI Taxonomy ID (mouse 10090, human 9606, zebrafish 7955) |
| `strain` | | strain, breed, line or cultivar |
| `sample_id` | | the individual or specimen |
| `sex` | | `female`, `male`, `hermaphrodite`, `mixed`, `unknown` (default), `not applicable` |
| `ploidy` | | default 2 |
| `assembly` | | reference assembly name, e.g. `GRCm39` |
| `assembly_accession` | | NCBI accession, `GCA_`/`GCF_` + 9 digits + version |
| `reference_source` | | URL or path of the reference |
| `description` | | free text |
| `created_by` | | person or group; the default author of edits |
| `created` | | timestamp, set automatically |
| `tags` | | list of strings |
| `extra` | | any other JSON-compatible fields |

### Chromosome labels (`gf["chrX"].labels`)

| Field | Meaning |
|---|---|
| `name` | name in this GeneFrame (FASTA id) |
| `role` | `autosome`, `sex`, `mitochondrial`, `plastid`, `unlocalized`, `unplaced`, `plasmid`, `other`; guessed from the name |
| `topology` | `linear` or `circular` (organelles default to circular) |
| `copy_number` | copies per cell in this individual (e.g. chrX in a male: 1) |
| `haplotype` | for phased genomes: which homologue (1, 2, …) |
| `reference_name` | the matching sequence in the reference (used as VCF CHROM) |
| `accession` | e.g. RefSeq `NC_000067.7` |
| `aliases` | other names (`1`, `NC_000067.7`…) used to match GFF/VCF files |
| `description`, `tags`, `extra` | as above |

To model two homologous copies separately, add a second haplotype:

```python
gf["chr7"].labels.haplotype = 1
gf.duplicate_chromosome("chr7", "chr7_hap2", haplotype=2)   # shares the reference's memory
gf["chr7_hap2"].substitute(1000, "A")                       # heterozygous edit
```

### Feature labels (`gf.features`)

`chrom`, `start`, `end`, `strand`, `type`, `id`, `name`, `biotype`, `parent`, `phase`, `source`,
`status` (`intact`, `edited`, `deleted`), `ref_start`, `ref_end`.

### Edit labels (`gf.edits`)

`edit_id`, `chrom`, `op`, `start`, `end`, `ref` (bases removed), `alt` (bases inserted),
`length_change`, `ref_chrom`, `ref_start`, `ref_end`, `ref_anchor`, `features` (features the edit
touched), `method`, `reason`, `author`, `timestamp`, `tags`, `source` (for copies: where the bases
came from).

Labels are ordinary attributes: change them directly, then `gf.validate()` checks them all (saving
validates too).
