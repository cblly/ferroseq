import gzip

import polars as pl
import pytest
from Bio import SeqIO

import ferroseq as fs
from conftest import random_seqs


def test_fasta_roundtrip_matches_biopython(tmp_path, rng):
    seqs = random_seqs(rng, 300, "ACGTN", 1, 400)
    df = pl.DataFrame({"id": [f"seq{i}" for i in range(300)], "description": [f"len={len(s)}" if i % 2 else None for i, s in enumerate(seqs)], "sequence": seqs})
    p = tmp_path / "x.fa"
    assert fs.write_fasta(df, p, desc_col="description", line_width=60) == 300
    bio = list(SeqIO.parse(p, "fasta"))
    assert [r.id for r in bio] == df["id"].to_list()
    assert [str(r.seq) for r in bio] == seqs
    back = fs.read_fasta(p)
    assert back.equals(df)


def test_fastq_gzip_roundtrip(tmp_path, rng):
    seqs = random_seqs(rng, 200, "ACGT", 1, 150)
    quals = ["".join(chr(33 + rng.randint(2, 41)) for _ in s) for s in seqs]
    df = pl.DataFrame({"id": [f"r{i}" for i in range(200)], "description": [None] * 200, "sequence": seqs, "quality": quals}, schema={"id": pl.String, "description": pl.String, "sequence": pl.String, "quality": pl.String})
    p = tmp_path / "x.fq.gz"
    fs.write_fastq(df, p)
    with gzip.open(p, "rt") as fh:
        bio = list(SeqIO.parse(fh, "fastq"))
    assert [str(r.seq) for r in bio] == seqs
    assert [r.letter_annotations["phred_quality"] for r in bio] == [[ord(c) - 33 for c in q] for q in quals]
    assert fs.read_fastq(p).equals(df)
    assert fs.read_fastx(p.read_bytes()).equals(df)  # gzip bytes in memory
    with open(p, "rb") as fh:
        assert fs.read_fastx(fh).equals(df)


def test_pandas_frame_and_errors(tmp_path):
    import pandas as pd

    p = tmp_path / "y.fa"
    fs.write_fasta(pd.DataFrame({"id": ["a"], "sequence": ["ACGT"]}), p)
    assert fs.read_fasta(p)["sequence"].to_list() == ["ACGT"]
    with pytest.raises(ValueError, match="FASTA"):
        fs.read_fastq(p)
    with pytest.raises(OSError):
        fs.read_fastx(tmp_path / "missing.fa")
    with pytest.raises(ValueError, match="quality length"):
        fs.write_fastq(pl.DataFrame({"id": ["a"], "sequence": ["ACGT"], "quality": ["II"]}), tmp_path / "z.fq")


def test_empty_file(tmp_path):
    p = tmp_path / "empty.fa"
    p.write_bytes(b"")
    df = fs.read_fastx(p)
    assert df.height == 0 and df.columns == ["id", "description", "sequence"]
