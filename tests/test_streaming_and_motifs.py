"""scan_fastx pushdown, batching, readers/writers QOL, mismatch motifs, counting kernels."""

import gzip
import os
import random
import shutil
import subprocess
import sys
from collections import Counter

import polars as pl
import pytest

import ferroseq as fs
from conftest import random_seqs
from test_against_biopython import ref_positions as ref_exact

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
SEQKIT = os.environ.get("SEQKIT") or shutil.which("seqkit")


def ref_positions(seq, motif, both, k):
    pats = [motif.upper()]
    rc = motif.upper().translate(COMP)[::-1]
    if both and rc != pats[0]:
        pats.append(rc)
    hits = []
    for i in range(len(seq) - len(motif) + 1):
        win = seq[i : i + len(motif)].upper()
        for p in pats:
            miss = sum(not (c in IUPAC and set(IUPAC[c]) <= set(IUPAC[m])) for c, m in zip(win, p))
            if miss <= k:
                hits.append(i)
                break
    return hits


@pytest.fixture
def fq(tmp_path):
    rng = random.Random(3)
    seqs = random_seqs(rng, 2500, "ACGTN", 1, 120)
    quals = ["".join(chr(33 + rng.randint(2, 41)) for _ in s) for s in seqs]
    df = pl.DataFrame({"id": [f"r{i}" for i in range(len(seqs))], "description": [f"d{i}" if i % 3 else None for i in range(len(seqs))], "sequence": seqs, "quality": quals})
    p = tmp_path / "reads.fq.gz"
    fs.write_fastq(df, p)
    return p, df


@pytest.mark.parametrize("motif", ["GAATTC", "RGATCY", "ACGTACGTAC", "NNA"])
@pytest.mark.parametrize("both", [False, True])
@pytest.mark.parametrize("k", [0, 1, 2])
def test_mismatch_motifs_against_reference(rng, motif, both, k):
    if k >= len(motif):
        return
    seqs = random_seqs(rng, 300, "ACGTNacgt", 0, 90)
    exp = [ref_positions(s, motif, both, k) for s in seqs]
    df = pl.DataFrame({"s": seqs})
    got = df.select(
        p=pl.col("s").seq.motif_positions(motif, both_strands=both, max_mismatches=k),
        c=pl.col("s").seq.count_motif(motif, both_strands=both, max_mismatches=k),
        f=pl.col("s").seq.find_motif(motif, both_strands=both, max_mismatches=k),
        h=pl.col("s").seq.contains_motif(motif, both_strands=both, max_mismatches=k),
    )
    assert got["p"].to_list() == exp
    assert got["c"].to_list() == [len(e) for e in exp]
    assert got["f"].to_list() == [e[0] if e else None for e in exp]
    assert got["h"].to_list() == [bool(e) for e in exp]
    if k == 0:  # same as the exact reference used by the original suite
        assert exp == [ref_exact(s, motif, both) for s in seqs]


def test_mismatch_validation():
    with pytest.raises(Exception, match="smaller than the motif length"):
        pl.select(pl.lit("ACGT").seq.count_motif("AC", max_mismatches=2))


@pytest.mark.skipif(SEQKIT is None, reason="seqkit not installed")
def test_grep_mismatches_agree_with_seqkit(tmp_path):
    rng = random.Random(11)
    seqs = random_seqs(rng, 400, "ACGT", 5, 60)
    p = tmp_path / "g.fa"
    fs.write_fasta(pl.DataFrame({"id": [f"s{i}" for i in range(len(seqs))], "sequence": seqs}), p, line_width=None)
    for k in (0, 1, 2):
        sk = subprocess.run([SEQKIT, "grep", "-s", "-p", "GATTACA", "-m", str(k), str(p)], capture_output=True, text=True, check=True)
        sk_ids = [line[1:].split()[0] for line in sk.stdout.splitlines() if line.startswith(">")]
        ours = fs.read_fasta(p).filter(pl.col("sequence").seq.contains_motif("GATTACA", both_strands=True, max_mismatches=k))
        assert ours["id"].to_list() == sk_ids, k


def test_counting_kernels(rng):
    seqs = random_seqs(rng, 500, "ACGTNacgtn-. ", 0, 60)
    quals = ["".join(chr(33 + rng.randint(0, 41)) for _ in range(len(s))) for s in seqs]
    df = pl.DataFrame({"s": seqs, "q": quals})
    out = df.select(
        gc=pl.col("s").seq.count_bases("GCgc"),
        gap=pl.col("s").seq.count_bases("- ."),
        q20=pl.col("q").seq.count_quality_at_least(20),
    )
    assert out["gc"].to_list() == [sum(c in "GCgc" for c in s) for s in seqs]
    assert out["gap"].to_list() == [sum(c in "- ." for c in s) for s in seqs]
    assert out["q20"].to_list() == [sum(ord(c) - 33 >= 20 for c in q) for q in quals]
    with pytest.raises(ValueError):
        pl.col("s").seq.count_bases("")


def test_scan_matches_read_and_pushes_down(fq):
    p, df = fq
    full = fs.scan_fastq(p).collect()
    assert full.equals(df)
    assert fs.scan_fastx(p, batch_size=97).collect(engine="streaming").equals(df)
    # projection: only the requested column comes back
    assert fs.scan_fastq(p).select("id").collect()["id"].equals(df["id"])
    # limit pushdown + predicate + expressions
    assert fs.scan_fastq(p).head(10).collect().equals(df.head(10))
    lazy = (
        fs.scan_fastq(p)
        .filter(pl.col("sequence").seq.contains_motif("ACG"))
        .select("id", gc=pl.col("sequence").seq.gc_content())
        .collect(engine="streaming")
    )
    eager = df.filter(pl.col("sequence").seq.contains_motif("ACG")).select("id", gc=pl.col("sequence").seq.gc_content())
    assert lazy.equals(eager)
    assert fs.scan_fastq(p).select(pl.len()).collect().item() == df.height


def test_scan_once_only_sources(fq):
    p, df = fq
    lf = fs.scan_fastx(p.read_bytes())
    assert lf.collect().equals(df)
    with pytest.raises(Exception, match="only be scanned once"):
        lf.collect()


def test_readers_columns_nrows_and_batches(fq):
    p, df = fq
    assert fs.read_fastq(p, n_rows=5).equals(df.head(5))
    assert fs.read_fastx(p, columns=["sequence", "id"]).equals(df.select("id", "sequence"))
    assert fs.read_fastx(p, n_rows=0).height == 0
    assert pl.concat(list(fs.iter_batches(p, 333))).equals(df)
    assert [b.height for b in fs.iter_batches(p, 1000)] == [1000, 1000, 500]
    with pytest.raises(ValueError, match="unknown column"):
        fs.read_fastx(p, columns=["nope"])


def test_writers_lazy_and_description(tmp_path, fq):
    p, df = fq
    out = tmp_path / "x.fa"
    n = fs.write_fasta(fs.scan_fastq(p).filter(pl.col("sequence").str.len_bytes() > 50), out)
    back = fs.read_fasta(out)
    exp = df.filter(pl.col("sequence").str.len_bytes() > 50)
    assert n == exp.height and back["sequence"].equals(exp["sequence"])
    assert back["description"].equals(exp["description"])  # description written automatically


def test_stdin_and_stdout_roundtrip(fq):
    p, df = fq
    code = "import ferroseq as fs, sys; df = fs.read_fastq('-'); fs.write_fastq(df, '-')"
    raw = gzip.decompress(p.read_bytes())
    res = subprocess.run([sys.executable, "-c", code], input=raw, capture_output=True, check=True)
    assert fs.read_fastq(res.stdout).equals(df)


def test_kmer_counts_and_filters(fq):
    p, df = fq
    k = fs.kmer_counts(df.head(200), 3).collect() if isinstance(df, pl.LazyFrame) else fs.kmer_counts(df.head(200), 3)
    exp = Counter(s[i : i + 3] for s in df.head(200)["sequence"] for i in range(len(s) - 2))
    assert dict(k.iter_rows()) == dict(exp)
    assert k["count"].is_sorted(descending=True)
    assert fs.kmer_counts(fs.scan_fastq(p), 3).collect().equals(fs.kmer_counts(df, 3))
    f = fs.filter_reads(df, min_length=20, max_length=80, min_gc=0.2, max_gc=0.8, min_mean_quality=15)
    ln = df["sequence"].str.len_bytes()
    assert f.height == df.filter(
        (ln >= 20) & (ln <= 80)
        & pl.col("sequence").seq.gc_content().is_between(0.2, 0.8)
        & (pl.col("quality").seq.mean_phred() >= 15)
    ).height


def test_show_versions(capsys):
    fs.show_versions()
    out = capsys.readouterr().out
    assert "ferroseq:" in out and "polars:" in out
