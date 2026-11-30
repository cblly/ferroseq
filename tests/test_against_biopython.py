"""Cross-check the Rust kernels against Biopython and plain-Python reference implementations."""

import math
import warnings

import polars as pl
import pytest
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction

import ferroseq  # noqa: F401
from conftest import IUPAC_DNA, random_seqs

col = pl.col("s")


def run(seqs, expr):
    return pl.DataFrame({"s": seqs}, schema={"s": pl.String}).select(expr).to_series().to_list()


def test_supported_tables_is_list_of_ints():
    assert ferroseq.SUPPORTED_TABLES == [1, 2, 3, 4, 5, 6, 11]


def test_gc_content_matches_biopython(rng):
    seqs = random_seqs(rng, 2000, IUPAC_DNA + "-", lower_frac=0.3)
    got = run(seqs, col.seq.gc_content())
    for s, g in zip(seqs, got):
        has_countable = any(c in "GCSATWU" for c in s.upper())
        if not has_countable:
            assert g is None
        else:
            assert g == pytest.approx(gc_fraction(s, ambiguous="remove"))


def test_reverse_complement_matches_biopython(rng):
    seqs = random_seqs(rng, 2000, IUPAC_DNA + IUPAC_DNA.lower() + "-")
    got = run(seqs, col.seq.reverse_complement())
    assert got == [str(Seq(s).reverse_complement()) for s in seqs]


def test_complement_and_rna(rng):
    seqs = random_seqs(rng, 500, "ACGU")
    assert run(seqs, col.seq.reverse_complement(rna=True)) == [str(Seq(s).reverse_complement_rna()) for s in seqs]
    dna = random_seqs(rng, 500, "ACGTacgt")
    assert run(dna, col.seq.complement()) == [str(Seq(s).complement()) for s in dna]
    assert run(dna, col.seq.transcribe()) == [str(Seq(s).transcribe()) for s in dna]
    rna = run(dna, col.seq.transcribe())
    assert run(rna, col.seq.back_transcribe()) == dna


@pytest.mark.parametrize("table", [1, 2, 3, 4, 5, 6, 11])
def test_every_codon_every_table(table):
    codons = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
    got = run(codons, col.seq.translate(table=table))
    assert got == [str(Seq(c).translate(table=table)) for c in codons]


def test_translate_random_and_to_stop(rng):
    seqs = random_seqs(rng, 1000, "ACGT", 0, 300)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # Biopython warns about partial codons
        exp = [str(Seq(s[: len(s) // 3 * 3]).translate()) for s in seqs]
        exp_stop = [str(Seq(s[: len(s) // 3 * 3]).translate(to_stop=True)) for s in seqs]
    assert run(seqs, col.seq.translate()) == exp
    assert run(seqs, col.seq.translate(to_stop=True)) == exp_stop


def test_translate_every_iupac_codon():
    """All 15^3 IUPAC codons must translate exactly as Biopython does (B/Z/J/X resolution)."""
    import itertools

    codons = ["".join(c) for c in itertools.product(IUPAC_DNA, repeat=3)]
    got = run(codons, col.seq.translate())
    assert got == [str(Seq(c).translate()) for c in codons]


IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def ref_positions(seq, motif, both):
    pats = [motif.upper()]
    rc = motif.upper().translate(COMP)[::-1]
    if both and rc != pats[0]:
        pats.append(rc)
    hits = []
    for i in range(len(seq) - len(motif) + 1):
        win = seq[i : i + len(motif)].upper()
        for p in pats:
            if all(c in IUPAC and set(IUPAC[c]) <= set(IUPAC[m]) for c, m in zip(win, p)):
                hits.append(i)
                break
    return hits


@pytest.mark.parametrize("motif", ["GAATTC", "RGATCY", "AC", "N", "TTN", "GGWCC"])
@pytest.mark.parametrize("both", [False, True])
def test_motifs_against_reference(rng, motif, both):
    seqs = random_seqs(rng, 400, "ACGTN" + "acgt", 0, 80)
    exp = [ref_positions(s, motif, both) for s in seqs]
    assert run(seqs, col.seq.motif_positions(motif, both_strands=both)) == exp
    assert run(seqs, col.seq.count_motif(motif, both_strands=both)) == [len(e) for e in exp]
    assert run(seqs, col.seq.contains_motif(motif, both_strands=both)) == [bool(e) for e in exp]
    assert run(seqs, col.seq.find_motif(motif, both_strands=both)) == [e[0] if e else None for e in exp]


@pytest.mark.parametrize("k", [1, 3, 7])
def test_kmers(rng, k):
    seqs = random_seqs(rng, 300, "ACGTacgt", 0, 40)
    assert run(seqs, col.seq.kmers(k)) == [[s[i : i + k] for i in range(len(s) - k + 1)] for s in seqs]

    def canon(x):
        x = x.upper()
        rc = str(Seq(x).reverse_complement())
        return min(x, rc)

    assert run(seqs, col.seq.kmers(k, canonical=True)) == [
        [canon(s[i : i + k]) for i in range(len(s) - k + 1)] for s in seqs
    ]


def lev(a, b):
    a, b = a.upper(), b.upper()
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def test_distances(rng):
    a = random_seqs(rng, 500, "ACGTacgt", 0, 25)
    b = random_seqs(rng, 500, "ACGT", 0, 25)
    df = pl.DataFrame({"a": a, "b": b})
    ham = df.select(pl.col("a").seq.hamming(pl.col("b"))).to_series().to_list()
    assert ham == [sum(x != y for x, y in zip(p.upper(), q.upper())) if len(p) == len(q) else None for p, q in zip(a, b)]
    lv = df.select(pl.col("a").seq.levenshtein(pl.col("b"))).to_series().to_list()
    assert lv == [lev(p, q) for p, q in zip(a, b)]
    # literal broadcast
    assert df.select(pl.col("a").seq.levenshtein("ACGT")).to_series().to_list() == [lev(p, "ACGT") for p in a]


def test_quality(rng):
    quals = ["".join(chr(33 + rng.randint(0, 41)) for _ in range(rng.randint(1, 50))) for _ in range(500)]
    qs = [[ord(c) - 33 for c in q] for q in quals]
    mean = run(quals, col.seq.mean_phred())
    ee = run(quals, col.seq.expected_errors())
    mep = run(quals, col.seq.mean_error_phred())
    for q, m, e, p in zip(qs, mean, ee, mep):
        assert m == pytest.approx(sum(q) / len(q))
        exp_e = sum(10 ** (-x / 10) for x in q)
        assert e == pytest.approx(exp_e)
        assert p == pytest.approx(-10 * math.log10(exp_e / len(q)))
    assert run([""], col.seq.mean_phred()) == [None]


def test_validity_and_entropy():
    seqs = ["ACGT", "ACGN", "ACGU", "AC-G", "", "MKV*"]
    assert run(seqs, col.seq.is_valid("dna")) == [True, False, False, False, True, False]
    assert run(seqs, col.seq.is_valid("dna", iupac=True)) == [True, True, False, False, True, False]
    assert run(seqs, col.seq.is_valid("dna", allow_gaps=True)) == [True, False, False, True, True, False]
    assert run(seqs, col.seq.is_valid("protein"))[-1] is True
    assert run(["AAAA", "ACGT", ""], col.seq.entropy()) == [0.0, 2.0, None]
    with pytest.raises(Exception, match="unknown alphabet"):
        run(["A"], col.seq.is_valid("xyz"))
