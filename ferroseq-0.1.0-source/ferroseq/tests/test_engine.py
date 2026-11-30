"""Engine behaviour: parallel path, nulls, lazy/streaming, pandas, errors, unicode."""

import pandas as pd
import polars as pl
import pytest

import ferroseq
from conftest import random_seqs

col = pl.col("s")


def test_parallel_path_preserves_order_and_nulls(rng):
    seqs = random_seqs(rng, 60_000, "ACGTN", 0, 50)  # above the 20k threshold -> multi-threaded
    seqs[123] = None
    seqs[59_999] = None
    big = pl.DataFrame({"s": seqs}, schema={"s": pl.String})
    exprs = [
        col.seq.gc_content().alias("gc"),
        col.seq.reverse_complement().alias("rc"),
        col.seq.kmers(5).alias("k"),
        col.seq.contains_motif("GAATTC").alias("m"),
    ]
    whole = big.select(exprs)
    # same computation in small (single-threaded) batches
    pieces = pl.concat([big.slice(i, 5000).select(exprs) for i in range(0, big.height, 5000)])
    assert whole.equals(pieces)
    assert whole["gc"][123] is None and whole["rc"][59_999] is None
    assert whole.height == 60_000


def test_lazy_streaming_and_group_by(rng):
    seqs = random_seqs(rng, 30_000, "ACGT", 10, 50)
    lf = pl.LazyFrame({"s": seqs, "g": [i % 3 for i in range(len(seqs))]})
    out = lf.group_by("g").agg(col.seq.gc_content().mean().alias("gc")).sort("g").collect(engine="streaming")
    ref = pl.DataFrame({"s": seqs, "g": [i % 3 for i in range(len(seqs))]}).with_columns(gc=col.seq.gc_content())
    exp = ref.group_by("g").agg(pl.col("gc").mean()).sort("g")
    assert out["gc"].to_list() == pytest.approx(exp["gc"].to_list())


def test_series_namespace():
    s = pl.Series("x", ["ATGGCC", None])
    assert s.seq.reverse_complement().to_list() == ["GGCCAT", None]
    assert s.seq.hamming(pl.Series(["ATGGCA", "A"])).to_list() == [1, None]
    assert "gc_content" in dir(s.seq)


def test_pandas_accessor():
    s = pd.Series(["ATGGCC", "GGNNAT", None], index=["a", "b", "c"], name="seq")
    rc = s.seq.reverse_complement()
    assert list(rc.index) == ["a", "b", "c"] and rc.name == "seq"
    assert rc.tolist()[:2] == ["GGCCAT", "ATNNCC"]
    assert s.seq.gc_content().tolist()[:2] == [pytest.approx(4 / 6), 0.5]
    assert s.seq.hamming(pd.Series(["ATGGCA", "GGNNAT", "A"], index=["a", "b", "c"])).tolist()[:2] == [1, 0]


def test_errors():
    with pytest.raises(Exception, match="table 99"):
        pl.select(pl.lit("ATG").seq.translate(table=99))
    with pytest.raises(Exception, match="invalid symbol"):
        pl.select(pl.lit("ATG").seq.count_motif("AZ"))
    with pytest.raises(ValueError):
        pl.col("s").seq.kmers(0)


def test_non_ascii_does_not_corrupt_utf8():
    out = pl.select(pl.lit("AÄCG").seq.reverse_complement()).item()
    assert out == "CGÄT"
    assert pl.select(pl.lit("AÄC").seq.kmers(2)).item() is None


def test_quality_trim_and_filter():
    df = pl.DataFrame({"sequence": ["ACGTACGTNN", "GGGG"], "quality": ["IIIIIIII##", "5555"]})
    t = ferroseq.quality_trim(df, 20)
    assert t["sequence"].to_list() == ["ACGTACGT", "GGGG"]
    assert t["quality"].to_list() == ["IIIIIIII", "5555"]
    f = ferroseq.filter_reads(df, max_expected_errors=0.5, min_length=5)
    assert f["sequence"].to_list() == []  # read 1 has two Q2 bases -> EE ~1.26
    assert ferroseq.filter_reads(t, max_expected_errors=0.5).height == 2
    assert ferroseq.quality_trim(df.lazy(), 20).collect().equals(t)


def test_pandas_accessor_is_lazy():
    import subprocess
    import sys

    code = (
        "import sys, ferroseq\n"
        "assert 'pandas' not in sys.modules, 'ferroseq imported pandas eagerly'\n"
        "import pandas as pd\n"
        "print(pd.Series(['ACGTNN']).seq.reverse_complement().tolist())\n"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout
    assert out.strip() == "['NNACGT']"
    # pandas imported first also works
    code2 = "import pandas as pd, ferroseq\nprint(pd.Series(['AC']).seq.gc_content().tolist())"
    assert subprocess.run([sys.executable, "-c", code2], capture_output=True, text=True, check=True).stdout.strip() == "[0.5]"
