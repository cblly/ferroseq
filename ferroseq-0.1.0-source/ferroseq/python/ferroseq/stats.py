"""Summary statistics compatible with ``seqkit stats -a``."""

from __future__ import annotations

import math
import os
from typing import Union

import polars as pl

from ferroseq.io import Source, _open, read_fastx, scan_fastx

STATS_SCHEMA = {
    "file": pl.String,
    "format": pl.String,
    "type": pl.String,
    "num_seqs": pl.Int64,
    "sum_len": pl.Int64,
    "min_len": pl.Int64,
    "avg_len": pl.Float64,
    "max_len": pl.Int64,
    "q1": pl.Float64,
    "q2": pl.Float64,
    "q3": pl.Float64,
    "sum_gap": pl.Int64,
    "n50": pl.Int64,
    "n50_num": pl.Int64,
    "q20_pct": pl.Float64,
    "q30_pct": pl.Float64,
    "avg_qual": pl.Float64,
    "gc_pct": pl.Float64,
    "sum_n": pl.Int64,
}

# seqkit column names, for `ferroseq stats --seqkit-names` and for users comparing outputs
SEQKIT_NAMES = dict(
    zip(
        STATS_SCHEMA,
        ["file", "format", "type", "num_seqs", "sum_len", "min_len", "avg_len", "max_len", "Q1", "Q2", "Q3",
         "sum_gap", "N50", "N50_num", "Q20(%)", "Q30(%)", "AvgQual", "GC(%)", "sum_n"],
    )
)

_DNA = set("ACGTRYSWKMBDHVN")
_RNA = set("ACGURYSWKMBDHVN")


def _value_at(hist: list[tuple[int, int]], even: bool, i_left: int, i_right: int) -> float:
    """seqkit/bio LengthStats.getValue: element(s) at 0-based rank(s) in the sorted multiset."""
    acc = 0
    pending = None
    for length, count in hist:
        acc += count
        if pending is not None:
            return (length + pending) / 2
        if acc >= i_left + 1:
            if not even:
                return float(length)
            if acc >= i_right + 1:
                return float(length)
            pending = length
    return 0.0


def _quartiles(hist: list[tuple[int, int]], count: int) -> tuple[float, float, float]:
    if count == 0:
        return 0.0, 0.0, 0.0
    if len(hist) == 1:
        v = float(hist[0][0])
        return v, v, v

    def med(n: int, offset: int) -> float:
        if n % 2 == 0:
            return _value_at(hist, True, n // 2 - 1 + offset, n // 2 + offset)
        return _value_at(hist, False, n // 2 + offset, 0)

    q2 = med(count, 0)
    if count % 2 == 0:
        n, off = count // 2, count // 2
    else:
        n, off = (count + 1) // 2, count // 2
    return med(n, 0), q2, med(n, off)


def _n50(hist: list[tuple[int, int]], total: int) -> tuple[int, int]:
    if total == 0:
        return 0, 0
    if len(hist) == 1:
        length = hist[0][0]
        return length, math.ceil((total / 2) / length)
    half, acc, seqs = total / 2, 0, 0
    for length, count in reversed(hist):
        if acc + length * count >= half:
            return length, seqs + math.ceil((half - acc) / length)
        acc += length * count
        seqs += count
    return 0, 0


def _guess_type(sample: pl.Series, gap_letters: str) -> str:
    chars = set("".join(sample.drop_nulls().to_list()).upper()) - set(gap_letters.upper())
    if chars <= _DNA:
        return "DNA"
    if chars <= _RNA:
        return "RNA"
    return "Protein"


def _one(source, label: str, gap_letters: str, offset: int, seq_col: str, qual_col: str) -> dict:
    if isinstance(source, (pl.DataFrame, pl.LazyFrame)):
        lf = source.lazy()
        names = lf.collect_schema().names()
        fastq = qual_col in names
    else:
        # Files and bytes: one Rust pass straight from the parser into a per-length histogram.
        sample = read_fastx(source, columns=["sequence"], n_rows=1000)["sequence"]
        seq_type = _guess_type(sample, gap_letters) if sample.len() else ""
        nucleotide = seq_type in ("DNA", "RNA")
        reader = _open(source)
        fastq = reader.format == "fastq"
        hist_df = reader.length_histogram(gap_letters, "GCgc" if nucleotide else "", "Nn" if nucleotide else "Xx", offset)
        return _summarise(hist_df, label, "FASTQ" if fastq else "FASTA", seq_type, fastq)
    fmt_name = "FASTQ" if fastq else "FASTA"

    sample = lf.select(seq_col).head(1000).collect()[seq_col]
    seq_type = _guess_type(sample, gap_letters) if sample.len() else ""
    nucleotide = seq_type in ("DNA", "RNA")

    s = pl.col(seq_col)
    per_read = [
        s.str.len_bytes().alias("len"),
        s.seq.count_bases(gap_letters).alias("gap"),
        (s.seq.count_bases("GCgc") if nucleotide else pl.lit(0, pl.UInt32)).alias("gc"),
        s.seq.count_bases("Nn" if nucleotide else "Xx").alias("n"),
    ]
    if fastq:
        q = pl.col(qual_col)
        per_read += [
            q.seq.count_quality_at_least(20, offset).alias("q20"),
            q.seq.count_quality_at_least(30, offset).alias("q30"),
            q.seq.expected_errors(offset).alias("err"),
        ]
    sums = [pl.col(c).sum() for c in ("gap", "gc", "n") + (("q20", "q30", "err") if fastq else ())]
    # One streaming pass; the result is a small length histogram, whatever the frame size.
    hist_df = (
        lf.select(per_read).group_by("len").agg(pl.len().alias("count"), *sums).sort("len").collect(engine="streaming")
    )
    return _summarise(hist_df, label, fmt_name, seq_type, fastq)


def _summarise(hist_df: pl.DataFrame, label: str, fmt_name: str, seq_type: str, fastq: bool) -> dict:
    hist = list(zip(hist_df["len"].to_list(), hist_df["count"].to_list()))
    num = int(hist_df["count"].sum()) if hist_df.height else 0
    total = sum(length * count for length, count in hist)
    row = dict.fromkeys(STATS_SCHEMA, 0)
    row.update(file=label, format=fmt_name, type=seq_type)
    row.update({k: 0.0 for k in ("avg_len", "q1", "q2", "q3", "q20_pct", "q30_pct", "avg_qual", "gc_pct")})
    if num == 0:
        return row
    q1, q2, q3 = _quartiles(hist, num)
    n50, n50_num = _n50(hist, total)
    col_sum = lambda c: int(hist_df[c].sum())  # noqa: E731
    row.update(
        num_seqs=num,
        sum_len=total,
        min_len=hist[0][0],
        avg_len=round(total / num, 1),
        max_len=hist[-1][0],
        q1=q1,
        q2=q2,
        q3=q3,
        sum_gap=col_sum("gap"),
        n50=n50,
        n50_num=n50_num,
        gc_pct=round(col_sum("gc") / total * 100, 2) if total else 0.0,
        sum_n=col_sum("n"),
    )
    if fastq and total:
        err = float(hist_df["err"].sum())
        row.update(
            q20_pct=round(col_sum("q20") / total * 100, 2),
            q30_pct=round(col_sum("q30") / total * 100, 2),
            avg_qual=round(-10 * math.log10(err / total), 2) if err > 0 else 0.0,
        )
    return row


def stats(
    *sources: Union[Source, pl.DataFrame, pl.LazyFrame],
    gap_letters: str = "- .",
    offset: int = 33,
    basename: bool = False,
    seq_col: str = "sequence",
    qual_col: str = "quality",
) -> pl.DataFrame:
    """One summary row per input, matching ``seqkit stats -a`` (same definitions, snake_case names).

    Inputs can be paths (FASTA/FASTQ, gzip ok, streamed in constant memory), ``"-"`` for stdin,
    bytes, or Polars DataFrames/LazyFrames with ``seq_col`` (and ``qual_col`` for FASTQ stats).

    Columns: num_seqs, sum_len, min/avg/max_len, length quartiles q1-q3, sum_gap (``gap_letters``),
    n50 and n50_num (L50), q20_pct/q30_pct (bases with Q >= 20/30), avg_qual (Phred of the mean
    error probability), gc_pct ((G+C)/sum_len), sum_n (N/n; X/x for protein).
    """
    if not sources:
        raise ValueError("give at least one file, '-' or a DataFrame")
    rows = []
    for i, src in enumerate(sources):
        if isinstance(src, (pl.DataFrame, pl.LazyFrame)):
            label = f"<frame {i}>"
        elif isinstance(src, (bytes, bytearray, memoryview)) or hasattr(src, "read"):
            label = "<bytes>"
            src = bytes(src.read() if hasattr(src, "read") else src)
        else:
            label = os.fspath(src)
            if label == "-":
                import sys

                src = sys.stdin.buffer.read()  # stdin can only be read once; stats needs two passes
            elif basename:
                label = os.path.basename(label)
        rows.append(_one(src, label, gap_letters, offset, seq_col, qual_col))
    return pl.DataFrame(rows, schema=STATS_SCHEMA)
