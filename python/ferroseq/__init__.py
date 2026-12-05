"""ferroseq: fast, vectorised biological sequence analysis for Polars and pandas, powered by Rust.

Importing ferroseq registers a ``.seq`` namespace on Polars expressions and Series (and on
pandas Series when pandas is installed)::

    import polars as pl
    import ferroseq as fs

    reads = (
        fs.scan_fastq("reads.fastq.gz")              # lazy + streaming, any file size
        .with_columns(gc=pl.col("sequence").seq.gc_content(),
                      ee=pl.col("quality").seq.expected_errors())
        .filter(pl.col("ee") <= 1.0)
        .collect(engine="streaming")
    )
    fs.stats("reads.fastq.gz")                       # seqkit-stats-compatible summary
"""

from __future__ import annotations

from typing import TypeVar, Union

import polars as pl

from ferroseq import _expr  # noqa: F401  (registers the Polars namespaces)
from ferroseq._internal import SUPPORTED_TABLES, __version__
from ferroseq.io import (
    iter_batches,
    read_fasta,
    read_fastq,
    read_fastx,
    scan_fasta,
    scan_fastq,
    scan_fastx,
    write_fasta,
    write_fastq,
)
from ferroseq.stats import stats
from ferroseq.geneframe import ChromosomeLabels, GeneFrame, GeneFrameLabels, read_geneframe

from ferroseq._lazy_pandas import register_pandas_accessor_when_imported

register_pandas_accessor_when_imported()  # no pandas import cost unless you use pandas

FrameT = TypeVar("FrameT", pl.DataFrame, pl.LazyFrame)


def quality_trim(
    frame: FrameT,
    threshold: int = 20,
    *,
    offset: int = 33,
    seq_col: str = "sequence",
    qual_col: str = "quality",
) -> FrameT:
    """3' quality-trim reads (BWA/cutadapt algorithm), cutting sequence and quality together."""
    keep = pl.col(qual_col).seq.quality_trim_index(threshold, offset)
    return frame.with_columns(
        pl.col(seq_col).str.slice(0, keep),
        pl.col(qual_col).str.slice(0, keep),
    )


def filter_reads(
    frame: FrameT,
    *,
    max_expected_errors: Union[float, None] = None,
    min_length: Union[int, None] = None,
    max_length: Union[int, None] = None,
    max_n_fraction: Union[float, None] = None,
    min_gc: Union[float, None] = None,
    max_gc: Union[float, None] = None,
    min_mean_quality: Union[float, None] = None,
    offset: int = 33,
    seq_col: str = "sequence",
    qual_col: str = "quality",
) -> FrameT:
    """Common read filters in one lazy-friendly call (filters left as None are skipped).

    GC bounds are fractions (0-1); ``min_mean_quality`` uses the arithmetic mean Phred score.
    """
    seq, qual = pl.col(seq_col), pl.col(qual_col)
    length = seq.str.len_bytes()
    conds = []
    if max_expected_errors is not None:
        conds.append(qual.seq.expected_errors(offset) <= max_expected_errors)
    if min_mean_quality is not None:
        conds.append(qual.seq.mean_phred(offset) >= min_mean_quality)
    if min_length is not None:
        conds.append(length >= min_length)
    if max_length is not None:
        conds.append(length <= max_length)
    if max_n_fraction is not None:
        conds.append(seq.seq.count_bases("Nn") <= length * max_n_fraction)
    if min_gc is not None:
        conds.append(seq.seq.gc_content() >= min_gc)
    if max_gc is not None:
        conds.append(seq.seq.gc_content() <= max_gc)
    return frame.filter(*conds) if conds else frame


def kmer_counts(
    frame: FrameT,
    k: int,
    *,
    canonical: bool = False,
    seq_col: str = "sequence",
) -> FrameT:
    """k-mer frequency table (``kmer``, ``count``), most frequent first. Works lazily too."""
    return (
        frame.select(pl.col(seq_col).seq.kmers(k, canonical=canonical).alias("kmer"))
        .explode("kmer")
        .drop_nulls("kmer")
        .group_by("kmer")
        .agg(pl.len().alias("count"))
        .sort(["count", "kmer"], descending=[True, False])
    )


def show_versions() -> None:
    """Print versions and settings useful in bug reports."""
    import platform
    import sys
    from importlib.metadata import PackageNotFoundError, version

    def v(pkg: str) -> str:
        try:
            return version(pkg)
        except PackageNotFoundError:
            return "not installed"

    print(f"ferroseq:      {__version__}")
    print(f"python:        {sys.version.split()[0]} ({platform.python_implementation()})")
    print(f"platform:      {platform.platform()}")
    print(f"polars:        {pl.__version__} (threads: {pl.thread_pool_size()})")
    for pkg in ("pandas", "pyarrow", "biopython"):
        print(f"{pkg + ':':<15}{v(pkg)}")


__all__ = [
    "ChromosomeLabels",
    "GeneFrame",
    "GeneFrameLabels",
    "SUPPORTED_TABLES",
    "__version__",
    "filter_reads",
    "iter_batches",
    "kmer_counts",
    "quality_trim",
    "read_fasta",
    "read_fastq",
    "read_fastx",
    "read_geneframe",
    "scan_fasta",
    "scan_fastq",
    "scan_fastx",
    "show_versions",
    "stats",
    "write_fasta",
    "write_fastq",
]
