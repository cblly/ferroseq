"""FASTA/FASTQ reading, streaming and writing. Parsing and formatting happen in Rust."""

from __future__ import annotations

import os
import sys
from collections.abc import Iterator, Sequence
from typing import IO, TYPE_CHECKING, Optional, Union

import polars as pl
from polars.io.plugins import register_io_source

from ferroseq._internal import FastxBatches, FastxWriter

if TYPE_CHECKING:
    import pandas as pd

Source = Union[str, "os.PathLike[str]", bytes, IO[bytes]]
Frame = Union[pl.DataFrame, pl.LazyFrame, "pd.DataFrame"]

FASTA_SCHEMA = {"id": pl.String, "description": pl.String, "sequence": pl.String}
FASTQ_SCHEMA = {**FASTA_SCHEMA, "quality": pl.String}
DEFAULT_BATCH_SIZE = 100_000
_FASTA_SUFFIXES = (".fa", ".fasta", ".fna", ".ffn", ".faa", ".frn", ".fas")


def _open(source: Source) -> FastxBatches:
    if isinstance(source, (bytes, bytearray, memoryview)):
        return FastxBatches.from_bytes(bytes(source))
    if hasattr(source, "read"):
        return FastxBatches.from_bytes(source.read())
    path = os.fspath(source)
    if path == "-":
        sys.stdout.flush()
        return FastxBatches.from_stdin()
    return FastxBatches.from_path(path)


def _schema(fmt: Optional[str]) -> dict:
    return dict(FASTQ_SCHEMA if fmt == "fastq" else FASTA_SCHEMA)


def _empty(columns: Optional[Sequence[str]], fmt: Optional[str]) -> pl.DataFrame:
    schema = _schema(fmt)
    cols = list(columns) if columns is not None else list(schema)
    return pl.DataFrame(schema={c: pl.String for c in cols})


def _check_columns(columns: Optional[Sequence[str]]) -> Optional[list[str]]:
    if columns is None:
        return None
    if isinstance(columns, str):
        columns = [columns]
    bad = [c for c in columns if c not in FASTQ_SCHEMA]
    if bad:
        raise ValueError(f"unknown column(s) {bad}; choose from {list(FASTQ_SCHEMA)}")
    return list(columns)


def read_fastx(
    source: Source,
    *,
    columns: Optional[Sequence[str]] = None,
    n_rows: Optional[int] = None,
) -> pl.DataFrame:
    """Read FASTA or FASTQ (plain or gzip, detected automatically) into a DataFrame.

    Parameters
    ----------
    source
        A path, ``"-"`` for standard input, raw bytes, or a binary file object.
    columns
        Subset of ``id``, ``description``, ``sequence``, ``quality`` to load (others are never built).
    n_rows
        Stop after this many records.

    Columns: ``id``, ``description`` (null if absent), ``sequence`` and, for FASTQ, ``quality``.
    For a file larger than memory use :func:`scan_fastx` instead.
    """
    columns = _check_columns(columns)
    reader = _open(source)
    if reader.format is None:
        return _empty(columns, None)
    df = reader.next_batch(n_rows if n_rows is not None else 2**62, columns) if n_rows != 0 else None
    return df if df is not None else _empty(columns, reader.format)


def read_fasta(source: Source, **kwargs) -> pl.DataFrame:
    """Read a FASTA file. See :func:`read_fastx` for arguments."""
    df = read_fastx(source, **kwargs)
    if "quality" in df.columns and df["quality"].null_count() < df.height:
        raise ValueError("input looks like FASTQ (has quality lines); use read_fastq or read_fastx")
    return df


def read_fastq(source: Source, **kwargs) -> pl.DataFrame:
    """Read a FASTQ file. See :func:`read_fastx` for arguments."""
    df = read_fastx(source, **kwargs)
    wants_quality = kwargs.get("columns") is None or "quality" in _check_columns(kwargs.get("columns"))
    if wants_quality and "quality" not in df.columns:
        if df.height:
            raise ValueError("input looks like FASTA (no quality lines); use read_fasta or read_fastx")
        df = df.with_columns(quality=pl.lit(None, dtype=pl.String))
    return df


def iter_batches(
    source: Source,
    batch_size: int = DEFAULT_BATCH_SIZE,
    *,
    columns: Optional[Sequence[str]] = None,
) -> Iterator[pl.DataFrame]:
    """Yield DataFrames of at most ``batch_size`` records; memory stays bounded for any file size."""
    columns = _check_columns(columns)
    reader = _open(source)
    while (df := reader.next_batch(batch_size, columns)) is not None:
        yield df


def scan_fastx(source: Source, *, batch_size: int = DEFAULT_BATCH_SIZE) -> pl.LazyFrame:
    """Lazily scan FASTA/FASTQ as a Polars LazyFrame (streaming, projection and limit pushdown).

    Nothing is read until ``collect()``; with ``collect(engine="streaming")`` files larger than
    memory work. Only the columns a query uses are materialised, and ``head(n)`` stops reading early.
    A path can be scanned many times; stdin, bytes and file objects only once.
    """
    probe: Optional[FastxBatches] = _open(source)
    fmt = probe.format
    schema = _schema(fmt)
    reusable = not (
        isinstance(source, (bytes, bytearray, memoryview)) or hasattr(source, "read") or os.fspath(source) == "-"
    )

    def generate(with_columns, predicate, n_rows, batch_size_hint) -> Iterator[pl.DataFrame]:
        nonlocal probe
        if probe is not None:
            reader, probe = probe, None
        elif reusable:
            reader = _open(source)
        else:
            raise RuntimeError("this source (stdin, bytes or file object) can only be scanned once")
        cols = list(with_columns) if with_columns is not None else list(schema)
        need = list(dict.fromkeys(cols + (predicate.meta.root_names() if predicate is not None else [])))
        read_cols = [c for c in need if c in schema]
        remaining = n_rows
        size = batch_size_hint or batch_size
        while remaining is None or remaining > 0:
            n = size if remaining is None else min(size, remaining)
            df = reader.next_batch(n, read_cols) if read_cols else _count_only(reader, n)
            if df is None:
                break
            if remaining is not None:
                remaining -= df.height
            if predicate is not None:
                df = df.filter(predicate)
            yield df.select(cols)

    return register_io_source(
        io_source=generate,
        schema=schema,
        explain_name="ferroseq.scan_fastx",
        explain_detail=str(source) if reusable else type(source).__name__,
    )


def _count_only(reader: FastxBatches, n: int) -> Optional[pl.DataFrame]:
    # e.g. `scan_fastx(path).select(pl.len())`: read the cheapest column, then drop it.
    df = reader.next_batch(n, ["id"])
    return None if df is None else df.select([])


def scan_fasta(source: Source, **kwargs) -> pl.LazyFrame:
    """Lazily scan a FASTA file. See :func:`scan_fastx`."""
    return scan_fastx(source, **kwargs)


def scan_fastq(source: Source, **kwargs) -> pl.LazyFrame:
    """Lazily scan a FASTQ file. See :func:`scan_fastx`."""
    lf = scan_fastx(source, **kwargs)
    if "quality" not in lf.collect_schema():
        raise ValueError("input looks like FASTA (no quality lines); use scan_fasta or scan_fastx")
    return lf


def _gzip(path, gzip: Optional[bool]) -> bool:
    return str(os.fspath(path)).endswith(".gz") if gzip is None else gzip


def _frames(df: Frame) -> Iterator[pl.DataFrame]:
    if isinstance(df, pl.DataFrame):
        yield df
    elif isinstance(df, pl.LazyFrame):
        yield df.collect(engine="streaming")
    else:  # pandas
        yield pl.from_pandas(df)


def _write(df: Frame, path, fastq: bool, line_width, gzip, id_col, seq_col, qual_col, desc_col) -> int:
    path = os.fspath(path)
    if path == "-":
        sys.stdout.flush()
    with FastxWriter(path, fastq, line_width, _gzip(path, gzip)) as w:
        for part in _frames(df):
            if desc_col is None and "description" in part.columns:
                desc_col = "description"
            w.write(part, id_col, seq_col, qual_col, desc_col)
        return w.written


def write_fasta(
    df: Frame,
    path: Union[str, "os.PathLike[str]"],
    *,
    id_col: str = "id",
    seq_col: str = "sequence",
    desc_col: Optional[str] = None,
    line_width: Optional[int] = 60,
    gzip: Optional[bool] = None,
) -> int:
    """Write a Polars/pandas DataFrame or a LazyFrame as FASTA. Returns the number of records.

    ``path`` may be ``"-"`` for standard output. A ``description`` column is written after the id
    when present (override with ``desc_col``). ``line_width=None`` writes one line per sequence.
    ``gzip`` defaults to True for ``.gz`` paths.
    """
    return _write(df, path, False, line_width, gzip, id_col, seq_col, None, desc_col)


def write_fastq(
    df: Frame,
    path: Union[str, "os.PathLike[str]"],
    *,
    id_col: str = "id",
    seq_col: str = "sequence",
    qual_col: str = "quality",
    desc_col: Optional[str] = None,
    gzip: Optional[bool] = None,
) -> int:
    """Write a Polars/pandas DataFrame or a LazyFrame as FASTQ. Returns the number of records."""
    return _write(df, path, True, None, gzip, id_col, seq_col, qual_col, desc_col)


def guess_output_is_fastq(path: str, input_is_fastq: bool) -> bool:
    """FASTQ in -> FASTQ out, unless the output name says FASTA (.fa/.fasta/... optionally .gz)."""
    name = path[:-3] if path.endswith(".gz") else path
    return input_is_fastq and not name.endswith(_FASTA_SUFFIXES)
