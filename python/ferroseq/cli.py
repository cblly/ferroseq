"""Command-line interface: ``ferroseq <command> ...`` (also ``python -m ferroseq``).

Every command streams its input in batches, so memory use is bounded for any file size.
Inputs and outputs may be ``-`` (stdin/stdout); ``.gz`` outputs are gzip-compressed.
"""

from __future__ import annotations

import argparse
import errno
import sys
from typing import Callable, Optional

import polars as pl

import ferroseq as fs
from ferroseq._internal import FastxWriter
from ferroseq.io import DEFAULT_BATCH_SIZE, _open, guess_output_is_fastq
from ferroseq.stats import SEQKIT_NAMES


class CliError(Exception):
    pass


def _common_io(p: argparse.ArgumentParser, *, output: bool = True) -> None:
    p.add_argument("input", nargs="?", default="-", help="FASTA/FASTQ file, optionally .gz ('-' = stdin, default)")
    if output:
        p.add_argument("-o", "--out", default="-", help="output file ('-' = stdout, default; .gz = gzip)")
        p.add_argument("-w", "--line-width", type=int, default=60, help="FASTA line width, 0 = no wrap (default 60)")
        p.add_argument(
            "--to", choices=["fasta", "fastq"], help="output format (default: same as input, FASTA if -o ends .fa/.fasta)"
        )
    p.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE, help=argparse.SUPPRESS)
    p.add_argument("-V", "--verbose", action="store_true", help="report record counts on stderr")


def _stream(args, transform: Optional[Callable[[pl.DataFrame], pl.DataFrame]], *, needs_quality: bool = False) -> None:
    """Read in batches, apply ``transform`` and write. ``transform=None`` copies records in Rust."""
    reader = _open(args.input)
    in_fastq = reader.format == "fastq"
    if needs_quality and reader.format == "fasta":
        raise CliError("this command needs FASTQ input (quality scores)")
    out_fastq = (args.to == "fastq") if args.to else guess_output_is_fastq(args.out, in_fastq)
    if out_fastq and reader.format == "fasta":
        raise CliError("cannot write FASTQ from FASTA input")
    line_width = args.line_width or None
    n_in = 0
    if args.out == "-":
        sys.stdout.flush()
    with FastxWriter(args.out, out_fastq, line_width, args.out.endswith(".gz")) as w:
        if transform is None:
            n_in = reader.copy_into(w)
        else:
            while (df := reader.next_batch(args.batch_size)) is not None:
                n_in += df.height
                w.write(transform(df), "id", "sequence", "quality" if out_fastq else None, "description")
        n_out = w.written
    if args.verbose:
        print(f"[ferroseq] {n_out:,} of {n_in:,} records written", file=sys.stderr)


# --- commands ---------------------------------------------------------------------------------


def cmd_stats(args) -> None:
    files = args.files or ["-"]
    df = fs.stats(*files, gap_letters=args.gap_letters, basename=args.basename)
    if args.seqkit_names:
        df = df.rename(SEQKIT_NAMES)
    if args.tabular:
        sys.stdout.write(df.write_csv(separator="\t", float_precision=2))
        return
    header = df.columns
    cells = [[_fmt(v) for v in row] for row in df.iter_rows()]
    numeric = [dt.is_numeric() for dt in df.dtypes]
    widths = [max(len(h), *(len(r[i]) for r in cells)) if cells else len(h) for i, h in enumerate(header)]
    def line(vals):  # noqa: E306
        return "  ".join(v.rjust(w) if num else v.ljust(w) for v, w, num in zip(vals, widths, numeric)).rstrip()
    print(line(header))
    for r in cells:
        print(line(r))


def _fmt(v) -> str:
    if isinstance(v, float):
        return f"{v:,.2f}".rstrip("0").rstrip(".") if v != int(v) else f"{int(v):,}"
    if isinstance(v, int):
        return f"{v:,}"
    return str(v)


def cmd_grep(args) -> None:
    if not args.motif and not args.id_regex:
        raise CliError("give a sequence motif (-s) and/or an ID regex (-r)")
    conds = []
    if args.motif:
        conds.append(
            pl.col("sequence").seq.contains_motif(
                args.motif, both_strands=args.both_strands, max_mismatches=args.max_mismatches
            )
        )
    if args.id_regex:
        conds.append(pl.col("id").str.contains(args.id_regex))
    cond = pl.all_horizontal(conds)
    if args.invert:
        cond = ~cond
    _stream(args, lambda df: df.filter(cond))


def cmd_filter(args) -> None:
    needs_q = args.max_ee is not None or args.min_mean_q is not None
    kw = dict(
        max_expected_errors=args.max_ee,
        min_length=args.min_len,
        max_length=args.max_len,
        max_n_fraction=args.max_n_frac,
        min_gc=args.min_gc,
        max_gc=args.max_gc,
        min_mean_quality=args.min_mean_q,
    )
    _stream(args, lambda df: fs.filter_reads(df, **kw), needs_quality=needs_q)


def cmd_trim(args) -> None:
    def run(df: pl.DataFrame) -> pl.DataFrame:
        df = fs.quality_trim(df, args.quality)
        return df.filter(pl.col("sequence").str.len_bytes() >= args.min_len)

    _stream(args, run, needs_quality=True)


def cmd_convert(args) -> None:
    _stream(args, None)


def cmd_fx2tab(args) -> None:
    reader = _open(args.input)
    fastq = reader.format == "fastq"
    extra = []
    if args.length:
        extra.append(pl.col("sequence").str.len_bytes().alias("length"))
    if args.gc:
        extra.append((pl.col("sequence").seq.gc_content() * 100).round(2).alias("gc"))
    if args.avg_qual:
        if not fastq:
            raise CliError("--avg-qual needs FASTQ input")
        extra.append(pl.col("quality").seq.mean_phred().round(2).alias("avg_qual"))
    cols = ["id", "sequence"] + (["quality"] if fastq and not args.no_qual else [])
    out = sys.stdout.buffer if args.out == "-" else open(args.out, "wb")
    try:
        first = True
        while (df := reader.next_batch(args.batch_size)) is not None:
            df.select(*cols, *extra).write_csv(out, separator="\t", include_header=first and args.header)
            first = False
    finally:
        if out is not sys.stdout.buffer:
            out.close()


# --- entry point ------------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="ferroseq",
        description="Fast FASTA/FASTQ toolkit (Rust-powered). Run 'ferroseq <command> -h' for details.",
    )
    p.add_argument("--version", action="version", version=f"ferroseq {fs.__version__}")
    sub = p.add_subparsers(dest="command", required=True, metavar="command")

    s = sub.add_parser("stats", help="summary statistics (seqkit stats -a compatible)")
    s.add_argument("files", nargs="*", help="FASTA/FASTQ files ('-' or none = stdin)")
    s.add_argument("-T", "--tabular", action="store_true", help="tab-separated output")
    s.add_argument("-b", "--basename", action="store_true", help="show only file basenames")
    s.add_argument("-G", "--gap-letters", default="- .", help="gap letters (default '- .')")
    s.add_argument("--seqkit-names", action="store_true", help="use seqkit's column names (Q20(%%), N50, ...)")
    s.set_defaults(func=cmd_stats)

    g = sub.add_parser("grep", help="keep records whose sequence has a motif and/or whose ID matches a regex")
    _common_io(g)
    g.add_argument("-s", "--motif", help="IUPAC sequence motif, e.g. GAATTC or RGATCY")
    g.add_argument("-m", "--max-mismatches", type=int, default=0, help="allowed substitutions (default 0)")
    g.add_argument("-B", "--both-strands", action="store_true", help="also search the reverse complement")
    g.add_argument("-r", "--id-regex", help="regular expression matched against the record ID")
    g.add_argument("-v", "--invert", action="store_true", help="keep non-matching records instead")
    g.set_defaults(func=cmd_grep)

    f = sub.add_parser("filter", help="filter reads by length, expected errors, N content, GC, quality")
    _common_io(f)
    f.add_argument("--min-len", type=int)
    f.add_argument("--max-len", type=int)
    f.add_argument("--max-ee", type=float, help="max expected errors (FASTQ)")
    f.add_argument("--min-mean-q", type=float, help="min arithmetic mean Phred (FASTQ)")
    f.add_argument("--max-n-frac", type=float, help="max fraction of N bases")
    f.add_argument("--min-gc", type=float, help="min GC fraction (0-1)")
    f.add_argument("--max-gc", type=float, help="max GC fraction (0-1)")
    f.set_defaults(func=cmd_filter)

    t = sub.add_parser("trim", help="3' quality trimming (BWA/cutadapt algorithm)")
    _common_io(t)
    t.add_argument("-q", "--quality", type=int, default=20, help="quality threshold (default 20)")
    t.add_argument("--min-len", type=int, default=1, help="drop reads shorter than this after trimming (default 1)")
    t.set_defaults(func=cmd_trim)

    c = sub.add_parser("convert", help="convert between FASTQ/FASTA and plain/gzip (format from -o or --to)")
    _common_io(c)
    c.set_defaults(func=cmd_convert)

    x = sub.add_parser("fx2tab", help="FASTA/FASTQ to tab-separated table")
    _common_io(x, output=False)
    x.add_argument("-o", "--out", default="-", help="output file ('-' = stdout)")
    x.add_argument("-l", "--length", action="store_true", help="add sequence length")
    x.add_argument("-g", "--gc", action="store_true", help="add GC content (%%)")
    x.add_argument("-q", "--avg-qual", action="store_true", help="add mean Phred quality (FASTQ)")
    x.add_argument("-Q", "--no-qual", action="store_true", help="omit the quality string")
    x.add_argument("-H", "--header", action="store_true", help="print a header line")
    x.set_defaults(func=cmd_fx2tab)
    return p


def main(argv: Optional[list[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        args.func(args)
    except CliError as e:
        print(f"ferroseq {args.command}: error: {e}", file=sys.stderr)
        return 2
    except BrokenPipeError:
        return 0
    except OSError as e:
        if e.errno == errno.EPIPE or "Broken pipe" in str(e):
            return 0  # e.g. `ferroseq convert x.fq | head`
        print(f"ferroseq {args.command}: error: {e}", file=sys.stderr)
        return 1
    except (ValueError, pl.exceptions.PolarsError) as e:
        print(f"ferroseq {args.command}: error: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
