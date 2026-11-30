"""The ``.seq`` namespace on Polars expressions and Series (implemented in Rust)."""

from __future__ import annotations

from pathlib import Path
from typing import Union

import polars as pl
from polars.plugins import register_plugin_function

_LIB = Path(__file__).parent

IntoExpr = Union[pl.Expr, str]


def _call(expr: pl.Expr, name: str, *others: IntoExpr, **kwargs) -> pl.Expr:
    args = [expr, *(pl.lit(o) if isinstance(o, str) else o for o in others)]
    return register_plugin_function(
        plugin_path=_LIB,
        function_name=name,
        args=args,
        kwargs=kwargs or None,
        is_elementwise=True,
    )


@pl.api.register_expr_namespace("seq")
class SeqExprNamespace:
    """Biological-sequence operations on a String column.

    Every method runs as compiled Rust inside the Polars engine, so it works in
    ``select``/``with_columns``/``filter``, in lazy and streaming queries, and in parallel.

    Examples
    --------
    >>> import polars as pl, ferroseq  # importing ferroseq registers ``.seq``
    >>> df = pl.DataFrame({"sequence": ["ATGGCCTAA", "GGGCCCAAAT"]})
    >>> df.with_columns(gc=pl.col("sequence").seq.gc_content(),
    ...                 rc=pl.col("sequence").seq.reverse_complement())
    """

    def __init__(self, expr: pl.Expr) -> None:
        self._expr = expr

    # -- composition ---------------------------------------------------------------------------
    def gc_content(self) -> pl.Expr:
        """Fraction of G/C/S among G/C/S/A/T/U/W (case-insensitive; N and other codes ignored).

        Matches Biopython ``gc_fraction(seq, ambiguous="remove")``. Null when no countable base.
        """
        return _call(self._expr, "gc_content")

    def gc_skew(self) -> pl.Expr:
        """(G - C) / (G + C); null if the sequence has no G or C."""
        return _call(self._expr, "gc_skew")

    def entropy(self) -> pl.Expr:
        """Shannon entropy (bits) of the symbol composition; a quick low-complexity flag."""
        return _call(self._expr, "shannon_entropy")

    def is_valid(self, alphabet: str = "dna", *, iupac: bool = False, allow_gaps: bool = False) -> pl.Expr:
        """True if every symbol belongs to ``alphabet`` ('dna', 'rna' or 'protein'), case-insensitive.

        ``iupac=True`` also accepts ambiguity codes (N, R, Y, ... / B, Z, X for protein).
        ``allow_gaps=True`` accepts '-' and '.'.
        """
        return _call(self._expr, "is_valid", alphabet=alphabet, iupac=iupac, allow_gaps=allow_gaps)

    # -- transforms ----------------------------------------------------------------------------
    def reverse_complement(self, *, rna: bool = False) -> pl.Expr:
        """Reverse complement (IUPAC aware, case preserving). ``rna=True`` complements A to U."""
        return _call(self._expr, "reverse_complement", rna=rna)

    def complement(self, *, rna: bool = False) -> pl.Expr:
        """Complement without reversing."""
        return _call(self._expr, "complement", rna=rna)

    def transcribe(self) -> pl.Expr:
        """DNA -> RNA (T -> U)."""
        return _call(self._expr, "transcribe")

    def back_transcribe(self) -> pl.Expr:
        """RNA -> DNA (U -> T)."""
        return _call(self._expr, "back_transcribe")

    def translate(self, table: int = 1, *, to_stop: bool = False) -> pl.Expr:
        """Translate codons to amino acids using NCBI genetic code ``table`` (1-6 or 11).

        Ambiguous codons resolve when every expansion gives the same residue (``GCN`` -> ``A``),
        to ``B``/``Z``/``J`` for D|N, E|Q, I|L (as Biopython), otherwise ``X``. A trailing partial codon is ignored. ``to_stop`` ends at the first stop.
        """
        return _call(self._expr, "translate", table=int(table), to_stop=to_stop)

    # -- motifs & k-mers -------------------------------------------------------------------------
    def count_motif(self, motif: str, *, both_strands: bool = False, max_mismatches: int = 0) -> pl.Expr:
        """Number of overlapping matches of an IUPAC motif (e.g. ``"GAATTC"``, ``"RGATCY"``).

        With ``both_strands``, counts positions matching the motif or its reverse complement.
        A sequence ``N`` does not match a motif ``A``; a sequence ``A`` matches a motif ``N``.
        ``max_mismatches=k`` also accepts windows with up to ``k`` substitutions (no indels),
        like ``seqkit locate -m k``; ``k`` must be smaller than the motif length.
        """
        return _call(self._expr, "count_motif", motif=motif, both_strands=both_strands, max_mismatches=int(max_mismatches))

    def contains_motif(self, motif: str, *, both_strands: bool = False, max_mismatches: int = 0) -> pl.Expr:
        """Whether the IUPAC motif occurs at least once."""
        return _call(self._expr, "contains_motif", motif=motif, both_strands=both_strands, max_mismatches=int(max_mismatches))

    def find_motif(self, motif: str, *, both_strands: bool = False, max_mismatches: int = 0) -> pl.Expr:
        """0-based start of the first match, null if absent."""
        return _call(self._expr, "find_motif", motif=motif, both_strands=both_strands, max_mismatches=int(max_mismatches))

    def motif_positions(self, motif: str, *, both_strands: bool = False, max_mismatches: int = 0) -> pl.Expr:
        """List of all 0-based match starts."""
        return _call(self._expr, "motif_positions", motif=motif, both_strands=both_strands, max_mismatches=int(max_mismatches))

    def kmers(self, k: int, *, canonical: bool = False) -> pl.Expr:
        """List of all k-mers. ``canonical`` upper-cases and keeps min(kmer, revcomp) (DNA).

        Count them with ``.explode()`` + ``group_by`` / ``value_counts``.
        """
        if k < 1:
            raise ValueError("k must be >= 1")
        return _call(self._expr, "kmers", k=int(k), canonical=canonical)

    # -- counting ----------------------------------------------------------------------------------
    def count_bases(self, letters: str) -> pl.Expr:
        """Number of characters that are in ``letters`` (exact match, so pass both cases: ``"GCgc"``)."""
        if not letters:
            raise ValueError("letters must not be empty")
        return _call(self._expr, "count_bases", letters=letters)

    def count_quality_at_least(self, min_q: int, offset: int = 33) -> pl.Expr:
        """Number of bases in a quality string with Phred score >= ``min_q`` (Q20/Q30 counts)."""
        return _call(self._expr, "count_quality_at_least", offset=int(offset), min_q=int(min_q))

    # -- pairwise --------------------------------------------------------------------------------
    def hamming(self, other: IntoExpr) -> pl.Expr:
        """Mismatches against ``other`` (column expression or string literal); null if lengths differ."""
        return _call(self._expr, "hamming", other)

    def levenshtein(self, other: IntoExpr) -> pl.Expr:
        """Edit distance against ``other`` (column expression or string literal)."""
        return _call(self._expr, "levenshtein", other)

    # -- quality strings (call these on the FASTQ quality column) -----------------------------------
    def mean_phred(self, offset: int = 33) -> pl.Expr:
        """Arithmetic mean Phred score of a quality string."""
        return _call(self._expr, "mean_phred", offset=int(offset))

    def mean_error_phred(self, offset: int = 33) -> pl.Expr:
        """Phred score of the mean error probability, -10*log10(mean(p))."""
        return _call(self._expr, "mean_error_phred", offset=int(offset))

    def expected_errors(self, offset: int = 33) -> pl.Expr:
        """Sum of per-base error probabilities (the USEARCH/VSEARCH ``maxee`` statistic)."""
        return _call(self._expr, "expected_errors", offset=int(offset))

    def quality_trim_index(self, threshold: int = 20, offset: int = 33) -> pl.Expr:
        """Length to keep after BWA/cutadapt-style 3' quality trimming at ``threshold``."""
        return _call(self._expr, "quality_trim_index", offset=int(offset), threshold=int(threshold))


@pl.api.register_series_namespace("seq")
class SeqSeriesNamespace:
    """Same methods as the expression namespace, applied to a Series: ``df["sequence"].seq.gc_content()``."""

    def __init__(self, s: pl.Series) -> None:
        self._s = s

    def __getattr__(self, name: str):
        method = getattr(SeqExprNamespace(pl.col(self._s.name)), name)

        def run(*args, **kwargs) -> pl.Series:
            frame = self._s.to_frame()
            others = [a for a in args if isinstance(a, pl.Series)]
            if others:  # pairwise with another Series
                frame = frame.with_columns(others[0].alias("__other__"))
                args = tuple(pl.col("__other__") if isinstance(a, pl.Series) else a for a in args)
            return frame.select(method(*args, **kwargs)).to_series()

        run.__doc__ = method.__doc__
        return run

    def __dir__(self):
        return [m for m in dir(SeqExprNamespace) if not m.startswith("_")]
