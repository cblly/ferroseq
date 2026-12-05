"""GeneFrame: a whole genome, held chromosome by chromosome, that can be edited and labelled.

* Chromosomes load **lazily**: opening a 3 Gb genome only indexes it; a chromosome is read when
  you first touch it, so a 2-chromosome and a 200-chromosome GeneFrame cost the same to open.
* Edits are applied to a piece table, so each costs microseconds whatever the chromosome size,
  and every edit is logged with who, why and how, plus where it falls in the reference.
* Gene annotations follow the edits: coordinates shift after insertions/deletions and features
  are marked ``edited`` or ``deleted``.
* ``write`` saves a directory of standard files (FASTA + Parquet + JSON); ``to_vcf``/``to_gff``/
  ``to_fasta`` export to the formats every other tool reads.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import re
import shutil
import tempfile
import warnings
from collections.abc import Iterator, Mapping
from pathlib import Path
from typing import Any, Callable, Optional, Union

import polars as pl

from ferroseq._internal import PieceTable, Segment
from ferroseq.geneframe.labels import (
    EDIT_OPS,
    FORMAT_NAME,
    FORMAT_VERSION,
    STRANDS,
    ChromosomeLabels,
    GeneFrameLabels,
    default_chromosome_labels,
)

PathLike = Union[str, "os.PathLike[str]"]

_IUPAC = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn"
_COMP = bytes.maketrans(b"ACGTURYSWKMBDHVNacgturyswkmbdhvn", b"TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")
_WS = b" \t\r\n"
_LINE = 60

_EDIT_POLARS_SCHEMA = {
    "edit_id": pl.Int64,
    "chrom": pl.String,
    "op": pl.String,
    "start": pl.Int64,
    "end": pl.Int64,
    "ref": pl.String,
    "alt": pl.String,
    "length_change": pl.Int64,
    "ref_chrom": pl.String,
    "ref_start": pl.Int64,
    "ref_end": pl.Int64,
    "ref_anchor": pl.String,
    "features": pl.List(pl.String),
    "method": pl.String,
    "reason": pl.String,
    "author": pl.String,
    "timestamp": pl.String,
    "tags": pl.List(pl.String),
    "source": pl.String,
}
_FEATURE_BASE = {
    "chrom": pl.String,
    "ref_start": pl.Int64,
    "ref_end": pl.Int64,
    "strand": pl.String,
    "type": pl.String,
    "id": pl.String,
    "name": pl.String,
    "biotype": pl.String,
    "parent": pl.String,
    "phase": pl.String,
    "source": pl.String,
}
_FEATURE_ORDER = [
    "chrom", "start", "end", "strand", "type", "id", "name", "biotype", "parent", "phase",
    "source", "status", "ref_start", "ref_end",
]  # fmt: skip


def reverse_complement(seq: bytes) -> bytes:
    return seq.translate(_COMP)[::-1]


def _as_bytes(seq: Union[str, bytes], what: str = "sequence") -> bytes:
    b = seq.encode("ascii") if isinstance(seq, str) else bytes(seq)
    if b.translate(None, _IUPAC):
        bad = sorted(set(b.translate(None, _IUPAC).decode("ascii", "replace")))
        raise ValueError(f"{what} contains non-IUPAC characters: {bad}")
    return b


# ===================================================================== FASTA indexing / loading
def _read_fai(path: Path) -> Optional[list[tuple[str, int, int, int]]]:
    """(name, length, block_start, block_end) from a samtools .fai index, if present."""
    fai = Path(str(path) + ".fai")
    if not fai.exists() or fai.stat().st_mtime < path.stat().st_mtime:
        return None
    out = []
    for line in fai.read_text().splitlines():
        if not line.strip():
            continue
        name, length, offset, line_bases, line_width = line.split("\t")[:5]
        length, offset, lb, lw = int(length), int(offset), int(line_bases), int(line_width)
        full, rest = divmod(length, lb) if lb else (0, length)
        out.append((name, length, offset, offset + full * lw + rest))
    return out


def _scan_fasta(path: Path) -> list[tuple[str, Optional[str], int, int, int]]:
    """(name, description, length, block_start, block_end) for each record of a plain FASTA.

    Reads in 16 MB chunks; per-base work is done by C-level ``bytes`` methods.
    """
    out: list = []
    with open(path, "rb") as f:
        if f.read(1) != b">":
            raise ValueError(f"{path}: not a FASTA file (does not start with '>')")
        f.seek(0)
        buf, offset, eof = b"", 0, False  # offset = file position of buf[0]
        header: Optional[bytes] = None
        length = block_start = 0
        while not eof:
            chunk = f.read(1 << 24)
            eof = not chunk
            buf += chunk
            i = 0
            while i < len(buf) or (eof and header is not None):
                if header is None:  # at the start of a '>' line
                    nl = buf.find(b"\n", i)
                    if nl < 0 and not eof:
                        break
                    nl = len(buf) if nl < 0 else nl
                    header, length, block_start = buf[i + 1 : nl].rstrip(b"\r"), 0, offset + nl + 1
                    i = min(nl + 1, len(buf))
                    continue
                if buf.startswith(b">", i):
                    j = i
                else:
                    k = buf.find(b"\n>", i)
                    j = -1 if k < 0 else k + 1
                if j < 0:
                    if eof:
                        length += len(buf[i:].translate(None, _WS))
                        _emit(out, header, length, block_start, offset + len(buf))
                        header, i = None, len(buf)
                        break
                    stop = len(buf) - 1  # keep the last byte: it may be the '\n' before a '>'
                    length += len(buf[i:stop].translate(None, _WS))
                    i = stop
                    break
                length += len(buf[i:j].translate(None, _WS))
                _emit(out, header, length, block_start, offset + j)
                header, i = None, j
            buf, offset = buf[i:], offset + i
    return out


def _emit(out, header: bytes, length: int, start: int, end: int) -> None:
    text = header.decode("utf-8", "replace")
    name, _, desc = text.partition(" ")
    if not name:
        raise ValueError("FASTA record with an empty name")
    out.append((name, desc.strip() or None, length, start, end))


def _block_loader(path: Path, start: int, end: int, length: int) -> Callable[[], bytes]:
    def load() -> bytes:
        with open(path, "rb") as f:
            f.seek(start)
            seq = f.read(end - start).translate(None, _WS)
        if len(seq) != length:
            raise OSError(f"{path} changed since it was indexed (expected {length} bases, got {len(seq)})")
        return seq

    return load


def _is_gzip(path: Path) -> bool:
    with open(path, "rb") as f:
        return f.read(2) == b"\x1f\x8b"


def _read_text(path: Path) -> str:
    """Read a text file, decompressing if it is gzipped."""
    raw = gzip.open(path, "rb").read() if _is_gzip(path) else path.read_bytes()
    return raw.decode("utf-8")


# ===================================================================== Chromosome
class Chromosome:
    """One chromosome of a :class:`GeneFrame`. Edit it with the methods below; every edit is logged.

    Coordinates are 0-based and half-open, like Python slices, and refer to the sequence *as it is
    now* (after earlier edits). The log also records each edit's position in the reference.
    """

    def __init__(
        self,
        frame: "GeneFrame",
        labels: ChromosomeLabels,
        length: int,
        loader: Optional[Callable[[], bytes]],
        reference_md5: Optional[str] = None,
        reference_length: Optional[int] = None,
        baked: int = 0,
    ) -> None:
        self._frame = frame
        self.labels = labels
        self._length = length
        self._loader: Optional[Callable[[], bytes]] = loader
        self._table: Optional[PieceTable] = None
        self.reference_md5 = reference_md5
        self._reference_length = reference_length
        self._baked = baked  # how many of this chromosome's logged edits the stored bytes already hold

    # -------------------------------------------------------------- basics
    @property
    def name(self) -> str:
        return self.labels.name

    def __len__(self) -> int:
        return len(self._table) if self._table is not None else self._length

    @property
    def length(self) -> int:
        return len(self)

    @property
    def reference_length(self) -> int:
        if self._reference_length is not None:
            return self._reference_length
        return len(self) - sum(r["length_change"] for r in self._frame._log if r["chrom"] == self.name)

    @property
    def is_loaded(self) -> bool:
        return self._table is not None

    @property
    def n_edits(self) -> int:
        return sum(1 for r in self._frame._log if r["chrom"] == self.name)

    def __repr__(self) -> str:
        lab = self.labels
        state = "loaded" if self.is_loaded else "not loaded"
        return (
            f"Chromosome({lab.name!r}, {len(self):,} bp, {lab.role}, {lab.topology}, "
            f"{self.n_edits} edits, {state})"
        )

    def _pieces(self) -> PieceTable:
        if self._table is None:
            self._table = self._frame._materialise(self)
        return self._table

    def load(self) -> "Chromosome":
        self._pieces()
        return self

    def unload(self) -> None:
        """Free this chromosome's memory. It reloads (with its edits) next time it is used."""
        if self._table is None:
            return
        if self._loader is None:
            raise RuntimeError(f"{self.name} was created in memory and cannot be unloaded; save it first")
        self._length = len(self._table)
        self._table = None

    # -------------------------------------------------------------- reading
    @property
    def sequence(self) -> str:
        """The current sequence as a string (builds the whole chromosome)."""
        return self._pieces().to_bytes().decode("ascii")

    def fetch(self, start: int = 0, end: Optional[int] = None, *, strand: str = "+") -> str:
        """Bases ``[start, end)``; ``strand="-"`` returns the reverse complement."""
        end = len(self) if end is None else end
        self._check_span(start, end)
        seq = self._pieces().slice(start, end)
        return (reverse_complement(seq) if strand == "-" else seq).decode("ascii")

    def reference(self, start: int = 0, end: Optional[int] = None) -> str:
        """Bases of the *unedited* reference, in reference coordinates."""
        table = self._pieces()
        end = table.original_length if end is None else end
        return table.original_slice(start, end).decode("ascii")

    def _check_span(self, start: int, end: int) -> None:
        n = len(self)
        if not (isinstance(start, int) and isinstance(end, int)) or not 0 <= start <= end <= n:
            raise IndexError(f"{self.name}: span [{start}, {end}) is outside 0..{n}")

    # -------------------------------------------------------------- editing
    def substitute(self, pos: int, alt: str, *, expect: Optional[str] = None, **meta: Any) -> int:
        """Replace the bases starting at ``pos`` with ``alt`` (same length): SNVs and MNVs.

        ``expect`` (optional) is the bases you believe are there now; the edit is refused if not.
        Returns the edit id.
        """
        alt_b = _as_bytes(alt, "alt")
        if not alt_b:
            raise ValueError("substitute needs at least one base")
        return self._frame._edit(self, "substitute", pos, pos + len(alt_b), alt_b, expect, meta)

    def insert(self, pos: int, seq: str, **meta: Any) -> int:
        """Insert ``seq`` before position ``pos`` (``pos == len`` appends)."""
        seq_b = _as_bytes(seq)
        if not seq_b:
            raise ValueError("insert needs at least one base")
        return self._frame._edit(self, "insert", pos, pos, seq_b, None, meta)

    def delete(self, start: int, end: int, *, expect: Optional[str] = None, **meta: Any) -> int:
        """Delete bases ``[start, end)``."""
        if end <= start:
            raise ValueError("delete needs end > start")
        return self._frame._edit(self, "delete", start, end, b"", expect, meta)

    def replace(self, start: int, end: int, seq: str, *, expect: Optional[str] = None, **meta: Any) -> int:
        """Replace ``[start, end)`` with ``seq`` (any length): knock-ins, allele swaps."""
        if end <= start and not seq:
            raise ValueError("replace of an empty span with nothing is not an edit")
        return self._frame._edit(self, "replace", start, end, _as_bytes(seq), expect, meta)

    def invert(self, start: int, end: int, *, expect: Optional[str] = None, **meta: Any) -> int:
        """Reverse-complement ``[start, end)`` in place (an inversion)."""
        if end <= start:
            raise ValueError("invert needs end > start")
        self._check_span(start, end)
        alt = reverse_complement(self._pieces().slice(start, end))
        return self._frame._edit(self, "invert", start, end, alt, expect, meta)


# ===================================================================== GeneFrame
class GeneFrame:
    """A genome held chromosome by chromosome, with labels, annotations and an edit log.

    Create one from a FASTA file, from sequences in memory, or by reading a saved GeneFrame::

        gf = fs.GeneFrame.from_fasta("GRCm39.fa", species="Mus musculus", taxon_id=10090,
                                     assembly="GRCm39", sex="male")
        gf = fs.GeneFrame.from_sequences({"chr1": "ACGT...", "chrM": "GATC..."},
                                         name="toy", species="Danio rerio")
        gf = fs.read_geneframe("line3.gframe")
    """

    def __init__(self, labels: Optional[GeneFrameLabels] = None, **label_fields: Any) -> None:
        if labels is None:
            labels = GeneFrameLabels(**label_fields)
        elif label_fields:
            raise TypeError("pass either labels= or label fields, not both")
        labels.validate()
        self.labels = labels
        self._chroms: dict[str, Chromosome] = {}
        self._log: list[dict[str, Any]] = []
        self._features = pl.DataFrame(schema=_FEATURE_BASE)
        # cached features in current coordinates, one frame per chromosome so an edit only
        # shifts its own chromosome's annotations
        self._current: Optional[dict[str, pl.DataFrame]] = None
        self._next_id = 1

    # -------------------------------------------------------------- construction
    @classmethod
    def from_fasta(
        cls,
        path: PathLike,
        *,
        name: Optional[str] = None,
        lazy: bool = True,
        chromosome_labels: Optional[Mapping[str, Mapping[str, Any]]] = None,
        labels: Optional[GeneFrameLabels] = None,
        **label_fields: Any,
    ) -> "GeneFrame":
        """Open a genome FASTA (one record per chromosome).

        Plain FASTA is only indexed (a samtools ``.fai`` is used if present), and each chromosome
        is read when first used. Gzipped FASTA has no random access, so it is read in full.
        ``chromosome_labels`` sets labels per chromosome, e.g.
        ``{"chrX": {"role": "sex", "copy_number": 1}}``; roles are otherwise guessed from names.
        """
        path = Path(path)
        if labels is None:
            label_fields.setdefault("name", name or re.sub(r"(\.f(ast|n)?a)?(\.gz)?$", "", path.name))
            label_fields.setdefault("reference_source", str(path))
        gf = cls(labels, **label_fields)
        extra = dict(chromosome_labels or {})

        if _is_gzip(path) or not lazy:
            from ferroseq.io import read_fasta

            df = read_fasta(path)
            for name_, desc, seq in df.select("id", "description", "sequence").iter_rows():
                gf._add(name_, _as_bytes(seq, name_), desc, extra.pop(name_, {}), loader=None)
        else:
            fai = _read_fai(path)
            records = (
                [(n, None, ln, s, e) for n, ln, s, e in fai] if fai is not None else _scan_fasta(path)
            )
            for name_, desc, length, start, end in records:
                labels_ = extra.pop(name_, {})
                gf._add_lazy(name_, desc, length, _block_loader(path, start, end, length), labels_)
        if extra:
            raise KeyError(f"chromosome_labels names chromosomes not in the file: {sorted(extra)}")
        return gf

    @classmethod
    def from_sequences(
        cls,
        sequences: Union[Mapping[str, str], pl.DataFrame],
        *,
        chromosome_labels: Optional[Mapping[str, Mapping[str, Any]]] = None,
        labels: Optional[GeneFrameLabels] = None,
        **label_fields: Any,
    ) -> "GeneFrame":
        """Build from ``{name: sequence}`` or a DataFrame with ``id`` and ``sequence`` columns."""
        gf = cls(labels, **label_fields)
        extra = dict(chromosome_labels or {})
        items = (
            sequences.select("id", "sequence").iter_rows()
            if isinstance(sequences, pl.DataFrame)
            else sequences.items()
        )
        for name_, seq in items:
            gf.add_chromosome(name_, seq, **extra.pop(name_, {}))
        if extra:
            raise KeyError(f"chromosome_labels names unknown chromosomes: {sorted(extra)}")
        return gf

    def add_chromosome(self, name: str, sequence: str, **labels: Any) -> Chromosome:
        """Add a chromosome from a sequence in memory. Label fields go in as keywords."""
        return self._add(name, _as_bytes(sequence, name), labels.pop("description", None), labels, None)

    def duplicate_chromosome(self, name: str, new_name: str, **labels: Any) -> Chromosome:
        """Add a copy of a chromosome's *reference* sequence under a new name, e.g. a second
        haplotype to edit separately (edits already made to the source are not copied).

        The copy shares memory with the source until edited, and its ``reference_name`` points at
        the same reference contig, so VCF exports of both use the same CHROM.
        """
        src = self[name]
        lab = {**src.labels.to_dict(), "aliases": [], "accession": None, **labels}
        if lab.get("reference_name") is None:
            lab["reference_name"] = src.labels.ref_name
        lab.pop("name", None)
        desc = lab.pop("description", None)
        chrom = self._add(new_name, b"", desc, lab, None, table=src._pieces().reference_copy())
        chrom.reference_md5 = src.reference_md5
        return chrom

    def remove_chromosome(self, name: str) -> None:
        """Remove a chromosome and its annotations. Not allowed once it has been edited."""
        chrom = self[name]
        if chrom.n_edits:
            raise ValueError(f"{name} has {chrom.n_edits} logged edits; undo them before removing it")
        del self._chroms[name]
        self._features = self._features.filter(pl.col("chrom") != name)
        self._current = None

    def _make_labels(self, name: str, desc: Optional[str], given: Mapping[str, Any]) -> ChromosomeLabels:
        if name in self._chroms:
            raise ValueError(f"duplicate chromosome name {name!r}")
        base = default_chromosome_labels(name).to_dict()
        if desc:
            base["description"] = desc
        base.update(given)
        base["name"] = name
        lab = ChromosomeLabels.from_dict(base)
        lab.validate()
        return lab

    def _add(self, name, seq: bytes, desc, given, loader, table: Optional[PieceTable] = None) -> Chromosome:
        lab = self._make_labels(name, desc, given)
        table = PieceTable(seq) if table is None else table
        chrom = Chromosome(self, lab, len(table), loader)  # loader None: lives only in memory
        chrom._table = table
        self._chroms[name] = chrom
        return chrom

    def _add_lazy(self, name, desc, length, loader, given, reference_md5=None, reference_length=None, baked=0):
        lab = self._make_labels(name, desc, given)
        self._chroms[name] = Chromosome(self, lab, length, loader, reference_md5, reference_length, baked)

    def _materialise(self, chrom: Chromosome) -> PieceTable:
        """Load a chromosome: its stored bytes, rewound to the reference, then the edits replayed."""
        assert chrom._loader is not None
        stored = chrom._loader()
        edits = [r for r in self._log if r["chrom"] == chrom.name]
        if not edits:
            return PieceTable(stored)
        undo = PieceTable(stored)
        for r in reversed(edits[: chrom._baked]):
            undo.replace(r["start"], r["start"] + len(r["alt"]), r["ref"])
        reference = undo.to_bytes()
        if chrom.reference_md5 and hashlib.md5(reference).hexdigest() != chrom.reference_md5:
            raise ValueError(f"{chrom.name}: rewinding the edit log does not give the reference (md5 mismatch)")
        table = PieceTable(reference)
        for r in edits:
            table.replace(r["start"], r["end"], _b(r["alt"]))
        return table

    # -------------------------------------------------------------- container protocol
    def __getitem__(self, name: str) -> Chromosome:
        try:
            return self._chroms[name]
        except KeyError:
            alias = self._alias_map().get(name)
            if alias is None:
                raise KeyError(f"no chromosome {name!r}") from None
            return self._chroms[alias]

    def __contains__(self, name: object) -> bool:
        return name in self._chroms or name in self._alias_map()

    def __iter__(self) -> Iterator[Chromosome]:
        return iter(self._chroms.values())

    def __len__(self) -> int:
        return len(self._chroms)

    @property
    def names(self) -> list[str]:
        return list(self._chroms)

    @property
    def total_length(self) -> int:
        return sum(len(c) for c in self)

    def _alias_map(self) -> dict[str, str]:
        out: dict[str, str] = {}
        for c in self:
            for a in [*c.labels.aliases, c.labels.ref_name, c.labels.accession]:
                if a and a not in self._chroms:
                    out.setdefault(a, c.name)
        return out

    def __repr__(self) -> str:
        lab = self.labels
        org = lab.species + (f" (taxon {lab.taxon_id})" if lab.taxon_id else "")
        asm = f", assembly {lab.assembly}" if lab.assembly else ""
        return (
            f"GeneFrame {lab.name!r}: {org}{asm}\n"
            f"  {len(self)} chromosomes, {self.total_length:,} bp, "
            f"{len(self._features)} features, {len(self._log)} edits"
        )

    # -------------------------------------------------------------- tables
    @property
    def chromosomes(self) -> pl.DataFrame:
        """One row per chromosome: its labels, length and edit count."""
        rows = []
        n_edits: dict[str, int] = {}
        for r in self._log:
            n_edits[r["chrom"]] = n_edits.get(r["chrom"], 0) + 1
        for c in self:
            d = c.labels.to_dict()
            d.pop("extra")
            d["reference_name"] = c.labels.ref_name
            rows.append({**d, "length": len(c), "n_edits": n_edits.get(c.name, 0), "loaded": c.is_loaded})
        schema = {
            "name": pl.String, "role": pl.String, "topology": pl.String, "copy_number": pl.Int64,
            "haplotype": pl.Int64, "reference_name": pl.String, "accession": pl.String,
            "aliases": pl.List(pl.String), "description": pl.String, "tags": pl.List(pl.String),
            "length": pl.Int64, "n_edits": pl.Int64, "loaded": pl.Boolean,
        }  # fmt: skip
        return pl.DataFrame(rows, schema=schema).select(
            "name", "length", "role", "topology", "copy_number", "haplotype", "n_edits",
            "reference_name", "accession", "aliases", "description", "tags", "loaded",
        )  # fmt: skip

    @property
    def edits(self) -> pl.DataFrame:
        """The edit log, oldest first."""
        return pl.DataFrame([_public(r) for r in self._log], schema=_EDIT_POLARS_SCHEMA)

    @property
    def features(self) -> pl.DataFrame:
        """Annotations in *current* coordinates, with ``status`` and the original ``ref_start/ref_end``."""
        parts = self._current_parts()
        if not parts:
            return self._initial(self._features).select(_FEATURE_ORDER)
        return pl.concat([parts[n] for n in self._chroms if n in parts]).select(_FEATURE_ORDER)

    @staticmethod
    def _initial(f: pl.DataFrame) -> pl.DataFrame:
        return f.with_columns(start=pl.col("ref_start"), end=pl.col("ref_end"), status=pl.lit("intact"))

    def _current_parts(self) -> dict[str, pl.DataFrame]:
        if self._current is None:
            parts = {
                k[0]: self._initial(v)
                for k, v in self._features.partition_by("chrom", as_dict=True, maintain_order=True).items()
            }
            for r in self._log:
                if r["chrom"] in parts:
                    parts[r["chrom"]] = _shift_features(parts[r["chrom"]], r)
            self._current = parts
        return self._current

    def to_polars(self, names: Optional[list[str]] = None) -> pl.DataFrame:
        """Chromosomes as a DataFrame (``id``, ``description``, ``sequence``), ready for ``.seq``,
        :func:`ferroseq.stats` or :func:`ferroseq.write_fasta`. Loads the chromosomes asked for."""
        chosen = [self[n] for n in names] if names else list(self)
        return pl.DataFrame(
            {
                "id": [c.name for c in chosen],
                "description": [c.labels.description for c in chosen],
                "sequence": [c.sequence for c in chosen],
            },
            schema={"id": pl.String, "description": pl.String, "sequence": pl.String},
        )

    # -------------------------------------------------------------- annotations
    def add_features(self, features: pl.DataFrame, *, on_unknown: str = "error") -> int:
        """Add annotations given in **reference** coordinates (0-based, half-open).

        Needs ``chrom``, ``start``, ``end``; optional ``strand``, ``type``, ``id``, ``name``,
        ``biotype``, ``parent``, ``phase``, ``source``. Chromosome aliases are resolved.
        ``on_unknown``: ``"error"``, ``"warn"`` or ``"ignore"`` rows on chromosomes not in the frame.
        Returns the number of rows added.
        """
        missing = {"chrom", "start", "end"} - set(features.columns)
        if missing:
            raise ValueError(f"features need columns {sorted(missing)}")
        alias = {**self._alias_map(), **{n: n for n in self._chroms}}
        df = features.rename({"start": "ref_start", "end": "ref_end"}).with_columns(
            pl.col("chrom").cast(pl.String).replace_strict(alias, default=None).alias("_chrom")
        )
        unknown = df.filter(pl.col("_chrom").is_null())
        if unknown.height:
            msg = f"{unknown.height} features on chromosomes not in this GeneFrame, e.g. {unknown['chrom'][0]!r}"
            if on_unknown == "error":
                raise KeyError(msg)
            if on_unknown == "warn":
                warnings.warn(msg, stacklevel=2)
        df = df.filter(pl.col("_chrom").is_not_null()).with_columns(chrom=pl.col("_chrom"))
        cols = [
            (pl.col(c) if c in df.columns else pl.lit(None)).cast(t).alias(c) for c, t in _FEATURE_BASE.items()
        ]
        df = df.select(cols).with_columns(pl.col("strand").fill_null("."))
        bad = df.filter(
            (pl.col("ref_start") < 0) | (pl.col("ref_end") < pl.col("ref_start")) | ~pl.col("strand").is_in(STRANDS)
        )
        if bad.height:
            raise ValueError(f"{bad.height} features have invalid coordinates or strand, e.g. {bad.row(0)}")
        lengths = {c.name: c.reference_length for c in self}
        over = df.filter(pl.col("ref_end") > pl.col("chrom").replace_strict(lengths, return_dtype=pl.Int64))
        if over.height:
            raise ValueError(f"{over.height} features run past the end of their chromosome, e.g. {over.row(0)}")
        self._features = pl.concat([self._features, df])
        self._current = None
        return df.height

    def read_gff(self, path: PathLike, *, on_unknown: str = "warn") -> int:
        """Load annotations from a GFF3 file (plain or gzipped). Returns the number of features added."""
        self.add_features(read_gff(path), on_unknown=on_unknown)
        return self._features.height

    def locate(self, feature: str) -> dict[str, Any]:
        """Find a feature by ``name`` or ``id``; prefers ``type == "gene"`` when several match."""
        f = self.features.filter((pl.col("name") == feature) | (pl.col("id") == feature))
        if f.height > 1:
            genes = f.filter(pl.col("type") == "gene")
            f = genes if genes.height else f
        if f.height == 0:
            raise KeyError(f"no feature named {feature!r}")
        if f.height > 1:
            raise KeyError(f"{feature!r} matches {f.height} features; use its id")
        return f.row(0, named=True)

    def gene_sequence(self, feature: str) -> str:
        """Current sequence of a feature, on its own strand."""
        f = self.locate(feature)
        return self[f["chrom"]].fetch(f["start"], f["end"], strand=f["strand"])

    def feature_sequences(self, type: Optional[str] = "gene", *, include_deleted: bool = False) -> pl.DataFrame:
        """Features (of one ``type``, or all with ``type=None``) with their current, strand-aware
        ``sequence`` column, ready for ``.seq`` (e.g. ``.seq.translate()``)."""
        f = self.features
        if type is not None:
            f = f.filter(pl.col("type") == type)
        if not include_deleted:
            f = f.filter(pl.col("status") != "deleted")
        seqs = [
            self._chroms[c].fetch(s, e, strand=st)
            for c, s, e, st in f.select("chrom", "start", "end", "strand").iter_rows()
        ]
        return f.with_columns(sequence=pl.Series(seqs, dtype=pl.String))

    def copy_region(
        self, source: str, start: int, end: int, dest: str, pos: int, *, strand: str = "+", **meta: Any
    ) -> int:
        """Insert a copy of ``source[start, end)`` into ``dest`` before ``pos`` (``dest`` may be
        ``source``). ``strand="-"`` inserts the reverse complement. Logged as an ``insert`` whose
        ``source`` column records where the bases came from. Returns the edit id.

        The chromosome shares the source's memory, so the copy takes microseconds whatever its
        length. The edit log keeps a snapshot of the inserted bases that shares the same memory.
        """
        src, dst = self[source], self[dest]
        if strand not in ("+", "-"):
            raise ValueError("strand must be '+' or '-'")
        if end <= start:
            raise ValueError("copy needs end > start")
        src._check_span(start, end)
        dst._check_span(pos, pos)
        meta.setdefault("reason", f"copy of {src.name}:{start}-{end}({strand})")
        return self._edit(dst, "insert", pos, pos, None, None, meta, copy=(src, start, end, strand == "-"))

    def copy_gene(self, feature: str, dest: str, pos: int, *, orientation: str = "same", **meta: Any) -> int:
        """Insert a copy of a gene (found by name or id) into ``dest`` before ``pos``.

        ``orientation="same"`` keeps the gene's orientation relative to the chromosome (a minus-strand
        gene stays minus-strand); ``"flip"`` inserts the reverse complement. Returns the edit id.
        """
        f = self.locate(feature)
        if f["end"] <= f["start"]:
            raise ValueError(f"{feature} has been deleted")
        if orientation not in ("same", "flip"):
            raise ValueError("orientation must be 'same' or 'flip'")
        meta.setdefault("reason", f"copy of {feature}")
        strand = "-" if orientation == "flip" else "+"
        return self.copy_region(f["chrom"], f["start"], f["end"], dest, pos, strand=strand, **meta)

    def translocate(
        self, source: str, start: int, end: int, dest: str, pos: int, *, strand: str = "+", **meta: Any
    ) -> list[int]:
        """Move (cut and paste) ``source[start, end)`` into ``dest`` before ``pos``.

        Unlike :meth:`copy_region`, the bases are removed from the source. ``dest`` may be ``source``
        (as long as ``pos`` is not inside the region being moved). ``strand="-"`` pastes the reverse
        complement. Recorded as two edits (an insert with a ``source`` column, then a delete), so
        ``undo(2)`` reverses it. Returns both edit ids.
        """
        src, dst = self[source], self[dest]
        if end <= start:
            raise ValueError("translocate needs end > start")
        src._check_span(start, end)
        dst._check_span(pos, pos)
        meta.setdefault("reason", f"translocation of {src.name}:{start}-{end}({strand})")
        length = end - start
        if src is dst:
            if start <= pos <= end:
                raise ValueError("cannot move a region into itself")
            copy_id = self.copy_region(source, start, end, dest, pos, strand=strand, **meta)
            del_start = start + length if pos < start else start  # the insert shifted the region
            del_id = dst.delete(del_start, del_start + length, **meta)
        else:
            copy_id = self.copy_region(source, start, end, dest, pos, strand=strand, **meta)
            del_id = src.delete(start, end, **meta)
        return [copy_id, del_id]

    def mask_region(self, chrom: str, start: int, end: int, *, style: str = "soft", **meta: Any) -> int:
        """Mask ``[start, end)``: ``style="soft"`` lowercases the bases (as repeat maskers do),
        ``style="hard"`` replaces them with ``N``. Logged like any edit, and reversible. Returns
        the edit id.
        """
        c = self[chrom]
        if end <= start:
            raise ValueError("mask needs end > start")
        c._check_span(start, end)
        current = c._pieces().slice(start, end)
        if style == "soft":
            new = current.lower()
        elif style == "hard":
            new = b"N" * (end - start)
        else:
            raise ValueError("style must be 'soft' or 'hard'")
        meta.setdefault("reason", f"{style} mask")
        return self._edit(c, "substitute", start, end, new, None, meta)

    def find_sites(
        self, chrom: str, motif: str, *, both_strands: bool = False, max_mismatches: int = 0
    ) -> pl.DataFrame:
        """Find every occurrence of an IUPAC ``motif`` on a chromosome (its current sequence).

        Returns a DataFrame ``chrom``, ``start``, ``end``, ``strand``, ``matched`` (the bases found),
        0-based and sorted by position. Use it to map restriction sites, locate CRISPR target or PAM
        sites, or screen for a motif. ``both_strands`` also searches the reverse strand;
        ``max_mismatches`` allows that many substitutions (IUPAC and mismatch search run in Rust).
        """
        motif_b = _as_bytes(motif, "motif")
        seq = self[chrom].fetch()
        frame = pl.DataFrame({"sequence": [seq]})

        def positions(query: str) -> list[int]:
            expr = pl.col("sequence").seq.motif_positions(
                query, both_strands=False, max_mismatches=max_mismatches
            )
            return frame.select(expr).to_series()[0].to_list()

        n = len(motif_b)
        fwd = set(positions(motif))
        rows = [(p, "+") for p in fwd]
        if both_strands:
            rc = reverse_complement(motif_b).decode("ascii")
            rows += [(p, "-") for p in positions(rc) if p not in fwd]
        rows.sort()
        return pl.DataFrame(
            {
                "chrom": [self[chrom].name] * len(rows),
                "start": [p for p, _ in rows],
                "end": [p + n for p, _ in rows],
                "strand": [s for _, s in rows],
                "matched": [seq[p : p + n] for p, _ in rows],
            },
            schema={"chrom": pl.String, "start": pl.Int64, "end": pl.Int64, "strand": pl.String, "matched": pl.String},
        )

    def apply_vcf(self, path: PathLike, *, on_unknown: str = "warn", check_ref: bool = True) -> int:
        """Apply the variants in a VCF file as edits, in reference coordinates.

        Each record becomes a ``replace`` of ``REF`` by ``ALT`` at ``POS``. Variants on each
        chromosome are applied from the 3' end back, so a variant's ``POS`` always lands at the
        right place whatever earlier (upstream) variants did. ``CHROM`` is matched against chromosome
        names and aliases. Multi-allelic records use the first ``ALT`` (with a warning). With
        ``check_ref`` the ``REF`` bases are verified against the sequence. Returns variants applied.

        This is the inverse of :meth:`to_vcf`: ``gf.to_vcf(p)`` then ``fresh.apply_vcf(p)`` on the
        same reference reproduces ``gf``'s sequences.
        """
        alias = {**self._alias_map(), **{n: n for n in self._chroms}}
        variants: dict[str, list[tuple[int, str, str, str]]] = {}
        unknown: set[str] = set()
        multiallelic = 0
        for line in _read_text(Path(path)).splitlines():
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            chrom_name, pos_s, _id, ref, alt = parts[:5]
            name = alias.get(chrom_name)
            if name is None:
                unknown.add(chrom_name)
                continue
            if alt in (".", "", "*"):
                continue
            if "," in alt:
                multiallelic += 1
                alt = alt.split(",")[0]
            variants.setdefault(name, []).append((int(pos_s) - 1, _id, ref.upper(), alt.upper()))
        if unknown:
            msg = f"VCF has variants on sequences not in this GeneFrame: {sorted(unknown)}"
            if on_unknown == "error":
                raise KeyError(msg)
            if on_unknown == "warn":
                warnings.warn(msg, stacklevel=2)
        if multiallelic:
            warnings.warn(f"{multiallelic} multi-allelic records: used the first ALT of each", stacklevel=2)
        applied = 0
        for name, recs in variants.items():
            chrom = self[name]
            for pos0, _id, ref, alt in sorted(recs, key=lambda r: r[0], reverse=True):
                if pos0 < 0 or pos0 + len(ref) > len(chrom):
                    raise ValueError(f"{name}: variant at 1-based {pos0 + 1} runs past the sequence")
                expect = ref if check_ref and ref else None
                chrom.replace(pos0, pos0 + len(ref), alt, expect=expect, method="VCF", reason=f"variant {_id}")
                applied += 1
        return applied

    def knockout(self, feature: str, **meta: Any) -> int:
        """Delete a whole feature (e.g. a gene) from its chromosome. Returns the edit id."""
        f = self.locate(feature)
        if f["end"] <= f["start"]:
            raise ValueError(f"{feature} is already deleted")
        meta.setdefault("reason", f"knockout of {feature}")
        return self[f["chrom"]].delete(f["start"], f["end"], **meta)

    # -------------------------------------------------------------- the edit engine
    def _edit(
        self, chrom: Chromosome, op: str, start: int, end: int, alt: bytes, expect, meta, copy=None
    ) -> int:
        """Apply and log one edit. ``copy=(source_chromosome, start, end, reverse_complement)``
        inserts by sharing the source's memory instead of copying ``alt`` into the chromosome."""
        unknown = set(meta) - {"method", "reason", "author", "tags"}
        if unknown:
            raise TypeError(f"unexpected edit label(s) {sorted(unknown)}; use method, reason, author, tags")
        tags = meta.get("tags") or []
        if isinstance(tags, str) or not all(isinstance(t, str) for t in tags):
            raise ValueError("tags must be a list of strings")
        chrom._check_span(start, end)
        table = chrom._pieces()
        current = table.slice(start, end)
        if expect is not None and current.upper() != _as_bytes(expect, "expect").upper():
            raise ValueError(
                f"{chrom.name}:{start}-{end} holds {current.decode()!r}, not {expect!r}; edit refused"
            )
        ref_span = table.reference_span(start, end)
        anchor = None
        if ref_span is not None:
            rs, re_ = ref_span
            anchor = table.original_slice(rs - 1, rs) if rs > 0 else table.original_slice(re_, re_ + 1)
        alt_len = len(alt) if copy is None else copy[2] - copy[1]
        hit: list[str] = []
        parts = self._current_parts() if self._features.height else {}
        if chrom.name in parts:
            parts[chrom.name], hit = _shift(parts[chrom.name], op, start, end, alt_len)
        if copy is None:
            table.replace(start, end, alt)
            source = None
        else:  # shares memory; the log keeps a zero-copy snapshot of the inserted bases
            src, a, b, rc = copy
            alt = table.copy_from(src._pieces(), a, b, start, rc)
            source = f"{src.name}:{a}-{b}({'-' if rc else '+'})"
        from ferroseq.geneframe.labels import _now

        rec = {
            "edit_id": self._next_id,
            "chrom": chrom.name,
            "op": op,
            "start": start,
            "end": end,
            "ref": current,  # bytes in memory; strings in the edits table and on disk
            "alt": alt,
            "length_change": alt_len - (end - start),
            "ref_chrom": chrom.labels.ref_name,
            "ref_start": None if ref_span is None else ref_span[0],
            "ref_end": None if ref_span is None else ref_span[1],
            "ref_anchor": anchor.decode("ascii") if anchor else None,
            "features": hit,
            "method": meta.get("method"),
            "reason": meta.get("reason"),
            "author": meta.get("author", self.labels.created_by),
            "timestamp": _now(),
            "tags": list(tags),
            "source": source,
        }
        self._log.append(rec)
        self._next_id += 1
        return rec["edit_id"]

    def apply_edits(self, edits: pl.DataFrame) -> list[int]:
        """Apply a table of edits in order: columns ``chrom``, ``op``, ``start``, ``end``, ``alt``
        (and optionally ``method``, ``reason``, ``author``, ``tags``). Returns the edit ids."""
        ids = []
        for row in edits.iter_rows(named=True):
            c, op = self[row["chrom"]], row["op"]
            meta = {k: row[k] for k in ("method", "reason", "author", "tags") if row.get(k) is not None}
            if op == "substitute":
                ids.append(c.substitute(row["start"], row["alt"], **meta))
            elif op == "insert":
                ids.append(c.insert(row["start"], row["alt"], **meta))
            elif op == "delete":
                ids.append(c.delete(row["start"], row["end"], **meta))
            elif op == "replace":
                ids.append(c.replace(row["start"], row["end"], row["alt"], **meta))
            elif op == "invert":
                ids.append(c.invert(row["start"], row["end"], **meta))
            else:
                raise ValueError(f"unknown op {op!r}; choose from {list(EDIT_OPS)}")
        return ids

    def undo(self, n: int = 1) -> list[dict[str, Any]]:
        """Undo the last ``n`` edits (newest first). Returns the removed log entries."""
        if n > len(self._log):
            raise ValueError(f"only {len(self._log)} edits to undo")
        undone = []
        for _ in range(n):
            chrom = self._chroms[self._log[-1]["chrom"]]
            table = chrom._pieces()  # load before the log changes
            r = self._log.pop()
            if chrom._baked > chrom.n_edits:  # undid an edit already in the stored file
                chrom._loader, chrom._baked = None, 0  # memory-only until saved again
            table.replace(r["start"], r["start"] + len(r["alt"]), r["ref"])
            undone.append(_public(r))
        self._current = None
        return undone

    # -------------------------------------------------------------- checks
    def validate(self) -> None:
        """Check every label against the label structure; raises ValueError on the first problem."""
        self.labels.validate()
        seen: dict[str, str] = {}
        for c in self:
            c.labels.validate()
            for a in c.labels.aliases:
                if a in self._chroms and a != c.name:
                    raise ValueError(f"alias {a!r} of {c.name} is another chromosome's name")
                if seen.setdefault(a, c.name) != c.name:
                    raise ValueError(f"alias {a!r} is used by both {seen[a]} and {c.name}")

    def verify(self) -> dict[str, bool]:
        """Rewind each edited chromosome's log and check it reproduces the reference (md5).
        Loads every chromosome that has edits. Returns ``{name: ok}``."""
        out = {}
        for c in self:
            if not c.n_edits:
                continue
            c.load()
            if c.reference_md5 is None:
                c.reference_md5 = hashlib.md5(c._pieces().original).hexdigest()
            rewound = PieceTable(c._pieces().to_bytes())
            for r in reversed([r for r in self._log if r["chrom"] == c.name]):
                rewound.replace(r["start"], r["start"] + len(r["alt"]), r["ref"])
            out[c.name] = hashlib.md5(rewound.to_bytes()).hexdigest() == c.reference_md5
        return out

    # -------------------------------------------------------------- saving / exporting
    def write(self, path: PathLike, *, overwrite: bool = False) -> Path:
        """Save as a ``.gframe`` directory of standard files::

            manifest.json      labels of the GeneFrame and every chromosome, checksums, format version
            sequences.fa       current sequences (plain FASTA, 60 bp lines) + sequences.fa.fai index
            features.parquet   annotations in reference coordinates
            edits.parquet      the full edit log

        Reading it back is lazy (see :func:`read_geneframe`), and the edit log can always be
        rewound to recover the original reference.
        """
        self.validate()
        path = Path(path)
        if path.exists() and not overwrite:
            raise FileExistsError(f"{path} exists; pass overwrite=True")
        tmp = Path(tempfile.mkdtemp(prefix=".gframe-", dir=path.parent))
        try:
            chrom_entries = []
            fai_lines = []
            with open(tmp / "sequences.fa", "wb") as fa:
                offset = 0
                for c in self:
                    if c.is_loaded or c._baked != c.n_edits:
                        seq = c._pieces().to_bytes()
                    else:  # stored bytes are already current: stream them without loading
                        seq = c._loader()  # type: ignore[misc]
                    if c.reference_md5 is None:
                        orig = c._pieces().original if c.is_loaded else seq
                        c.reference_md5 = hashlib.md5(orig).hexdigest()
                    header = f">{c.name}\n".encode()
                    body = b"\n".join(seq[i : i + _LINE] for i in range(0, len(seq), _LINE))
                    fa.write(header)
                    fa.write(body)
                    fa.write(b"\n")
                    offset += len(header)
                    fai_lines.append(f"{c.name}\t{len(seq)}\t{offset}\t{_LINE}\t{_LINE + 1}")
                    offset += len(body) + 1
                    chrom_entries.append(
                        {
                            **c.labels.to_dict(),
                            "length": len(seq),
                            "md5": hashlib.md5(seq).hexdigest(),
                            "reference_length": c.reference_length,
                            "reference_md5": c.reference_md5,
                        }
                    )
            (tmp / "sequences.fa.fai").write_text("\n".join(fai_lines) + "\n")
            self._features.write_parquet(tmp / "features.parquet")
            self.edits.write_parquet(tmp / "edits.parquet")
            from ferroseq import __version__

            manifest = {
                "format": FORMAT_NAME,
                "format_version": FORMAT_VERSION,
                "written_by": f"ferroseq {__version__}",
                "coordinates": "0-based, half-open",
                "labels": self.labels.to_dict(),
                "chromosomes": chrom_entries,
                "counts": {
                    "chromosomes": len(self),
                    "bases": sum(e["length"] for e in chrom_entries),
                    "features": self._features.height,
                    "edits": len(self._log),
                },
                "files": {
                    "sequences": "sequences.fa",
                    "features": "features.parquet",
                    "edits": "edits.parquet",
                },
            }
            (tmp / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
            if path.exists():
                shutil.rmtree(path)
            os.replace(tmp, path)
        except BaseException:
            shutil.rmtree(tmp, ignore_errors=True)
            raise
        # re-point lazy chromosomes at the new files so the old ones can be deleted safely
        index = {n: (ln, s, e) for n, ln, s, e in _read_fai(path / "sequences.fa") or []}
        for c in self:
            ln, s, e = index[c.name]
            c._loader = _stored_loader(path / "sequences.fa", s, e, ln)
            c._baked = c.n_edits
            c._reference_length = None
        return path

    def to_fasta(self, path: PathLike, *, names: Optional[list[str]] = None, line_width: Optional[int] = 60) -> int:
        """Write the current (edited) sequences as FASTA (``.gz`` compresses). Returns records written."""
        from ferroseq._internal import FastxWriter

        p = os.fspath(path)
        with FastxWriter(p, False, line_width, p.endswith(".gz")) as w:
            for name_ in names or self.names:  # one chromosome in memory at a time
                w.write(self.to_polars([name_]), "id", "sequence", None, None)
            return w.written

    def to_gff(self, path: PathLike, *, include_deleted: bool = False) -> int:
        """Write annotations in current coordinates as GFF3 (with ``status`` and reference
        coordinates as attributes). Returns the number of features written."""
        f = self.features
        if not include_deleted:
            f = f.filter(pl.col("status") != "deleted")

        def attr(key: str, col: str) -> pl.Expr:
            return pl.when(pl.col(col).is_not_null()).then(pl.lit(f"{key}=") + pl.col(col).cast(pl.String))

        out = f.select(
            pl.col("chrom"),
            pl.col("source").fill_null("ferroseq"),
            pl.col("type").fill_null("region"),
            (pl.col("start") + 1).cast(pl.String),
            pl.col("end").cast(pl.String),
            pl.lit(".").alias("score"),
            pl.col("strand"),
            pl.col("phase").fill_null("."),
            pl.concat_str(
                [attr("ID", "id"), attr("Name", "name"), attr("Parent", "parent"), attr("biotype", "biotype"),
                 attr("status", "status"), attr("ref_start", "ref_start"), attr("ref_end", "ref_end")],
                separator=";", ignore_nulls=True,
            ).alias("attributes"),
        )  # fmt: skip
        with open(path, "w") as fh:
            fh.write("##gff-version 3\n")
            for c in self:
                fh.write(f"##sequence-region {c.name} 1 {len(c)}\n")
            buf = io.StringIO()
            out.write_csv(buf, separator="\t", include_header=False, quote_style="never")
            fh.write(buf.getvalue())
        return out.height

    def to_vcf(self, path: PathLike) -> int:
        """Write the edits as a VCF against the reference (one record per edit; POS is 1-based).

        Edits stacked on top of an earlier edit have no reference position and are left out
        (with a warning); the edit log keeps the full history. Returns the number of records.
        """
        from ferroseq import __version__

        lab = self.labels
        recs, skipped = [], 0
        for r in self._log:
            if r["ref_start"] is None:
                skipped += 1
                continue
            ref, alt, rs = r["ref"].decode("ascii"), _b(r["alt"]).decode("ascii"), r["ref_start"]
            if len(ref) == len(alt) and ref:
                pos, vref, valt = rs + 1, ref, alt
            elif r["ref_anchor"] is None:
                skipped += 1
                continue
            elif rs > 0:
                pos, vref, valt = rs, r["ref_anchor"] + ref, r["ref_anchor"] + alt
            else:
                pos, vref, valt = 1, ref + r["ref_anchor"], alt + r["ref_anchor"]
            chrom = self._chroms.get(r["chrom"])
            info = [f"OP={r['op']}", f"EDIT={r['edit_id']}", f"SRC={r['chrom']}"]
            if chrom is not None and chrom.labels.haplotype is not None:
                info.append(f"HAP={chrom.labels.haplotype}")
            if r["features"]:
                info.append("FEATURES=" + ",".join(_vcf_escape(x) for x in r["features"]))
            if r["method"]:
                info.append("METHOD=" + _vcf_escape(r["method"]))
            recs.append((r["ref_chrom"], pos, f"e{r['edit_id']}", vref.upper(), valt.upper(), ";".join(info)))
        if skipped:
            warnings.warn(f"{skipped} edits stacked on earlier edits have no reference position; left out of the VCF",
                          stacklevel=2)  # fmt: skip
        order = {c.labels.ref_name: i for i, c in reversed(list(enumerate(self)))}
        recs.sort(key=lambda x: (order.get(x[0], 1 << 30), x[1]))
        contigs: dict[str, int] = {}
        for c in self:
            contigs.setdefault(c.labels.ref_name, c.reference_length)
        with open(path, "w") as fh:
            fh.write("##fileformat=VCFv4.3\n")
            fh.write(f"##source=ferroseq-{__version__} GeneFrame {lab.name}\n")
            if lab.assembly or lab.assembly_accession:
                fh.write(f"##reference={lab.assembly_accession or lab.assembly}\n")
            fh.write(f"##species=\"{lab.species}\"\n")
            for name_, length in contigs.items():
                fh.write(f"##contig=<ID={name_},length={length}>\n")
            for line in (
                '##INFO=<ID=OP,Number=1,Type=String,Description="GeneFrame edit operation">',
                '##INFO=<ID=EDIT,Number=1,Type=Integer,Description="GeneFrame edit id">',
                '##INFO=<ID=SRC,Number=1,Type=String,Description="GeneFrame chromosome edited">',
                '##INFO=<ID=HAP,Number=1,Type=Integer,Description="Haplotype of the edited chromosome">',
                '##INFO=<ID=FEATURES,Number=.,Type=String,Description="Features the edit touched">',
                '##INFO=<ID=METHOD,Number=1,Type=String,Description="Editing method">',
            ):
                fh.write(line + "\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for chrom_, pos, id_, ref, alt, info in recs:
                fh.write(f"{chrom_}\t{pos}\t{id_}\t{ref}\t{alt}\t.\tPASS\t{info}\n")
        return len(recs)


def _public(r: Mapping[str, Any]) -> dict[str, Any]:
    """A log record with its sequences as strings."""
    return {**r, "ref": r["ref"].decode("ascii"), "alt": _b(r["alt"]).decode("ascii")}


def _b(seq: Union[bytes, Segment]) -> bytes:
    """Log sequences are bytes, or zero-copy Segments for copies."""
    return seq if isinstance(seq, bytes) else seq.to_bytes()


def _vcf_escape(s: str) -> str:
    return re.sub(r"[;,=\s]", "_", s)


def _stored_loader(path: Path, start: int, end: int, length: int) -> Callable[[], bytes]:
    return _block_loader(path, start, end, length)


# ===================================================================== feature coordinate update
def _shift_features(cur: pl.DataFrame, r: Mapping[str, Any]) -> pl.DataFrame:
    """Move one chromosome's feature coordinates through one edit and update their status."""
    return _shift(cur, r["op"], r["start"], r["end"], len(r["alt"]))[0]


def _shift(cur: pl.DataFrame, op: str, s: int, e: int, L: int) -> tuple[pl.DataFrame, list[str]]:
    """One edit applied to one chromosome's features, as a single Polars query.

    Returns the updated features and the labels (name, else id, else type) of those it touched.
    All expressions in one ``with_columns`` see the *old* coordinates.
    """
    delta = L - (e - s)
    st, en, status, strand = pl.col("start"), pl.col("end"), pl.col("status"), pl.col("strand")
    if op == "invert":
        inside = (st >= s) & (en <= e)
        hit = (st < e) & (en > s)
        new_st = pl.when(inside).then(s + e - en).otherwise(st)
        new_en = pl.when(inside).then(s + e - st).otherwise(en)
        new_strand = pl.when(inside).then(strand.replace({"+": "-", "-": "+"})).otherwise(strand)
        new_status = pl.when(hit & (status == "intact")).then(pl.lit("edited")).otherwise(status)
    else:
        hit = (st < s) & (en > s) if s == e else (st < e) & (en > s)
        # before the edit: unchanged; after it: shifted; inside it: clipped to the new bases
        new_st = pl.when(st >= e).then(st + delta).when(st >= s).then(st.clip(upper_bound=s + L)).otherwise(st)
        new_en = pl.when(en >= e).then(en + delta).when(en > s).then(en.clip(upper_bound=s + L)).otherwise(en)
        new_strand = strand
        new_status = (
            pl.when(hit & (new_en <= new_st)).then(pl.lit("deleted"))
            .when(hit & (status == "intact")).then(pl.lit("edited"))
            .otherwise(status)
        )  # fmt: skip
    hit_mask = cur.select(hit).to_series()
    if not hit_mask.any():  # common case: only coordinates after the edit move
        if not delta:
            return cur, []
        after = st >= e  # untouched features are either wholly before or wholly after the edit
        return cur.with_columns(
            start=pl.when(after).then(st + delta).otherwise(st),
            end=pl.when(after).then(en + delta).otherwise(en),
        ), []
    out = cur.with_columns(start=new_st, end=new_en, strand=new_strand, status=new_status)
    touched = cur.filter(hit_mask).select(pl.coalesce("name", "id", "type")).to_series()
    return out, touched.unique(maintain_order=True).to_list()


# ===================================================================== GFF3 reading
def read_gff(path: PathLike) -> pl.DataFrame:
    """Read a GFF3 file into ferroseq's feature columns (0-based, half-open coordinates)."""
    p = Path(path)
    raw = gzip.open(p, "rb").read() if _is_gzip(p) else p.read_bytes()
    cut = raw.find(b"\n##FASTA")
    if cut >= 0:
        raw = raw[: cut + 1]
    names = ["chrom", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
    df = pl.read_csv(
        io.BytesIO(raw),
        separator="\t",
        has_header=False,
        comment_prefix="#",
        quote_char=None,
        new_columns=names,
        schema_overrides={n: pl.String for n in names},
    )

    def attr(*keys: str) -> pl.Expr:
        return pl.coalesce(
            [pl.col("attributes").str.extract(rf"(?:^|;)\s*{k}=([^;]*)") for k in keys]
        ).str.replace_all("%2C", ",").str.replace_all("%3B", ";").str.replace_all("%3D", "=")

    return df.select(
        "chrom",
        (pl.col("start").cast(pl.Int64) - 1).alias("start"),
        pl.col("end").cast(pl.Int64),
        pl.col("strand").replace({"?": "."}),
        "type",
        attr("ID").alias("id"),
        attr("Name", "gene_name", "gene").alias("name"),
        attr("biotype", "gene_biotype", "gene_type", "transcript_biotype").alias("biotype"),
        attr("Parent").alias("parent"),
        pl.col("phase"),
        pl.col("source"),
    )


# ===================================================================== reading a saved GeneFrame
def read_geneframe(path: PathLike) -> GeneFrame:
    """Open a saved ``.gframe`` directory. Chromosomes load lazily, edits and labels come back."""
    path = Path(path)
    manifest = json.loads((path / "manifest.json").read_text())
    if manifest.get("format") != FORMAT_NAME:
        raise ValueError(f"{path} is not a GeneFrame (format {manifest.get('format')!r})")
    major = str(manifest.get("format_version", "0")).split(".")[0]
    if major != FORMAT_VERSION.split(".")[0]:
        raise ValueError(f"GeneFrame format {manifest['format_version']} is not supported by this ferroseq")
    gf = GeneFrame(GeneFrameLabels.from_dict(manifest["labels"]))
    files = manifest["files"]
    fasta = path / files["sequences"]
    index = {n: (ln, s, e) for n, ln, s, e in _read_fai(fasta) or []}
    if not index:
        index = {n: (ln, s, e) for n, _, ln, s, e in _scan_fasta(fasta)}
    edits = pl.read_parquet(path / files["edits"])
    gf._log = [
        {**r, "ref": r["ref"].encode("ascii"), "alt": r["alt"].encode("ascii"), "source": r.get("source")}
        for r in edits.to_dicts()
    ]
    gf._next_id = (max(r["edit_id"] for r in gf._log) + 1) if gf._log else 1
    for entry in manifest["chromosomes"]:
        entry = dict(entry)
        length, ref_md5, ref_len = entry.pop("length"), entry.pop("reference_md5", None), entry.pop("reference_length", None)
        entry.pop("md5", None)
        name = entry.pop("name")
        ln, s, e = index[name]
        if ln != length:
            raise ValueError(f"{name}: manifest says {length} bp but sequences.fa has {ln}")
        baked = sum(1 for r in gf._log if r["chrom"] == name)
        gf._add_lazy(name, None, ln, _stored_loader(fasta, s, e, ln), entry, ref_md5, ref_len, baked)
    gf._features = pl.read_parquet(path / files["features"]).select(
        [pl.col(c).cast(t) for c, t in _FEATURE_BASE.items()]
    )
    return gf
