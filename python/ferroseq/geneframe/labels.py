"""The GeneFrame label structure: the metadata every GeneFrame, chromosome, feature and edit carries.

Labels are plain dataclasses so they are easy to fill in, inspect and change::

    gf.labels.strain = "C57BL/6J"
    gf["chrX"].labels.role = "sex"
    gf.validate()                      # checks every label against the vocabularies below

They are stored in ``manifest.json`` inside a saved GeneFrame. The same structure is published as
a JSON Schema (``ferroseq/geneframe/geneframe.schema.json``) so other languages can read and check it.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field, fields
from datetime import datetime, timezone
from typing import Any, Optional

FORMAT_NAME = "ferroseq.geneframe"
FORMAT_VERSION = "1.0"

#: What a sequence is within the genome.
CHROMOSOME_ROLES = (
    "autosome",
    "sex",  # X, Y, Z, W
    "mitochondrial",
    "plastid",  # chloroplast etc.
    "unlocalized",  # known chromosome, unknown position (e.g. chr1_xxx_random)
    "unplaced",  # unknown chromosome (e.g. chrUn_xxx)
    "plasmid",
    "other",
)
TOPOLOGIES = ("linear", "circular")
SEXES = ("female", "male", "hermaphrodite", "mixed", "unknown", "not applicable")
EDIT_OPS = ("substitute", "insert", "delete", "replace", "invert")
FEATURE_STATUSES = ("intact", "edited", "deleted")
STRANDS = ("+", "-", ".")

_ACCESSION = re.compile(r"^GC[AF]_\d{9}\.\d+$")  # NCBI assembly accession
_SEQ_NAME = re.compile(r"^[!-~]+$")  # printable, no whitespace (valid FASTA id / VCF CHROM)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _choice(value: Any, choices: tuple, what: str) -> None:
    if value not in choices:
        raise ValueError(f"{what} must be one of {list(choices)}, got {value!r}")


def _str_list(value: Any, what: str) -> None:
    if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
        raise ValueError(f"{what} must be a list of strings")


class _Labels:
    def to_dict(self) -> dict[str, Any]:
        return asdict(self)  # type: ignore[call-overload]

    @classmethod
    def from_dict(cls, data: dict[str, Any]):
        """Build from a dict. Keys this version doesn't know go into ``extra`` (forward-compatible)."""
        known = {f.name for f in fields(cls)}  # type: ignore[arg-type]
        kwargs = {k: v for k, v in data.items() if k in known}
        unknown = {k: v for k, v in data.items() if k not in known}
        if unknown:
            kwargs["extra"] = {**kwargs.get("extra", {}), **unknown}
        return cls(**kwargs)


@dataclass
class GeneFrameLabels(_Labels):
    """Labels for a whole GeneFrame: which organism, which individual, which reference."""

    name: str
    """Short identifier for this GeneFrame, e.g. ``"mouse_Tyr_ko_line3"``."""
    species: str
    """Scientific name, e.g. ``"Mus musculus"``."""
    common_name: Optional[str] = None
    taxon_id: Optional[int] = None
    """NCBI Taxonomy ID (mouse 10090, human 9606, zebrafish 7955)."""
    strain: Optional[str] = None
    """Strain, breed, line or cultivar."""
    sample_id: Optional[str] = None
    """The individual or specimen this genome describes."""
    sex: str = "unknown"
    ploidy: int = 2
    assembly: Optional[str] = None
    """Reference assembly name, e.g. ``"GRCm39"``."""
    assembly_accession: Optional[str] = None
    """NCBI assembly accession, e.g. ``"GCF_000001635.27"``."""
    reference_source: Optional[str] = None
    """Where the reference came from (URL or path)."""
    description: Optional[str] = None
    created_by: Optional[str] = None
    """Person or group responsible; also the default author of edits."""
    created: str = field(default_factory=_now)
    tags: list[str] = field(default_factory=list)
    extra: dict[str, Any] = field(default_factory=dict)
    """Anything else, as JSON-compatible values."""

    def validate(self) -> None:
        if not self.name or not isinstance(self.name, str):
            raise ValueError("labels.name must be a non-empty string")
        if not self.species or not isinstance(self.species, str):
            raise ValueError("labels.species must be a non-empty string (scientific name)")
        if self.taxon_id is not None and (not isinstance(self.taxon_id, int) or self.taxon_id <= 0):
            raise ValueError("labels.taxon_id must be a positive integer (NCBI Taxonomy ID)")
        _choice(self.sex, SEXES, "labels.sex")
        if not isinstance(self.ploidy, int) or self.ploidy < 1:
            raise ValueError("labels.ploidy must be a positive integer")
        if self.assembly_accession is not None and not _ACCESSION.match(self.assembly_accession):
            raise ValueError(
                f"labels.assembly_accession {self.assembly_accession!r} is not an NCBI assembly "
                "accession (GCA_/GCF_ + 9 digits + .version)"
            )
        _str_list(self.tags, "labels.tags")
        if not isinstance(self.extra, dict):
            raise ValueError("labels.extra must be a dict")


@dataclass
class ChromosomeLabels(_Labels):
    """Labels for one chromosome (or scaffold, contig, organelle genome)."""

    name: str
    """Name used in this GeneFrame (FASTA id)."""
    role: str = "autosome"
    topology: str = "linear"
    copy_number: Optional[int] = None
    """Copies per cell in this individual (e.g. chrX in a male mammal: 1)."""
    haplotype: Optional[int] = None
    """For phased genomes: which homologue this is (1, 2, ...)."""
    reference_name: Optional[str] = None
    """Name of the matching sequence in the reference (VCF CHROM). Defaults to ``name``."""
    accession: Optional[str] = None
    """Sequence accession, e.g. RefSeq ``"NC_000067.7"``."""
    aliases: list[str] = field(default_factory=list)
    """Other names, e.g. ``["1", "NC_000067.7"]``; used to match GFF/VCF files."""
    description: Optional[str] = None
    tags: list[str] = field(default_factory=list)
    extra: dict[str, Any] = field(default_factory=dict)

    @property
    def ref_name(self) -> str:
        return self.reference_name or self.name

    def validate(self) -> None:
        if not isinstance(self.name, str) or not _SEQ_NAME.match(self.name):
            raise ValueError(f"chromosome name {self.name!r} must be printable with no spaces")
        _choice(self.role, CHROMOSOME_ROLES, f"{self.name}: role")
        _choice(self.topology, TOPOLOGIES, f"{self.name}: topology")
        for attr in ("copy_number", "haplotype"):
            v = getattr(self, attr)
            if v is not None and (not isinstance(v, int) or v < 0 or (attr == "haplotype" and v == 0)):
                raise ValueError(f"{self.name}: {attr} must be a positive integer or None")
        if self.reference_name is not None and not _SEQ_NAME.match(self.reference_name):
            raise ValueError(f"{self.name}: reference_name must be printable with no spaces")
        _str_list(self.aliases, f"{self.name}: aliases")
        _str_list(self.tags, f"{self.name}: tags")


_MITO = re.compile(r"^(chr)?(m|mt|mito|mitochondrion|chrm)$", re.I)
_PLASTID = re.compile(r"^(chr)?(pt|cp|chloroplast|plastid)$", re.I)
_SEX = re.compile(r"^(chr)?[XYZW]$", re.I)
_NUMBERED = re.compile(r"^(chr)?(\d+[A-Za-z]?|[IVXL]+)$", re.I)


def guess_role(name: str) -> str:
    """Guess a chromosome's role from common naming conventions (UCSC, Ensembl, NCBI)."""
    if _MITO.match(name):
        return "mitochondrial"
    if _PLASTID.match(name):
        return "plastid"
    if _SEX.match(name):
        return "sex"
    if name.lower().startswith("chrun") or name.lower().startswith("un_"):
        return "unplaced"
    if name.endswith("_random"):
        return "unlocalized"
    if _NUMBERED.match(name):
        return "autosome"
    return "other"


def default_chromosome_labels(name: str) -> ChromosomeLabels:
    role = guess_role(name)
    return ChromosomeLabels(
        name=name,
        role=role,
        topology="circular" if role in ("mitochondrial", "plastid", "plasmid") else "linear",
    )


#: Columns of ``GeneFrame.features`` (feature labels). Coordinates are 0-based, half-open.
FEATURE_SCHEMA = {
    "chrom": "String",
    "start": "Int64",  # current coordinates (after edits)
    "end": "Int64",
    "strand": "String",  # + - .
    "type": "String",  # gene, mRNA, exon, CDS, ...
    "id": "String",
    "name": "String",
    "biotype": "String",
    "parent": "String",
    "phase": "String",
    "source": "String",
    "status": "String",  # intact | edited | deleted
    "ref_start": "Int64",  # coordinates in the reference
    "ref_end": "Int64",
}

#: Columns of ``GeneFrame.edits`` (edit labels: the change log).
EDIT_SCHEMA = {
    "edit_id": "Int64",
    "chrom": "String",
    "op": "String",  # substitute | insert | delete | replace | invert
    "start": "Int64",  # 0-based half-open, coordinates at the time of the edit
    "end": "Int64",
    "ref": "String",  # bases removed
    "alt": "String",  # bases inserted
    "length_change": "Int64",
    "ref_chrom": "String",
    "ref_start": "Int64",  # same span in reference coordinates (null if on top of an earlier edit)
    "ref_end": "Int64",
    "ref_anchor": "String",  # reference base next to the span, for VCF indels
    "features": "List[String]",  # features the edit touched
    "method": "String",  # e.g. "CRISPR-Cas9", "base editor", "in silico"
    "reason": "String",
    "author": "String",
    "timestamp": "String",
    "tags": "List[String]",
    "source": "String",  # for copies: where the inserted bases came from, e.g. "chr1:100-200(+)"
}
