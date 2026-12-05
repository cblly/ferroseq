"""GeneFrames: whole genomes, chromosome by chromosome, with labels, annotations and logged edits.

See :class:`GeneFrame` and the label structure in :mod:`ferroseq.geneframe.labels`.
"""

from ferroseq.geneframe.frame import Chromosome, GeneFrame, read_geneframe, read_gff, reverse_complement
from ferroseq.geneframe.labels import (
    CHROMOSOME_ROLES,
    EDIT_OPS,
    EDIT_SCHEMA,
    FEATURE_SCHEMA,
    FEATURE_STATUSES,
    FORMAT_NAME,
    FORMAT_VERSION,
    SEXES,
    TOPOLOGIES,
    ChromosomeLabels,
    GeneFrameLabels,
    guess_role,
)

__all__ = [
    "CHROMOSOME_ROLES", "EDIT_OPS", "EDIT_SCHEMA", "FEATURE_SCHEMA", "FEATURE_STATUSES",
    "FORMAT_NAME", "FORMAT_VERSION", "SEXES", "TOPOLOGIES", "Chromosome", "ChromosomeLabels",
    "GeneFrame", "GeneFrameLabels", "guess_role", "read_geneframe", "read_gff", "reverse_complement",
]  # fmt: skip
