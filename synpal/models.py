"""Data models for the BioCyc re-analysis synteny pipeline.

These are plain dataclasses (standard library only) describing the minimal
information needed to do real, coordinate-based synteny analysis of metabolic
pathways across BioCyc PGDBs:

* :class:`GeneCoord`  -- a gene's chromosomal location (replicon, lo, hi, strand).
* :class:`PathwayGene`-- a pathway member gene, optionally resolved to a coord.
* :class:`Pathway`    -- a metabolic pathway and its ordered member genes.
* :class:`PGDB`       -- everything parsed from a single PGDB directory.

Coordinate convention: ``lo`` is always the smaller genomic position and ``hi``
the larger, regardless of strand. ``strand`` is ``'+'`` or ``'-'``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional


@dataclass
class GeneCoord:
    """Chromosomal coordinates for a single gene.

    ``lo`` <= ``hi`` always; strand carries the directionality. ``replicon`` is
    the organism-specific replicon id (e.g. ``COLI-K12``, ``CHROMOSOME-1``) and
    may be ``None`` for genes that could not be placed on a replicon.
    """

    uid: str
    symbol: str
    replicon: Optional[str]
    lo: int
    hi: int
    strand: str  # '+' or '-'
    interrupted: bool = False


@dataclass
class PathwayGene:
    """A member gene of a pathway.

    ``name`` is the gene symbol as listed in ``pathways.col``; ``uid`` is the
    BioCyc gene UNIQUE-ID it is positionally paired with. ``coord`` is ``None``
    until the pathway is mapped against a gene index.
    """

    name: str
    uid: str
    coord: Optional[GeneCoord] = None


@dataclass
class Pathway:
    """A metabolic pathway: its id, HTML-stripped name, and ordered genes."""

    pathway_id: str
    name: str
    genes: list[PathwayGene] = field(default_factory=list)


@dataclass
class PGDB:
    """Everything parsed from one PGDB directory.

    ``gene_index`` is keyed by gene UNIQUE-ID; ``symbol_index`` maps a gene
    symbol to its UNIQUE-ID (used as a fallback when a pathway references a
    gene by symbol only).
    """

    pgdb_dir: str
    organism: str
    replicons: set[str]
    gene_index: dict[str, GeneCoord]
    symbol_index: dict[str, str]
    pathways: list[Pathway]
