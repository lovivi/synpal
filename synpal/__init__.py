"""SynPAL -- Synteny Informed Pathway Assembly and Layout toolkit.

A self-contained, standard-library-only Python package for (a) computing real
chromosomal synteny conservation of metabolic pathways across BioCyc PGDBs and
(b) turning a conserved gene cluster into a buildable synthetic construct
(FASTA/GFF/GenBank + a basic Gibson assembly scheme).

Programmatic API
----------------
* :func:`run_scan`      -- run the synteny conservation scan over a set of
  organisms (needs BioCyc PGDB data).
* :func:`design_pathway`-- run the full design pipeline for one pathway and
  write FASTA/GFF/GBK/primers.tsv + return a design report (needs BioCyc PGDB
  data). Accepts optional ``universe`` / ``recommended_order`` for multi-module
  T2/T3 designs.
* :func:`lookup_genes`  -- query a prebuilt ``synpal.db`` for the pathways /
  clusters containing one or more genes (works offline, no BioCyc data).
* :func:`tier_summary`  -- the design-readiness tier distribution of a
  ``synpal.db`` (works offline).

BioCyc-free (generic) input
---------------------------
The toolkit also runs on a user's own GTF/GFF annotation + genome FASTA + a
pathway gene-list file, with no BioCyc data:

* :func:`parse_gtf_genes`      -- parse a GTF/GFF3 annotation into gene coords.
* :func:`synpal.generic_io.parse_fasta` -- stream a genome FASTA into
  ``{replicon: sequence}`` (in :mod:`synpal.generic_io`).
* :func:`read_pathways_file`   -- read a pathway gene-list file.
* :func:`build_pgdb_from_inputs` / :func:`load_generic_organism` -- assemble an
  in-memory :class:`PGDB` the engine already understands.
* :func:`run_analysis_from_pgdbs` -- cross-species conservation over in-memory
  PGDBs. Register each PGDB + its genome on a :class:`DesignPipeline` via
  ``register_organism`` to design constructs from the user's FASTA. The
  ``synpal analyze`` CLI command wraps this whole workflow.

The lower-level building blocks (models, parser, synteny scoring, sequence
extraction, primers, the :class:`~synpal.design.DesignPipeline` class) are
re-exported below. The command-line interface lives in :mod:`synpal.cli`
(``synpal`` console script, or ``python -m synpal.cli``).
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Optional, Sequence, Union

from .models import GeneCoord, Pathway, PathwayGene, PGDB
from .parser import load_pgdb
from .synteny import (
    DATA_ROOT,
    DEFAULT_MAX_GAP,
    collect_pathway_data_from_pgdbs,
    compute_clusters,
    conservation_level,
    format_summary_txt,
    run_analysis,
    run_analysis_from_pgdbs,
)
from .generic_io import (
    build_pgdb_from_inputs,
    load_generic_organism,
    parse_gtf_genes,
    read_pathways_file,
)
from .sequence import (
    extract_cluster_with_flanking,
    extract_gene,
    iter_replicons,
    rev_comp,
)
from .primers import (
    PRIMER_LIMITATION,
    PRIMER_METHOD,
    build_fragment_primers,
    simple_tm,
)
from .design import DesignPipeline
from .db import TIER_RANK, database_meta, lookup_genes, tier_summary

__version__ = "0.1.0"

__all__ = [
    "__version__",
    # high-level API
    "run_scan",
    "design_pathway",
    "lookup_genes",
    "tier_summary",
    "database_meta",
    # building blocks
    "DesignPipeline",
    "GeneCoord",
    "Pathway",
    "PathwayGene",
    "PGDB",
    "load_pgdb",
    "run_analysis",
    "run_analysis_from_pgdbs",
    "collect_pathway_data_from_pgdbs",
    "format_summary_txt",
    "compute_clusters",
    "conservation_level",
    # generic (BioCyc-free) input
    "parse_gtf_genes",
    "read_pathways_file",
    "build_pgdb_from_inputs",
    "load_generic_organism",
    "extract_cluster_with_flanking",
    "extract_gene",
    "iter_replicons",
    "rev_comp",
    "PRIMER_METHOD",
    "PRIMER_LIMITATION",
    "build_fragment_primers",
    "simple_tm",
    "DATA_ROOT",
    "DEFAULT_MAX_GAP",
    "TIER_RANK",
]


def run_scan(
    organisms: Sequence[Union[str, dict]],
    data_root: Optional[Union[str, Path]] = None,
    max_gap: int = DEFAULT_MAX_GAP,
    seed: int = 42,
    outdir: Optional[Union[str, Path]] = None,
    verbose: bool = True,
    n_null: int = 200,
    n_mc: int = 500,
) -> dict:
    """Run the synteny-conservation scan over ``organisms``.

    Parameters
    ----------
    organisms:
        PGDB directory names (strings) under ``data_root``, or entry dicts with
        at least ``pgdb_dir`` (and optionally ``species_binomial`` /
        ``organism_name`` / ``domain`` / ``n_genes``).
    data_root:
        BioCyc PGDB source tree (defaults to :data:`DATA_ROOT`; read-only).
    max_gap:
        Intergenic gap (bp) for co-directional clustering (default 2000).
    seed, n_null, n_mc:
        Null-model reproducibility / sampling parameters.
    outdir:
        When given, write ``synteny_scan.json`` (full result) and
        ``synteny_summary.txt`` (human-readable headline) into this directory.

    Returns
    -------
    The analysis result dict (``config``/``organisms``/``summary``/``null_model``/
    ``pathways``/``top_conserved``/``case_studies``).
    """
    result = run_analysis(
        organisms,
        data_root=data_root if data_root is not None else DATA_ROOT,
        max_gap=max_gap,
        seed=seed,
        n_null=n_null,
        n_mc=n_mc,
        verbose=verbose,
    )
    if outdir is not None:
        out = Path(outdir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "synteny_scan.json").write_text(
            json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        (out / "synteny_summary.txt").write_text(
            format_summary_txt(result), encoding="utf-8"
        )
    return result


def design_pathway(
    pathway_id: str,
    organisms: Sequence[Union[str, dict]],
    data_root: Optional[Union[str, Path]] = None,
    outdir: Optional[Union[str, Path]] = None,
    name: Optional[str] = None,
    max_gap: int = DEFAULT_MAX_GAP,
    mode: str = "auto",
    universe: Optional[Sequence[str]] = None,
    recommended_order: Optional[Sequence[str]] = None,
) -> dict:
    """Design a construct for ``pathway_id`` and write FASTA/GFF/GBK/primers.tsv.

    Parameters
    ----------
    pathway_id:
        BioCyc pathway UNIQUE-ID (e.g. ``PWY0-1324``).
    organisms:
        PGDB directory names (or entry dicts) to source genes from.
    data_root:
        BioCyc PGDB source tree (defaults to :data:`DATA_ROOT`; read-only).
    outdir:
        Where to write ``<name>.fasta`` / ``.gff`` / ``.gbk`` / ``.primers.tsv``
        (defaults to ``./synpal_design_outputs``).
    name:
        Construct base name (defaults to ``<pathway_id>_<tier>``).
    max_gap:
        Intergenic gap (bp) for co-directional clustering (default 2000).
    mode:
        Strain-selection weight profile: ``auto`` / ``reference`` /
        ``completeness``.
    universe:
        Optional explicit target gene set (multi-module T2/T3 designs). When
        omitted, uses the recommended order if available, else all mapped
        symbols.
    recommended_order:
        Optional transcriptional order used for module ordering and (when
        ``universe`` is omitted) the default gene universe.

    Returns
    -------
    The design-report dict (tier, source organisms, modules, construct summary,
    primer method, output paths, conservation metrics).
    """
    pipeline = DesignPipeline(
        data_root=data_root if data_root is not None else DATA_ROOT,
        max_gap=max_gap,
    )
    uni = set(universe) if universe is not None else None
    rec = list(recommended_order) if recommended_order is not None else None
    return pipeline.design_pathway(
        pathway_id, organisms, outdir=outdir, mode=mode, name=name,
        universe=uni, recommended_order=rec,
    )
