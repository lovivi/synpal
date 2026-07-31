"""SynPAL DESIGN PIPELINE: turn a conserved gene cluster into a buildable construct.

This module closes the gap between *"a conserved cluster was detected"* (the v2
synteny engine) and *"here is synthesizable DNA"*:
real sequence with regulatory flanking, ordered into the recommended
transcriptional arrangement, with a (basic) Gibson assembly scheme and
FASTA/GFF/GenBank outputs.

Standard library only. It reuses, and does not reimplement, the existing pieces:

* ``synpal.parser.load_pgdb``              -- parse a PGDB into gene coords + pathways.
* ``synpal.synteny.compute_clusters``      -- co-directional clustering
  (same replicon + same strand + gap <= ``max_gap``; default 2000 bp).
* ``synpal.sequence``                      -- real DNA + ``[40, 800]`` bp flanking
  in transcriptional orientation.

Pipeline stages (methods of :class:`DesignPipeline`)
====================================================

1. ``collect_clusters(pathway_id, organism_set)``
   For each organism (given as a PGDB directory name under ``DATA_ROOT``), load
   the PGDB ONE AT A TIME (memory-safe), pull the pathway's mapped genes, and
   compute ALL co-directional clusters (not just the largest). Returns
   ``{organism: [cluster, ...]}`` where each cluster is a list of
   :class:`~synpal.models.GeneCoord` in chromosomal (ascending ``lo``) order,
   all sharing one replicon and one strand.

2. ``select_sources(pathway_id, clusters_by_org, mode)``
   STRAIN SELECTION. Score every organism-cluster as a sourcing candidate and
   rank them. Weighting (a clean Python port of the legacy R intent -- see
   ``WEIGHTS`` and the note below): cluster completeness, cluster size, an
   annotation-quality proxy (organism ``n_genes``), a reference/model-strain
   bonus, and a consensus-order-match bonus. Returns the ranked candidates and
   the chosen source.

3. ``heterologous_cover(pathway_id, clusters_by_org)``
   MINIMAL SPECIES COVER. Greedy set-cover over the target gene universe: pick
   the minimum set of ``(organism, cluster)`` modules whose union covers all
   target genes, preferring fewer species, then higher completeness / larger
   clusters, then reference strains. Reports the tier:
   ``T1`` single species + single module, ``T2`` single species + multiple
   modules, ``T3`` heterologous (>1 species), ``T4`` scattered (no cluster
   covers >= 2 target genes).

4. ``order_modules(modules, recommended_order)``
   Order the selected modules into the recommended transcriptional arrangement
   (from ``design_cases.json`` when available, else the dominant conserved order
   from the full scan, else by score).

5. ``build_construct(modules, recommended_order)``
   For each module, extract sequence + ``[40, 800]`` bp flanking via
   ``sequence_extractor`` (real DNA, transcriptional orientation) and assemble a
   construct: an ordered list of cassettes (``flank_up + genes + flank_down``),
   a basic Gibson assembly scheme (each cassette is one fragment; adjacent
   fragments share ~40 bp overlaps; simple end primers per fragment), the full
   construct sequence, and a gene feature list.

6. ``write_outputs(construct, outdir, name)``
   Write ``<name>.fasta``, ``<name>.gff`` (GFF3) and ``<name>.gbk`` (a minimal
   but structurally valid GenBank flat file). Returns the file paths.

7. ``design_pathway(pathway_id, organism_set, outdir)``
   Orchestrate 1-6 end to end and return a design-report dict.

Strain-selection weighting (port of the legacy intent)
======================================================
``archive/src/pathway_linkres_count_ready.R`` scores a sourcing strain as
``coverage_frequency + tiny_tiebreak``, then adds ``+300`` for every "common"
(well-used model) strain and ``+1000`` for the single top common strain, i.e.
*coverage dominates, with a strong reference-strain nudge on top*. We port that
intent as a normalised weighted sum over each candidate module::

    score = Wc*completeness + Ws*size_norm + Wq*quality_norm
            + Wr*reference + Wo*order_match        (default weights below)

* ``completeness`` = |cluster genes ∩ target universe| / |universe|  (the
  coverage-frequency analogue -- the dominant term).
* ``size_norm``    = cluster size / largest candidate cluster size.
* ``quality_norm`` = organism n_genes / max n_genes among candidates (annotation
  completeness proxy).
* ``reference``    = 1.0 for a well-known model/reference strain else 0.0 (the
  common-strain bonus; detected from ``selected_organisms.json`` when present,
  else a curated name-token list).
* ``order_match``  = Kendall concordance (0..1) between the cluster's native
  transcriptional gene order and the recommended consensus order, so sources
  whose native operon already reads the recommended way are preferred.

Default weights ``{completeness:.45, size:.15, quality:.10, reference:.15,
order:.15}`` (sum 1.0); ``mode`` selects alternative profiles (``reference``
boosts the reference term, ``completeness`` boosts coverage).

Honest limitations
==================
* Primer design uses ``synpal.primers`` (``wallace_heuristic_v1``): Wallace rule
  Tm = 2*(A+T)+4*(G+C) for short binding regions (default 18–25 bp, target
  58–62 °C), with Gibson overlaps preferred at 40 bp and scanned 40–60 bp for
  GC in 0.35–0.65. Full-primer Tm is approximate; there is no salt/NN model,
  no hairpin/dimer/misprime screening. Terminal fragments carry a placeholder
  GC clamp rather than a real vector-homology arm. Treat primers as a
  structural starting point — re-design with Primer3 before ordering.
* Within a co-directional module the NATIVE transcriptional gene order is
  preserved (reordering genes inside an operon would scramble their regulatory
  flanking). The recommended consensus order is used to (a) define the target
  gene universe, (b) order modules relative to each other, and (c) prefer source
  clusters whose native order already matches the consensus.
* Promoter/terminator features are PLACEHOLDERS spanning the native upstream /
  downstream flanks (which carry the real regulatory DNA); they are not
  predicted promoter/terminator sequences.
* Gene symbols are matched by name across organisms (same limitation as the
  synteny engine), so true orthology can be understated.
"""
from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .parser import load_pgdb
from .models import GeneCoord
from .synteny import compute_clusters

from .sequence import extract_cluster_with_flanking, iter_replicons
from .primers import (
    PRIMER_LIMITATION,
    PRIMER_METHOD,
    build_fragment_primers,
    pick_overlap_len,
    validate_overlap_chain,
)

__all__ = [
    "DesignPipeline",
    "Module",
    "DATA_ROOT",
    "DEFAULT_MAX_GAP",
    "GIBSON_OVERLAP",
    "PRIMER_BIND",
    "FLANK_BOUNDS",
    "WEIGHTS",
    "PRIMER_METHOD",
    "PRIMER_LIMITATION",
]

# --------------------------------------------------------------------------- #
# configuration / constants
# --------------------------------------------------------------------------- #
# BioCyc PGDB source tree (READ-ONLY). Overridable via env for portability.
DATA_ROOT = Path(os.environ.get("BIOCYC_DATA_ROOT", "/mnt/i/U盘备份/bk_D/data_tier12"))

# When the package lives at reanalysis/toolkit/synpal/, the curated result JSONs
# (recommended orders, conservation metrics, reference-strain flags) sit two
# levels up under reanalysis/. They are OPTIONAL inputs: every loader below
# returns None/{} when a file is absent, so an installed copy of the package
# (or a checkout outside the source tree) still works -- it simply designs
# without a recommended order / conservation annotation. Override any of these
# per-run via the DesignPipeline constructor.
REANALYSIS_DIR = Path(__file__).resolve().parents[1].parent
DESIGN_CASES_JSON = REANALYSIS_DIR / "results" / "design_cases.json"
FULL_SCAN_JSON = REANALYSIS_DIR / "results" / "full_scan" / "synteny_full_scan.json"
SELECTED_JSON = REANALYSIS_DIR / "selected_organisms.json"
# Default construct output goes to the current working directory (NOT back into
# the source tree), so running the toolkit never touches the curated results.
DEFAULT_OUTDIR = Path.cwd() / "synpal_design_outputs"

DEFAULT_MAX_GAP = 2000          # bp; intergenic gap for co-directional clustering
GIBSON_OVERLAP = 40             # bp; preferred Gibson overlap (range 40–60)
OVERLAP_RANGE = (40, 60)        # bp; scan range when preferred GC is poor
PRIMER_BIND = 20                # bp; legacy default / mid bind length (range 18–25)
BIND_LEN_RANGE = (18, 25)       # bp; Tm-aware binding length window
TARGET_TM = (58.0, 62.0)        # °C; Wallace Tm target for binding region
FLANK_BOUNDS = (40, 800)        # bp; regulatory flank clamp (legacy rule)
CLAMP = "GGGGGGGGGG"            # 10 bp GC clamp placeholder for terminal primer tails

# Strain-selection weights (documented in the module docstring). Each ``mode``
# maps to a weight vector; all sum to 1.0.
WEIGHTS = {
    "auto":         {"completeness": 0.45, "size": 0.15, "quality": 0.10,
                     "reference": 0.15, "order": 0.15},
    "reference":    {"completeness": 0.35, "size": 0.10, "quality": 0.10,
                     "reference": 0.35, "order": 0.10},
    "completeness": {"completeness": 0.65, "size": 0.15, "quality": 0.05,
                     "reference": 0.05, "order": 0.10},
}

# Curated reference/model-strain name tokens (lower-case substrings). Used only
# when ``selected_organisms.json`` does not already flag the strain.
_REFERENCE_TOKENS = (
    "k-12", "k12", "mg1655", " 168", " 630", "h37rv", "kt2440", "na1000",
    "atcc 13032", "il1403", "nctc 8325", " lt2", " ct18", " c58", "type strain",
    "type material", "reference",
)


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def _load_json(path: Path):
    """Load a JSON file, returning ``None`` if it is missing or unreadable."""
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def _reference_map(selected_json: Path = SELECTED_JSON) -> dict:
    """``{pgdb_dir: is_reference_strain}`` from ``selected_organisms.json``."""
    data = _load_json(selected_json)
    if not data:
        return {}
    return {
        e.get("pgdb_dir"): bool(e.get("is_reference_strain"))
        for e in data.get("selected", [])
        if e.get("pgdb_dir")
    }


def is_reference_strain(organism_name: str, pgdb_dir: str,
                        refmap: Optional[dict] = None) -> bool:
    """Flag well-known model/reference strains.

    Prefers the ``is_reference_strain`` flag from ``selected_organisms.json``
    (keyed by ``pgdb_dir``); falls back to a curated name-token scan.
    """
    if refmap and pgdb_dir in refmap:
        return refmap[pgdb_dir]
    name = (organism_name or "").lower()
    return any(tok in name for tok in _REFERENCE_TOKENS)


def _neighbors(gene_index, replicon: str, cluster_lo: int, cluster_hi: int):
    """Genomic neighbours of a cluster on a replicon: ``(prev_end, next_start)``.

    ``prev_end`` is the largest ``hi`` < ``cluster_lo`` among genes on the
    replicon (the neighbour at lower coordinates); ``next_start`` the smallest
    ``lo`` > ``cluster_hi`` (the neighbour at higher coordinates). Either is
    ``None`` when there is no such neighbour (the extractor then defaults to the
    replicon edge, giving an 800 bp flank).
    """
    prev_end = None
    next_start = None
    for c in gene_index.values():
        if c.replicon != replicon:
            continue
        if c.hi < cluster_lo and (prev_end is None or c.hi > prev_end):
            prev_end = c.hi
        if c.lo > cluster_hi and (next_start is None or c.lo < next_start):
            next_start = c.lo
    return prev_end, next_start


def _wrap(seq: str, width: int = 70) -> str:
    """Wrap a sequence into fixed-width lines."""
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


# --------------------------------------------------------------------------- #
# Module record
# --------------------------------------------------------------------------- #
@dataclass
class Module:
    """A sourcing module: one co-directional cluster from one organism.

    ``genes`` are :class:`GeneCoord` in chromosomal (ascending ``lo``) order, all
    sharing ``replicon`` and ``strand``. ``cover`` is the set of target-universe
    gene symbols this module provides. ``score`` / ``score_parts`` are filled by
    :meth:`DesignPipeline.select_sources`.
    """

    organism: str
    pgdb_dir: str
    replicon: str
    strand: str
    genes: list
    symbols: list
    cover: set
    score: float = 0.0
    score_parts: dict = field(default_factory=dict)
    is_reference: bool = False
    n_genes: int = 0

    @property
    def size(self) -> int:
        return len(self.genes)

    def transcriptional_order(self) -> list:
        """Gene symbols in transcriptional (5'->3') order.

        Chromosomal order is ascending ``lo``; on the minus strand transcription
        runs high->low, so the order is reversed.
        """
        if self.strand == "-":
            return list(reversed(self.symbols))
        return list(self.symbols)


# --------------------------------------------------------------------------- #
# pipeline
# --------------------------------------------------------------------------- #
class DesignPipeline:
    """Orchestrates the conserved-cluster -> buildable-construct pipeline.

    Parameters
    ----------
    data_root:
        BioCyc PGDB source tree (defaults to ``DATA_ROOT``; read-only).
    max_gap:
        Intergenic gap (bp) for co-directional clustering (default 2000).
    design_cases_json, full_scan_json, selected_json:
        Optional curated-input files (recommended orders / conservation metrics
        / reference-strain flags). Default to the source-tree locations under
        ``reanalysis/``; each is ignored gracefully when absent.
    default_outdir:
        Where constructs are written when ``design_pathway`` gets no ``outdir``
        (defaults to ``./synpal_design_outputs`` under the current directory).
    """

    def __init__(self, data_root: Optional[Path] = None,
                 max_gap: int = DEFAULT_MAX_GAP,
                 design_cases_json: Optional[Path] = None,
                 full_scan_json: Optional[Path] = None,
                 selected_json: Optional[Path] = None,
                 default_outdir: Optional[Path] = None):
        self.data_root = Path(data_root) if data_root else DATA_ROOT
        self.max_gap = max_gap
        self.design_cases_json = (Path(design_cases_json) if design_cases_json
                                  else DESIGN_CASES_JSON)
        self.full_scan_json = (Path(full_scan_json) if full_scan_json
                               else FULL_SCAN_JSON)
        self.selected_json = (Path(selected_json) if selected_json
                              else SELECTED_JSON)
        self.default_outdir = (Path(default_outdir) if default_outdir
                               else DEFAULT_OUTDIR)
        # per-run state populated by collect_clusters
        self._org_info: dict = {}
        self._pathway_symbols: dict = {}
        self._refmap = _reference_map(self.selected_json)
        # In-memory (BioCyc-free) organisms registered via register_organism,
        # keyed by PGDB.pgdb_dir. When a module's pgdb_dir is present here the
        # pipeline uses the registered PGDB / genome instead of reading PGDB
        # flat files + replicon FASTA from data_root.
        self._pgdb_registry: dict = {}
        self._genome_registry: dict = {}

    # ------------------------------------------------------------------ #
    # in-memory (generic GTF/GFF + FASTA) organism registration
    # ------------------------------------------------------------------ #
    def register_organism(self, pgdb, genome: dict) -> str:
        """Register an in-memory organism for BioCyc-free design.

        ``pgdb`` is a :class:`~synpal.models.PGDB` (e.g. from
        :func:`synpal.generic_io.build_pgdb_from_inputs`); ``genome`` is
        ``{replicon_id: sequence}`` (e.g. from :func:`synpal.generic_io.parse_fasta`,
        keyed to match the annotation's replicon/seqid). Both are stored under
        ``pgdb.pgdb_dir``, which is the key to pass in ``organism_set``. Returns
        that key.
        """
        key = pgdb.pgdb_dir
        self._pgdb_registry[key] = pgdb
        self._genome_registry[key] = dict(genome)
        return key

    # ------------------------------------------------------------------ #
    # stage 1: collect clusters
    # ------------------------------------------------------------------ #
    def collect_clusters(self, pathway_id: str, organism_set,
                         max_gap: Optional[int] = None) -> dict:
        """Collect ALL co-directional clusters for a pathway, per organism.

        ``organism_set`` is an iterable of PGDB directory names under
        ``data_root``. Each PGDB is loaded one at a time and discarded
        (memory-safe). Returns ``{organism: [cluster, ...]}`` where each cluster
        is a list of :class:`GeneCoord` in chromosomal order (same replicon +
        same strand). Organisms lacking the pathway (or any mapped gene) are
        omitted. Also caches per-organism metadata used by later stages.
        """
        max_gap = self.max_gap if max_gap is None else max_gap
        clusters_by_org: dict = {}
        self._org_info = {}
        self._pathway_symbols = {}

        for pgdb_dir in organism_set:
            # In-memory (generic) organisms take precedence over the data tree.
            pgdb = self._pgdb_registry.get(pgdb_dir)
            if pgdb is None:
                pgdb = load_pgdb(self.data_root / pgdb_dir)
            try:
                org = pgdb.organism
                if org in clusters_by_org:  # guard an unexpected name collision
                    org = f"{org} [{pgdb_dir}]"

                pw = next((p for p in pgdb.pathways
                           if p.pathway_id == pathway_id), None)
                if pw is None:
                    continue

                # Parallel tuples (for compute_clusters) and GeneCoords; dedup by
                # uid so a gene listed twice is not double-counted.
                tuples: list = []
                coords: list = []
                seen: set = set()
                for g in pw.genes:
                    c = g.coord
                    if c is None:
                        continue
                    key = g.uid or (c.replicon, c.lo, c.hi, c.strand)
                    if key in seen:
                        continue
                    seen.add(key)
                    sym = c.symbol or g.name
                    tuples.append((sym, c.replicon, c.lo, c.hi, c.strand,
                                   bool(c.interrupted)))
                    coords.append(GeneCoord(
                        uid=g.uid, symbol=sym, replicon=c.replicon,
                        lo=c.lo, hi=c.hi, strand=c.strand,
                        interrupted=bool(c.interrupted)))

                if not tuples:
                    continue

                # compute_clusters returns the SAME tuple objects it was given
                # (grouped/sorted in place), so map them back to GeneCoords by id.
                coord_by_id = {id(t): gc for t, gc in zip(tuples, coords)}
                raw_clusters = compute_clusters(tuples, max_gap)
                clusters = [[coord_by_id[id(t)] for t in rc] for rc in raw_clusters]

                clusters_by_org[org] = clusters
                self._org_info[org] = {
                    "pgdb_dir": pgdb_dir,
                    "n_genes": len(pgdb.gene_index),
                    "is_reference": is_reference_strain(org, pgdb_dir, self._refmap),
                    "organism_name": org,
                }
                self._pathway_symbols[org] = {gc.symbol for gc in coords}
            finally:
                del pgdb

        return clusters_by_org

    # ------------------------------------------------------------------ #
    # target gene universe
    # ------------------------------------------------------------------ #
    def _default_universe(self, clusters_by_org: dict,
                          recommended_order: Optional[list]) -> set:
        """Target gene universe: the recommended core if given, else all mapped
        gene symbols seen across the organism set (singletons included)."""
        if recommended_order:
            return set(recommended_order)
        universe: set = set()
        for clusters in clusters_by_org.values():
            for cl in clusters:
                for gc in cl:
                    universe.add(gc.symbol)
        return universe

    # ------------------------------------------------------------------ #
    # stage 2: strain selection
    # ------------------------------------------------------------------ #
    @staticmethod
    def _order_match(module: "Module", recommended_order: Optional[list]) -> float:
        """Kendall concordance (0..1) of the module's native transcriptional
        order against the recommended consensus (restricted to shared genes)."""
        if not recommended_order:
            return 0.0
        tx = module.transcriptional_order()
        rec_set = set(recommended_order)
        tx_rec = [s for s in tx if s in rec_set]
        rec_mod = [s for s in recommended_order if s in set(module.symbols)]
        if set(tx_rec) != set(rec_mod):
            return 0.0
        if len(tx_rec) < 2:
            return 1.0 if tx_rec == rec_mod else 0.0
        pos = {s: i for i, s in enumerate(rec_mod)}
        seq = [pos[s] for s in tx_rec]
        n = len(seq)
        total = n * (n - 1) // 2
        conc = sum(1 for i in range(n) for j in range(i + 1, n)
                   if seq[i] < seq[j])
        return conc / total if total else 1.0

    def select_sources(self, pathway_id: str, clusters_by_org: dict,
                       mode: str = "auto", universe: Optional[set] = None,
                       recommended_order: Optional[list] = None) -> dict:
        """Score and rank every organism-cluster as a sourcing candidate.

        Returns ``{"universe", "candidates" (ranked Modules), "chosen", "mode",
        "weights"}``. See the module docstring for the weighting scheme (a port
        of the legacy R coverage + common-strain-bonus intent).
        """
        weights = WEIGHTS.get(mode, WEIGHTS["auto"])
        if universe is None:
            universe = self._default_universe(clusters_by_org, recommended_order)
        universe = set(universe)

        all_ngenes = [info["n_genes"] for info in self._org_info.values()] or [1]
        max_ngenes = max(all_ngenes) or 1

        candidates: list = []
        for org, clusters in clusters_by_org.items():
            info = self._org_info.get(org, {})
            for cl in clusters:
                syms = [gc.symbol for gc in cl]
                cover = set(syms) & universe
                if not cover:
                    continue
                candidates.append(Module(
                    organism=org,
                    pgdb_dir=info.get("pgdb_dir", ""),
                    replicon=cl[0].replicon,
                    strand=cl[0].strand,
                    genes=cl,
                    symbols=syms,
                    cover=cover,
                    is_reference=info.get("is_reference", False),
                    n_genes=info.get("n_genes", 0),
                ))

        max_size = max((m.size for m in candidates), default=1) or 1
        for m in candidates:
            parts = {
                "completeness": (len(m.cover) / len(universe)) if universe else 0.0,
                "size": m.size / max_size,
                "quality": (m.n_genes / max_ngenes) if max_ngenes else 0.0,
                "reference": 1.0 if m.is_reference else 0.0,
                "order": self._order_match(m, recommended_order),
            }
            m.score_parts = parts
            m.score = sum(weights[k] * parts[k] for k in weights)

        candidates.sort(key=lambda m: m.score, reverse=True)
        return {
            "universe": sorted(universe),
            "candidates": candidates,
            "chosen": candidates[0] if candidates else None,
            "mode": mode,
            "weights": weights,
        }

    # ------------------------------------------------------------------ #
    # module reduction (target-genes only)
    # ------------------------------------------------------------------ #
    @staticmethod
    def _reduce_to_cover(m: "Module") -> "Module":
        """Return a copy of ``m`` keeping only the genes in its cover set.

        The cover is ``cluster genes ∩ target universe``, so the reduced module
        carries exactly the target genes this source provides (in chromosomal
        order). Scoring is preserved (it reflects the full native cluster's
        quality as a source).
        """
        genes = [gc for gc in m.genes if gc.symbol in m.cover]
        return Module(
            organism=m.organism, pgdb_dir=m.pgdb_dir, replicon=m.replicon,
            strand=m.strand, genes=genes,
            symbols=[gc.symbol for gc in genes], cover=set(m.cover),
            score=m.score, score_parts=m.score_parts,
            is_reference=m.is_reference, n_genes=m.n_genes)

    # ------------------------------------------------------------------ #
    # stage 3: minimal species cover
    # ------------------------------------------------------------------ #
    def heterologous_cover(self, pathway_id: str, clusters_by_org: dict,
                           universe: Optional[set] = None,
                           recommended_order: Optional[list] = None) -> dict:
        """Greedy minimal-species set-cover over the target gene universe.

        Picks the minimum set of ``(organism, cluster)`` modules whose union
        covers all target genes. At each step it takes the module covering the
        most uncovered genes, breaking ties toward an already-used organism
        (fewer species), then higher candidate score, then reference strain.
        Returns ``{"tier", "universe", "modules" (ordered), "covered",
        "uncovered", "single_species", "n_species", "n_modules"}``.
        """
        if universe is None:
            universe = self._default_universe(clusters_by_org, recommended_order)
        universe = set(universe)

        sel = self.select_sources(pathway_id, clusters_by_org, mode="auto",
                                  universe=universe,
                                  recommended_order=recommended_order)
        candidates = sel["candidates"]

        # T4: no cluster covers >= 2 target genes -> everything is scattered.
        if not any(len(m.cover) >= 2 for m in candidates):
            return {
                "tier": "T4", "universe": sorted(universe), "modules": [],
                "covered": [], "uncovered": sorted(universe),
                "single_species": False, "n_species": 0, "n_modules": 0,
                "note": "no cluster covers >= 2 target genes; genes are scattered",
            }

        uncovered = set(universe)
        chosen: list = []
        used_orgs: set = set()
        pool = list(candidates)
        while uncovered:
            best = None
            best_key = None
            for m in pool:
                new = m.cover & uncovered
                if not new:
                    continue
                key = (len(new), 1 if m.organism in used_orgs else 0,
                       m.score, 1 if m.is_reference else 0)
                if best_key is None or key > best_key:
                    best_key = key
                    best = m
            if best is None:
                break  # remaining genes are not in any cluster
            chosen.append(best)
            used_orgs.add(best.organism)
            uncovered -= best.cover
            pool.remove(best)

        n_species = len(used_orgs)
        if n_species == 0:
            tier = "T4"
        elif n_species == 1:
            tier = "T1" if len(chosen) == 1 else "T2"
        else:
            tier = "T3"

        # Reduce each chosen module to the target genes it actually provides
        # (its cover), so the construct builds the target/core operon rather than
        # every gene in the source's native cluster. With no recommended order the
        # universe is all mapped genes, so this is a no-op (full cluster kept).
        chosen = [self._reduce_to_cover(m) for m in chosen]
        ordered = self.order_modules(chosen, recommended_order)
        return {
            "tier": tier,
            "universe": sorted(universe),
            "modules": ordered,
            "covered": sorted(universe - uncovered),
            "uncovered": sorted(uncovered),
            "single_species": n_species == 1,
            "n_species": n_species,
            "n_modules": len(chosen),
        }

    # ------------------------------------------------------------------ #
    # stage 4: order modules
    # ------------------------------------------------------------------ #
    def order_modules(self, modules, recommended_order: Optional[list]) -> list:
        """Order modules into the recommended transcriptional arrangement.

        With a ``recommended_order``, modules are sorted by the earliest
        recommended position of any of their genes. Otherwise fall back to the
        dominant conserved order (if a pathway scan is loaded) and finally to
        candidate score.
        """
        if not modules:
            return []
        ref = recommended_order or getattr(self, "_fallback_order", None)
        if ref:
            pos = {s: i for i, s in enumerate(ref)}
            sentinel = len(ref)

            def key(m):
                idxs = [pos[s] for s in m.symbols if s in pos]
                return min(idxs) if idxs else sentinel

            return sorted(modules, key=key)
        return sorted(modules, key=lambda m: m.score, reverse=True)

    # ------------------------------------------------------------------ #
    # stage 5: build construct
    # ------------------------------------------------------------------ #
    def build_construct(self, modules, recommended_order: Optional[list] = None,
                        overlap: int = GIBSON_OVERLAP,
                        bind: int = PRIMER_BIND,
                        name: str = "construct",
                        bind_len_range: tuple = BIND_LEN_RANGE,
                        target_tm: tuple = TARGET_TM,
                        overlap_range: tuple = OVERLAP_RANGE) -> dict:
        """Extract each module's sequence + flanking and assemble a construct.

        Each module becomes one cassette (``flank_up + genes + flank_down``) via
        :func:`synpal.sequence.extract_cluster_with_flanking` (real DNA,
        ``[40, 800]`` bp flanks, transcriptional orientation, neighbour-bounded).
        Cassettes are concatenated into ``full_construct_seq``; a Gibson scheme
        treats each cassette as one fragment with an adaptive overlap (prefer
        ``overlap`` bp in ``overlap_range``, GC-guided) and Wallace-Tm binding
        primers via :mod:`synpal.primers` (see module docstring for limits).

        ``bind`` is retained for API compatibility (mid-point / documentation);
        actual binding lengths are chosen in ``bind_len_range`` for target Tm.
        """
        if not modules:
            raise ValueError("build_construct requires at least one module")

        # Load each organism once (gene index for neighbours + genome sequence).
        cache: dict = {}
        cassettes: list = []  # (module, cassette_dict)
        for m in modules:
            if m.pgdb_dir not in cache:
                reg_pgdb = self._pgdb_registry.get(m.pgdb_dir)
                if reg_pgdb is not None:
                    # In-memory (generic) organism: use the registered PGDB's
                    # gene index and the user-supplied genome sequence.
                    gene_index = reg_pgdb.gene_index
                    genome = self._genome_registry.get(m.pgdb_dir, {})
                else:
                    pgdb = load_pgdb(self.data_root / m.pgdb_dir)
                    gene_index = pgdb.gene_index
                    del pgdb
                    genome = {rid: seq for rid, _h, seq
                              in iter_replicons(self.data_root / m.pgdb_dir)}
                cache[m.pgdb_dir] = (gene_index, genome)
            gene_index, genome = cache[m.pgdb_dir]

            seq = genome.get(m.replicon)
            if seq is None and genome:  # best-effort fallback: longest replicon
                seq = max(genome.values(), key=len)

            genes4 = [(gc.symbol, gc.lo, gc.hi, gc.strand) for gc in m.genes]
            cluster_lo = min(gc.lo for gc in m.genes)
            cluster_hi = max(gc.hi for gc in m.genes)
            prev_end, next_start = _neighbors(gene_index, m.replicon,
                                              cluster_lo, cluster_hi)
            cass = extract_cluster_with_flanking(
                seq, genes4,
                up_bounds=FLANK_BOUNDS, down_bounds=FLANK_BOUNDS,
                prev_gene_end=prev_end, next_gene_start=next_start)
            cassettes.append((m, cass))

        n = len(cassettes)
        C = [cass["full_seq"] for _m, cass in cassettes]
        full_construct_seq = "".join(C)

        # ---- features on the construct (1-based) -------------------------- #
        features: list = []
        gene_features: list = []
        offset = 0
        for j, (m, cass) in enumerate(cassettes):
            lc = len(cass["full_seq"])
            fup = cass["flank_up_len"]
            fdown = cass["flank_down_len"]
            b = offset
            tag = f"cassette{j + 1}"
            features.append(_feat("flanking_up", b + 1, b + fup, "+", {
                "ID": f"flank_up_{j + 1}", "organism": m.organism,
                "Note": "upstream regulatory flank [40,800]bp"}))
            features.append(_feat("promoter", b + 1, b + fup, "+", {
                "ID": f"promoter_{j + 1}",
                "Note": "placeholder promoter (native upstream flank)"}))
            pos = fup
            for rec in cass["gene_records"]:
                gs = b + pos + 1
                ge = b + pos + len(rec["seq"])
                features.append(_feat("gene", gs, ge, "+", {
                    "ID": f"gene_{rec['symbol']}", "gene": rec["symbol"],
                    "locus_tag": rec["symbol"]}))
                features.append(_feat("CDS", gs, ge, "+", {
                    "ID": f"cds_{rec['symbol']}", "gene": rec["symbol"],
                    "locus_tag": rec["symbol"], "organism": m.organism,
                    "Note": f"native genomic strand {rec['strand']}"}))
                gene_features.append({
                    "symbol": rec["symbol"], "start": gs, "end": ge,
                    "strand": "+", "native_strand": rec["strand"],
                    "organism": m.organism, "cassette": tag})
                pos += len(rec["seq"])
            fd_start = b + lc - fdown + 1
            features.append(_feat("flanking_down", fd_start, b + lc, "+", {
                "ID": f"flank_down_{j + 1}", "organism": m.organism,
                "Note": "downstream regulatory flank [40,800]bp"}))
            features.append(_feat("terminator", fd_start, b + lc, "+", {
                "ID": f"terminator_{j + 1}",
                "Note": "placeholder terminator (native downstream flank)"}))
            offset += lc

        # ---- fragments + Wallace-heuristic Gibson primers ----------------- #
        # Adaptive overlap lengths between adjacent cassettes (prefer `overlap`,
        # scan overlap_range for GC). Junction j (between cassette j-1 and j)
        # uses the terminus of C[j-1].
        junction_overlaps: list = [None]  # index 0 unused; j>=1 holds pick result
        for j in range(1, n):
            junction_overlaps.append(
                pick_overlap_len(
                    C[j - 1],
                    min_len=overlap_range[0],
                    max_len=overlap_range[1],
                    prefer=overlap,
                )
            )

        fragments: list = []
        primer_warnings_all: list = []
        for j, (m, cass) in enumerate(cassettes):
            cj = C[j]
            # PCR product: 5' Gibson overlap from the upstream cassette terminus
            # (for j>0) plus the cassette itself. The 3' junction is intrinsic.
            if j > 0:
                ov_pick = junction_overlaps[j]
                five_overlap = ov_pick["seq"]
                five_tail = five_overlap  # primer 5' arm = same overlap DNA
                ov_warn = list(ov_pick.get("warnings") or [])
            else:
                five_overlap = ""
                five_tail = CLAMP  # placeholder vector homology (not real backbone)
                ov_warn = []
            three_tail = CLAMP if j == n - 1 else ""
            frag_seq = five_overlap + cj

            primers = build_fragment_primers(
                cj,
                overlap_5p=five_tail,
                overlap_3p=three_tail,
                bind_len_range=bind_len_range,
                target_tm=target_tm,
            )
            warnings = list(ov_warn) + list(primers["warnings"])
            primer_warnings_all.extend(
                f"fragment_{j + 1}: {w}" for w in warnings
            )

            fragments.append({
                "index": j + 1,
                "fragment_id": f"fragment_{j + 1}",
                "organism": m.organism,
                "replicon": m.replicon,
                "orientation": cass["orientation"],
                "seq": frag_seq,
                "length": len(frag_seq),
                "cassette_length": len(cj),
                "five_overlap": five_overlap,
                "five_overlap_len": len(five_overlap),
                "flank_up_len": cass["flank_up_len"],
                "flank_down_len": cass["flank_down_len"],
                "genes": [r["symbol"] for r in cass["gene_records"]],
                "forward_primer": primers["fwd"],
                "reverse_primer": primers["rev"],
                "primers": {
                    "fwd": primers["fwd"],
                    "rev": primers["rev"],
                    "bind_fwd": primers["bind_fwd"],
                    "bind_rev_template": primers["bind_rev_template"],
                    "bind_len_fwd": primers["bind_len_fwd"],
                    "bind_len_rev": primers["bind_len_rev"],
                    "tm_bind_fwd": primers["tm_bind_fwd"],
                    "tm_bind_rev": primers["tm_bind_rev"],
                    "tm_full_fwd": primers["tm_full_fwd"],
                    "tm_full_rev": primers["tm_full_rev"],
                    "overlap_5p_len": primers["overlap_5p_len"],
                    "overlap_3p_len": primers["overlap_3p_len"],
                    "warnings": warnings,
                },
                "primer_note": PRIMER_LIMITATION,
                "primer_method": PRIMER_METHOD,
            })

        # Reconstruct full construct from fragment chain (sanity check).
        chain = validate_overlap_chain(fragments, full_construct_seq)
        if not chain["ok"]:
            primer_warnings_all.append(
                f"overlap_chain_validation_failed: {chain['message']}"
            )

        cassette_records = [
            {
                "index": j + 1,
                "organism": m.organism,
                "replicon": m.replicon,
                "orientation": cass["orientation"],
                "flank_up_len": cass["flank_up_len"],
                "flank_down_len": cass["flank_down_len"],
                "full_seq": cass["full_seq"],
                "length": len(cass["full_seq"]),
                "gene_symbols": [r["symbol"] for r in cass["gene_records"]],
                "cluster_lo": cass["cluster_lo"],
                "cluster_hi": cass["cluster_hi"],
            }
            for j, (m, cass) in enumerate(cassettes)
        ]

        # Document the realized overlaps (may vary per junction).
        realized_overlaps = [
            fragments[j]["five_overlap_len"]
            for j in range(1, n)
        ]
        primary_overlap = (
            realized_overlaps[0] if realized_overlaps else overlap
        )

        return {
            "name": name,
            "full_construct_seq": full_construct_seq,
            "length": len(full_construct_seq),
            "n_cassettes": n,
            "cassettes": cassette_records,
            "fragments": fragments,
            "features": features,
            "gene_feature_list": gene_features,
            "recommended_order": list(recommended_order) if recommended_order else None,
            "source_organisms": sorted({m.organism for m, _c in cassettes}),
            "primer_method": PRIMER_METHOD,
            "primer_limitation": PRIMER_LIMITATION,
            "primer_warnings": primer_warnings_all,
            "overlap_chain_ok": chain["ok"],
            "gibson": {
                "overlap_bp": primary_overlap,
                "overlap_range_bp": list(overlap_range),
                "preferred_overlap_bp": overlap,
                "realized_overlaps_bp": realized_overlaps,
                "primer_bind_bp": bind,
                "bind_len_range_bp": list(bind_len_range),
                "target_tm_c": list(target_tm),
                "primer_method": PRIMER_METHOD,
                "primer_limitation": PRIMER_LIMITATION,
                "scheme": (
                    f"{PRIMER_METHOD}: each cassette is one fragment; adjacent "
                    "fragments share the upstream cassette's terminal overlap "
                    f"(prefer {overlap} bp in {overlap_range[0]}-{overlap_range[1]}, "
                    "GC-guided); binding region length chosen for Wallace Tm in "
                    f"{target_tm[0]}-{target_tm[1]} °C "
                    f"(bind {bind_len_range[0]}-{bind_len_range[1]} bp); "
                    "terminal fragments carry a placeholder GC clamp (NOT a real "
                    "vector homology arm)"
                ),
            },
        }

    # ------------------------------------------------------------------ #
    # stage 6: write outputs
    # ------------------------------------------------------------------ #
    def write_outputs(self, construct: dict, outdir, name: str) -> dict:
        """Write ``<name>.fasta``, ``.gff``, ``.gbk``, and ``.primers.tsv``.

        Returns ``{"fasta", "gff", "gbk", "primers"}`` paths (as strings).
        """
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        fasta = outdir / f"{name}.fasta"
        gff = outdir / f"{name}.gff"
        gbk = outdir / f"{name}.gbk"
        primers_tsv = outdir / f"{name}.primers.tsv"

        fasta.write_text(_render_fasta(construct, name), encoding="utf-8")
        gff.write_text(_render_gff(construct, name), encoding="utf-8")
        gbk.write_text(_render_gbk(construct, name), encoding="utf-8")
        primers_tsv.write_text(_render_primers_tsv(construct), encoding="utf-8")
        return {
            "fasta": str(fasta),
            "gff": str(gff),
            "gbk": str(gbk),
            "primers": str(primers_tsv),
        }

    # ------------------------------------------------------------------ #
    # recommended order / metrics lookups
    # ------------------------------------------------------------------ #
    def _design_case(self, pathway_id: str):
        data = _load_json(self.design_cases_json)
        if not data:
            return None
        for c in data.get("cases", []):
            if c.get("pathway_id") == pathway_id:
                return c
        return None

    def _load_recommended_order(self, pathway_id: str):
        """Recommended transcriptional order: design_cases first, else the full
        scan's dominant cluster (in transcriptional orientation), else None."""
        case = self._design_case(pathway_id)
        if case:
            rec = case.get("recommendation", {})
            order = rec.get("recommended_transcriptional_order")
            if order:
                return list(order)
        scan = _load_json(self.full_scan_json)
        if scan:
            pw = scan.get("pathways", {}).get(pathway_id)
            dom = (pw or {}).get("dominant_cluster")
            if dom and dom.get("genes"):
                genes = list(dom["genes"])  # chromosomal (coord) order
                if dom.get("strand") == "-":
                    genes = list(reversed(genes))
                return genes
        return None

    def _load_conservation_metrics(self, pathway_id: str) -> dict:
        scan = _load_json(self.full_scan_json)
        if not scan:
            return {}
        pw = scan.get("pathways", {}).get(pathway_id)
        if not pw:
            return {}
        return {
            "cluster_score": pw.get("cluster_score"),
            "order_score": pw.get("order_score"),
            "strand_score": pw.get("strand_score"),
            "synteny_score": pw.get("synteny_score"),
            "conservation_level": pw.get("conservation_level"),
            "order_conserved": pw.get("order_conserved"),
            "n_organisms": pw.get("n_organisms"),
            "n_organisms_ge2": pw.get("n_organisms_ge2"),
            "dominant_cluster": pw.get("dominant_cluster"),
        }

    def _pathway_name(self, pathway_id: str) -> str:
        case = self._design_case(pathway_id)
        if case and case.get("name"):
            return case["name"]
        scan = _load_json(self.full_scan_json)
        if scan:
            return scan.get("pathways", {}).get(pathway_id, {}).get("name", "")
        return ""

    # ------------------------------------------------------------------ #
    # stage 7: orchestration
    # ------------------------------------------------------------------ #
    def design_pathway(self, pathway_id: str, organism_set, outdir=None,
                       mode: str = "auto", name: Optional[str] = None,
                       max_gap: Optional[int] = None,
                       universe: Optional[set] = None,
                       recommended_order: Optional[list] = None) -> dict:
        """Run stages 1-6 end to end and return a design-report dict.

        Optional overrides (used by multi-module T2/T3 designs):

        * ``universe`` -- explicit target gene set. When omitted, the universe
          is the recommended order (dominant/core cluster) if available, else
          all mapped symbols. Passing a multi-module gene set is required to
          obtain pipeline tiers T2/T3 when the default recommended order is a
          single conserved operon that one organism already covers fully.
        * ``recommended_order`` -- explicit module-ordering reference. When
          omitted, falls back to design_cases / full-scan dominant cluster.
        """
        outdir = Path(outdir) if outdir else self.default_outdir
        t0 = time.time()

        if recommended_order is None:
            recommended_order = self._load_recommended_order(pathway_id)
        self._fallback_order = recommended_order

        clusters_by_org = self.collect_clusters(pathway_id, organism_set,
                                                max_gap=max_gap)
        if not clusters_by_org:
            return {
                "pathway_id": pathway_id,
                "error": "no organism in organism_set contains mapped genes "
                         "for this pathway",
                "tier": None, "source_organisms": [], "modules": [],
                "recommended_order": recommended_order, "construct": None,
                "output_paths": {},
            }

        explicit_universe = universe is not None
        if explicit_universe:
            universe = set(universe)
            universe_mode = "explicit"
        elif recommended_order:
            universe = set(recommended_order)
            universe_mode = "recommended_order"
        else:
            universe = self._default_universe(clusters_by_org, None)
            universe_mode = "full_mapped"

        selection = self.select_sources(pathway_id, clusters_by_org, mode=mode,
                                        universe=universe,
                                        recommended_order=recommended_order)
        cover = self.heterologous_cover(pathway_id, clusters_by_org,
                                        universe=universe,
                                        recommended_order=recommended_order)
        tier = cover["tier"]
        modules = self.order_modules(cover["modules"], recommended_order)

        construct = None
        outputs: dict = {}
        if tier != "T4" and modules:
            cname = name or f"{pathway_id}_{tier}"
            construct = self.build_construct(modules, recommended_order,
                                             name=cname)
            construct["pathway_id"] = pathway_id
            construct["tier"] = tier
            outputs = self.write_outputs(construct, outdir, cname)

        module_summaries = [
            {
                "organism": m.organism,
                "pgdb_dir": m.pgdb_dir,
                "replicon": m.replicon,
                "strand": m.strand,
                "genes": m.symbols,
                "transcriptional_order": m.transcriptional_order(),
                "cover": sorted(m.cover),
                "score": round(m.score, 4),
                "score_parts": {k: round(v, 4) for k, v in m.score_parts.items()},
                "is_reference": m.is_reference,
            }
            for m in modules
        ]

        report = {
            "pathway_id": pathway_id,
            "name": self._pathway_name(pathway_id),
            "tier": tier,
            "single_species": cover.get("single_species"),
            "n_species": cover.get("n_species"),
            "n_modules": cover.get("n_modules"),
            "source_organisms": sorted({m.organism for m in modules}),
            "chosen_source": (selection["chosen"].organism
                              if selection["chosen"] else None),
            "modules": module_summaries,
            "recommended_order": recommended_order,
            "universe": sorted(universe),
            "universe_mode": universe_mode,
            "covered": cover.get("covered"),
            "uncovered": cover.get("uncovered"),
            "construct": (
                {
                    "length": construct["length"],
                    "n_cassettes": construct["n_cassettes"],
                    "gene_feature_list": construct["gene_feature_list"],
                    "gibson": construct["gibson"],
                    "source_organisms": construct["source_organisms"],
                    "primer_method": construct.get(
                        "primer_method", PRIMER_METHOD),
                    "primer_limitation": construct.get(
                        "primer_limitation", PRIMER_LIMITATION),
                } if construct else None
            ),
            "primer_method": PRIMER_METHOD if construct else None,
            "primer_limitation": PRIMER_LIMITATION if construct else None,
            "output_paths": outputs,
            "conservation": self._load_conservation_metrics(pathway_id),
            "selection_top": [
                {"organism": m.organism, "genes": m.symbols,
                 "cover": sorted(m.cover), "score": round(m.score, 4),
                 "is_reference": m.is_reference}
                for m in selection["candidates"][:5]
            ],
            "selection_mode": mode,
            "runtime_seconds": round(time.time() - t0, 2),
        }
        return report


# --------------------------------------------------------------------------- #
# feature + output rendering helpers
# --------------------------------------------------------------------------- #
def _feat(ftype: str, start: int, end: int, strand: str, attrs: dict) -> dict:
    return {"type": ftype, "start": int(start), "end": int(end),
            "strand": strand, "attrs": attrs}


def _render_primers_tsv(construct: dict) -> str:
    """TSV of per-fragment forward/reverse primers with Tm fields."""
    header = [
        "fragment_id", "role", "sequence", "bind_len", "tm_bind", "tm_full",
        "overlap_len", "warnings",
    ]
    rows = ["\t".join(header)]
    for frag in construct.get("fragments") or []:
        fid = frag.get("fragment_id") or f"fragment_{frag.get('index', '?')}"
        p = frag.get("primers") or {}
        # Forward
        rows.append("\t".join([
            fid,
            "fwd",
            str(p.get("fwd") or frag.get("forward_primer") or ""),
            str(p.get("bind_len_fwd", "")),
            _fmt_tm(p.get("tm_bind_fwd")),
            _fmt_tm(p.get("tm_full_fwd")),
            str(p.get("overlap_5p_len", frag.get("five_overlap_len", ""))),
            _fmt_warnings(p.get("warnings")),
        ]))
        # Reverse — overlap_len is the 3' primer tail (clamp on last frag)
        rows.append("\t".join([
            fid,
            "rev",
            str(p.get("rev") or frag.get("reverse_primer") or ""),
            str(p.get("bind_len_rev", "")),
            _fmt_tm(p.get("tm_bind_rev")),
            _fmt_tm(p.get("tm_full_rev")),
            str(p.get("overlap_3p_len", "")),
            _fmt_warnings(p.get("warnings")),
        ]))
    return "\n".join(rows) + "\n"


def _fmt_tm(val) -> str:
    if val is None or val == "":
        return ""
    try:
        return f"{float(val):.1f}"
    except (TypeError, ValueError):
        return str(val)


def _fmt_warnings(warnings) -> str:
    if not warnings:
        return ""
    # TSV-safe: join with ';' and strip tabs/newlines
    return ";".join(
        str(w).replace("\t", " ").replace("\n", " ") for w in warnings
    )


def _render_fasta(construct: dict, name: str) -> str:
    lines: list = []
    genes = ",".join(g["symbol"] for g in construct["gene_feature_list"])
    lines.append(
        f">{name} full_construct length={construct['length']}bp "
        f"cassettes={construct['n_cassettes']} genes={genes} "
        f"source={'|'.join(construct['source_organisms'])}")
    lines.append(_wrap(construct["full_construct_seq"]))
    for frag in construct["fragments"]:
        lines.append(
            f">fragment_{frag['index']} organism={frag['organism']} "
            f"replicon={frag['replicon']} orientation={frag['orientation']} "
            f"length={frag['length']}bp genes={','.join(frag['genes'])} "
            f"five_overlap={frag['five_overlap_len']}bp "
            f"fwd_primer={frag['forward_primer']} "
            f"rev_primer={frag['reverse_primer']}")
        lines.append(_wrap(frag["seq"]))
    return "\n".join(lines) + "\n"


def _render_gff(construct: dict, name: str) -> str:
    length = construct["length"]
    lines = [
        "##gff-version 3",
        f"##sequence-region {name} 1 {length}",
    ]
    for f in construct["features"]:
        attrs = ";".join(f"{k}={v}" for k, v in f["attrs"].items())
        lines.append("\t".join([
            name, "SynPAL", f["type"], str(f["start"]), str(f["end"]),
            ".", f["strand"], ".", attrs,
        ]))
    return "\n".join(lines) + "\n"


# GenBank feature keys must come from a controlled vocabulary; map our types.
_GBK_TYPE = {
    "flanking_up": "misc_feature",
    "flanking_down": "misc_feature",
    "promoter": "promoter",
    "terminator": "terminator",
    "gene": "gene",
    "CDS": "CDS",
}


def _gbk_qualifiers(attrs: dict, ftype: str) -> list:
    """Render /key="value" qualifier lines for a GenBank feature."""
    quals: list = []
    if ftype in ("flanking_up", "flanking_down"):
        note = attrs.get("Note", ftype)
        quals.append(("note", f"{ftype}: {note}"))
        if attrs.get("organism"):
            quals.append(("organism_src", attrs["organism"]))
    else:
        for k in ("gene", "locus_tag", "organism", "Note"):
            if attrs.get(k):
                key = "note" if k == "Note" else k
                quals.append((key, attrs[k]))
    return quals


def _render_gbk(construct: dict, name: str) -> str:
    seq = construct["full_construct_seq"]
    length = len(seq)
    date = time.strftime("%d-%b-%Y").upper()
    locus_name = name[:16]  # GenBank locus name is short
    lines: list = []
    # Strict GenBank column layout (parsed cleanly by BioPython): the 17-char
    # name+length block at cols 12:29 holds the name left-justified (NO leading
    # space -- BioPython splits this block on a single space) and the length
    # right-justified to end at col 28; then ' bp ' at 29:33, mol type 33:41,
    # topology 42:51, division 52:55, blank 55:62, date 62:73.
    length_str = str(length)
    name_w = max(1, 17 - len(length_str) - 1)
    mid = f"{locus_name[:name_w]:<{name_w}} {length_str}"
    locus_line = ("LOCUS       " + mid + " bp " + "    DNA " + " "
                  + "linear   " + " " + "SYN" + "       " + date)
    lines.append(locus_line)
    lines.append(f"DEFINITION  Synthetic construct {name}; designed by SynPAL "
                 f"design pipeline.")
    lines.append(f"ACCESSION   {locus_name}")
    lines.append(f"VERSION     {locus_name}")
    lines.append("KEYWORDS    SynPAL; synthetic construct.")
    lines.append("SOURCE      synthetic construct")
    lines.append("  ORGANISM  synthetic construct")
    lines.append("            other sequences; artificial sequences.")
    lines.append("FEATURES             Location/Qualifiers")
    # source feature first
    lines.append(f"     source          1..{length}")
    lines.append('                     /organism="synthetic construct"')
    lines.append('                     /mol_type="other DNA"')
    lines.append('                     /note="designed by SynPAL design pipeline"')
    for f in construct["features"]:
        gtype = _GBK_TYPE.get(f["type"], "misc_feature")
        loc = f"{f['start']}..{f['end']}"
        if f["strand"] == "-":
            loc = f"complement({loc})"
        lines.append(f"     {gtype:<16}{loc}")
        for key, val in _gbk_qualifiers(f["attrs"], f["type"]):
            if key == "organism_src":
                # avoid a second /organism on non-source features; use note
                lines.append(f'                     /note="source organism: {val}"')
            else:
                lines.append(f'                     /{key}="{val}"')
    # ORIGIN
    lines.append("ORIGIN")
    for i in range(0, length, 60):
        chunk = seq[i:i + 60].lower()
        groups = " ".join(chunk[k:k + 10] for k in range(0, len(chunk), 10))
        lines.append(f"{i + 1:>9} {groups}")
    lines.append("//")
    return "\n".join(lines) + "\n"
