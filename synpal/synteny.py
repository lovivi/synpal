"""Real, coordinate-based synteny conservation of metabolic pathways.

This module replaces the OLD conservation metric (which scored a pathway by the
COLUMN order of its genes in ``pathways.col`` -- an artefact of how BioCyc
happens to lay out a table, with no relationship to the chromosome) with a
metric built from REAL chromosomal coordinates parsed by
:mod:`synpal.parser`.

Standard library only.

Metric design (implemented exactly as specified; refinements are noted inline
and summarised at the end of this docstring)
============================================

Processing is memory-safe: ONE organism is loaded at a time with
``load_pgdb``, reduced to compact tuples, and the heavy ``PGDB`` / gene index
is discarded before the next organism is loaded.

Per pathway we accumulate ``pathway_data[pathway_id][organism] = [gene tuples]``
where a gene tuple is ``(symbol, replicon, lo, hi, strand, interrupted)`` and
only genes that resolved to a coordinate are kept. Per organism we also keep a
compact list of ALL gene positions ``[(replicon, lo, hi, strand), ...]`` for the
null model.

A pathway is **analyzable** if it appears (>=1 mapped gene) in >=2 organisms AND
has >=2 mapped genes in >=2 organisms.

For each analyzable pathway:

* ``n_organisms``      -- # organisms containing the pathway (>=1 mapped gene).
* ``n_organisms_ge2``  -- # organisms with >=2 mapped genes.
* ``common_genes``     -- gene symbols present (by IDENTICAL symbol) in >=2
  organisms. LIMITATION: name-based, so it underestimates true orthology
  (paralogs, species-specific naming, and genuine orthologs with different
  symbols are all missed). Documented, not fixed, by design of this metric.
* CLUSTERING (orthology-free, PRIMARY; **method v2 = co-directional**) -- for
  each organism with >=2 mapped genes, sort its pathway genes by ``lo`` within
  each replicon and find maximal clusters = runs of consecutive pathway genes
  on the SAME replicon **and the SAME strand** whose intergenic gap
  ``next.lo - prev.hi`` is <= ``max_gap`` (PARAMETER, default 2000 bp). A
  strand change breaks the cluster even when the gap is small (proximity alone
  is not enough; v1 only required same-replicon + gap). This is the M1 fix
  from the method audit: clusters now approximate co-directional operon
  modules rather than mixed-strand neighborhoods.
  ``cluster_ratio(org) = largest_cluster_size / n_mapped_genes``.
  ``cluster_score`` = mean of ``cluster_ratio`` over organisms with >=2 mapped
  genes (same formula as v1 so level thresholds remain comparable; values
  change because clustering is stricter). Per organism we also record the
  largest cluster's gene symbols in chromosomal order and its majority strand.
* MODULE REPORTING (v2) -- for organisms with >=2 mapped genes:
  ``n_modules`` = number of co-directional clusters (including singletons);
  ``n_modules_mean`` = mean of ``n_modules``; ``largest_module_size_mean`` =
  mean of largest-cluster sizes; ``module_score`` =
  mean(largest_cluster_size / max(n_mapped, 1)) which equals ``cluster_score``
  under this definition but is stored explicitly as the module-aware name.
  Results carry ``method_version = "v2_codirectional"`` / note that this run is
  v2 (not v1 proximity-only clustering).
* ORDER (common-gene, chromosomal) -- an organism "qualifies" when >=2 of the
  pathway's common genes fall on the SAME replicon in that organism; its order
  vector is those common genes in chromosomal (``lo``) order, taken from the
  replicon that carries the most common genes. ``order_score`` = mean over all
  qualifying organism-pairs of the Kendall-tau concordance of the two order
  vectors (restricted to the genes shared by the pair), normalised to 0..1 as
  ``(tau+1)/2`` = concordant_pairs / total_pairs. ``None`` if fewer than two
  organisms qualify (or no pair shares >=2 genes).
* STRAND -- ``strand_score`` = mean over organisms whose largest cluster has
  size >=2 of (fraction of that cluster's genes on the cluster's majority
  strand). ``None`` if no such organism.
* ``mean_cluster_gap`` -- mean intergenic gap (bp) within the largest clusters
  across organisms (how tight the clusters are).
* ``synteny_score`` -- transparent combination: if ``order_score`` is not None,
  ``0.6*cluster_score + 0.4*order_score``; else ``cluster_score``. WEIGHTING
  DOCUMENTED: clustering is the orthology-free primary signal so it carries the
  larger weight; gene-order concordance is a stronger but sparser (name-based)
  signal so it contributes only when available.
* ``conservation_level`` from ``cluster_score`` (THRESHOLDS DOCUMENTED):
  HIGH >= 0.7, MEDIUM 0.5-0.7, LOW 0.3-0.5, VERY_LOW < 0.3.
* ``order_conserved`` -- True when ``order_score`` is not None and >= 0.7. A
  pathway that is BOTH highly clustered (HIGH) and order-conserved is the
  strongest case-study candidate.

NULL MODEL (significance)
-------------------------
For each organism we build the empirical null distribution of ``cluster_ratio``
for random gene sets: ``N_NULL_SAMPLES`` (default 200) random sets of size
``k`` (= the pathway's # mapped genes in that organism) are drawn WITHOUT
replacement from that organism's full gene-position list and clustered with the
same ``max_gap``. The null is cached per ``(organism, k)`` because it depends
only on those two quantities, which makes it both exact and cheap. For a
pathway, ``null_cluster_score`` = mean over its qualifying organisms of the
per-organism null mean, and an empirical p-value / z-score is obtained by a
Monte-Carlo null distribution of ``cluster_score`` (``N_MC`` draws, each
averaging one random per-organism null sample per qualifying organism). A fixed
seed (default 42) makes everything reproducible.

Refinements made (all documented here):
  * ``collect_pathway_data`` returns ``(pathway_data, organism_genes,
    pathway_names, organism_meta)`` rather than only the first two, because the
    summary deliverable needs pathway names and organism display metadata. The
    two required structures are exactly as specified.
  * Genes are de-duplicated within an organism's pathway by gene UNIQUE-ID (a
    pathway can list the same physical gene twice, e.g. homomeric enzymes);
    otherwise cluster ratios would be inflated by zero-gap self-pairs.
  * The gene symbol used for cross-organism matching is ``coord.symbol`` (the
    curated genes.col NAME), falling back to the pathways.col gene name.
  * Genes whose replicon could not be placed (``replicon is None``) are kept in
    the denominator of ``cluster_ratio`` (they are mapped genes) but cannot
    themselves join a cluster; this is rare for the prokaryotes analysed.
  * ``cluster_ratio`` uses the exact (unrounded) value internally; floats are
    rounded only when the result is serialised.
"""
from __future__ import annotations

import gc
import os
import random
import sys
import time
from collections import Counter
from pathlib import Path

from .parser import load_pgdb

__all__ = [
    "DATA_ROOT",
    "extract_pathway_coords",
    "collect_pathway_data",
    "collect_pathway_data_from_pgdbs",
    "compute_clusters",
    "kendall_concordance",
    "analyze_pathway",
    "build_null_cache",
    "pathway_null",
    "run_analysis",
    "run_analysis_from_pgdbs",
    "format_summary_txt",
    "conservation_level",
    "normalize_organisms",
]

# --------------------------------------------------------------------------- #
# configuration / constants
# --------------------------------------------------------------------------- #
# BioCyc PGDB source tree (READ-ONLY). Overridable via env for portability.
DATA_ROOT = Path(
    os.environ.get("BIOCYC_DATA_ROOT", "/mnt/i/U盘备份/bk_D/data_tier12")
)

DEFAULT_MAX_GAP = 2000   # bp; max intergenic gap for two genes to be "clustered"
DEFAULT_SEED = 42
N_NULL_SAMPLES = 200     # random sets per (organism, k) for the empirical null
N_MC = 500               # Monte-Carlo draws for the pathway-level null score

# Gene-tuple layout: (symbol, replicon, lo, hi, strand, interrupted)
SYM, REP, LO, HI, STR, INT = 0, 1, 2, 3, 4, 5

# conservation_level thresholds on cluster_score
_LEVELS = (("HIGH", 0.7), ("MEDIUM", 0.5), ("LOW", 0.3))


def conservation_level(cluster_score) -> str:
    """Map a cluster_score to HIGH / MEDIUM / LOW / VERY_LOW (documented above)."""
    if cluster_score is None:
        return "NA"
    for label, thresh in _LEVELS:
        if cluster_score >= thresh:
            return label
    return "VERY_LOW"


# --------------------------------------------------------------------------- #
# small numeric helpers (avoid a statistics import for speed on hot paths)
# --------------------------------------------------------------------------- #
def _mean(xs) -> float | None:
    n = 0
    total = 0.0
    for x in xs:
        total += x
        n += 1
    return total / n if n else None


def _intern(s):
    """Intern a string so identical replicon/strand/symbol values share memory."""
    return sys.intern(s) if isinstance(s, str) else s


# --------------------------------------------------------------------------- #
# clustering core
# --------------------------------------------------------------------------- #
def _find_clusters(items, max_gap, rep_i, lo_i, hi_i, str_i=None):
    """Group ``items`` into maximal co-directional same-replicon runs.

    Breaks a run when any of the following holds between consecutive genes
    (sorted by ``lo`` within a replicon):

      * different replicon (items are already partitioned by replicon);
      * intergenic gap ``next.lo - prev.hi`` > ``max_gap``;
      * different strand, when ``str_i`` is provided (v2 co-directional rule).

    ``items`` is a list of tuples; ``rep_i``/``lo_i``/``hi_i`` index the
    replicon, lo and hi fields; optional ``str_i`` indexes strand. Items with
    ``replicon is None`` cannot be placed and are excluded from clustering.
    Returns a list of clusters, each a list of the original tuples in
    chromosomal (ascending ``lo``) order.
    """
    by_rep: dict = {}
    for it in items:
        rep = it[rep_i]
        if rep is None:
            continue
        by_rep.setdefault(rep, []).append(it)

    clusters = []
    for group in by_rep.values():
        group.sort(key=lambda x: x[lo_i])
        current = [group[0]]
        for g in group[1:]:
            gap = g[lo_i] - current[-1][hi_i]
            same_strand = True if str_i is None else (g[str_i] == current[-1][str_i])
            if gap <= max_gap and same_strand:
                current.append(g)
            else:
                clusters.append(current)
                current = [g]
        clusters.append(current)
    return clusters


def compute_clusters(gene_tuples, max_gap):
    """Cluster pathway gene 6-tuples ``(symbol, replicon, lo, hi, strand, ...)``.

    Returns the list of maximal **co-directional** same-replicon clusters (each a
    list of gene tuples in chromosomal order). A cluster is a run of consecutive
    genes with gap ``next.lo - prev.hi`` <= ``max_gap`` **and identical strand**.
    Strand changes break the cluster (method v2; v1 was proximity-only).
    """
    return _find_clusters(gene_tuples, max_gap, REP, LO, HI, STR)


def _cluster_ratio(items, max_gap, rep_i, lo_i, hi_i, str_i=None) -> float:
    """largest-cluster-size / len(items); 0.0 if nothing could be clustered.

    When ``str_i`` is provided, clustering is co-directional (same strand).
    Pathway gene 6-tuples pass ``STR``; null-model 4-tuples pass strand index 3.
    """
    n = len(items)
    if n == 0:
        return 0.0
    clusters = _find_clusters(items, max_gap, rep_i, lo_i, hi_i, str_i)
    if not clusters:
        return 0.0
    largest = max(len(c) for c in clusters)
    return largest / n


def _majority_strand(cluster):
    """Return ``(majority_strand, fraction_on_that_strand)`` for a cluster."""
    counts: dict = {}
    for t in cluster:
        counts[t[STR]] = counts.get(t[STR], 0) + 1
    best = max(counts, key=lambda s: counts[s])
    return best, counts[best] / len(cluster)


# --------------------------------------------------------------------------- #
# Kendall-tau concordance
# --------------------------------------------------------------------------- #
def kendall_concordance(order_a, order_b):
    """Concordance of two gene-order vectors, normalised to 0..1.

    Equals ``(tau+1)/2`` = concordant_pairs / total_pairs for the relative order
    of the genes the two vectors share (a Kendall tau-b with no ties). Returns
    ``None`` if fewer than two genes are shared. Identical orders -> 1.0,
    fully reversed orders -> 0.0.
    """
    shared = set(order_a) & set(order_b)
    if len(shared) < 2:
        return None
    a = [x for x in order_a if x in shared]
    b = [x for x in order_b if x in shared]
    pos_b = {x: i for i, x in enumerate(b)}
    seq = [pos_b[x] for x in a]
    n = len(seq)
    total = n * (n - 1) // 2
    if total == 0:
        return None
    concordant = 0
    for i in range(n):
        si = seq[i]
        for j in range(i + 1, n):
            if si < seq[j]:
                concordant += 1
    return concordant / total


# --------------------------------------------------------------------------- #
# per-organism extraction (compact, memory-safe)
# --------------------------------------------------------------------------- #
def extract_pathway_coords(pgdb):
    """Reduce a loaded ``PGDB`` to compact per-pathway gene tuples.

    Returns ``(coords, names)``:
      * ``coords[pathway_id] = [(symbol, replicon, lo, hi, strand, interrupted),
        ...]`` for genes with a resolved coordinate (pathways with no mapped
        gene are omitted);
      * ``names[pathway_id] = name`` (HTML-stripped pathway name, when present).

    Genes are de-duplicated within a pathway by UNIQUE-ID (falling back to the
    coordinate) so a gene listed twice is not double-counted.
    """
    coords: dict[str, list] = {}
    names: dict[str, str] = {}
    for pw in pgdb.pathways:
        seen = set()
        tuples = []
        for g in pw.genes:
            c = g.coord
            if c is None:
                continue
            key = g.uid or (c.replicon, c.lo, c.hi, c.strand)
            if key in seen:
                continue
            seen.add(key)
            symbol = _intern(c.symbol or g.name)
            tuples.append(
                (symbol, _intern(c.replicon), c.lo, c.hi, _intern(c.strand),
                 bool(c.interrupted))
            )
        if tuples:
            coords[pw.pathway_id] = tuples
            if pw.name:
                names[pw.pathway_id] = pw.name
    return coords, names


def normalize_organisms(organisms):
    """Normalise an organism specification to a list of entry dicts.

    Accepts either an iterable of PGDB directory names (strings) or an iterable
    of dicts carrying at least ``pgdb_dir`` (and optionally ``species_binomial``,
    ``organism_name``, ``domain``, ``n_genes``). Returns a list of dicts, each
    guaranteed to have a ``pgdb_dir`` key. This lets the toolkit be driven
    directly from a ``--organisms`` CSV/JSON without a ``selected_organisms.json``.
    """
    entries = []
    for e in organisms:
        if isinstance(e, str):
            entries.append({"pgdb_dir": e})
        elif isinstance(e, dict):
            if not e.get("pgdb_dir"):
                raise ValueError(f"organism entry missing 'pgdb_dir': {e!r}")
            entries.append(e)
        else:
            raise ValueError(f"unsupported organism specification: {e!r}")
    return entries


def collect_pathway_data(organisms, data_root=DATA_ROOT, max_gap=DEFAULT_MAX_GAP):
    """Stream every selected organism, accumulating compact pathway/gene data.

    ``organisms`` is an iterable of PGDB directory names (strings) or entry dicts
    (see :func:`normalize_organisms`); ``data_root`` is the BioCyc PGDB source
    tree they live under. Loads ONE PGDB at a time, reduces it via
    :func:`extract_pathway_coords`, records the organism's full gene-position
    list for the null model, then discards the heavy ``PGDB`` before moving on.
    ``max_gap`` is accepted for a stable signature (clustering happens later, in
    :func:`analyze_pathway`).

    Returns ``(pathway_data, organism_genes, pathway_names, organism_meta)``:
      * ``pathway_data[pathway_id][organism] = [gene tuples]``;
      * ``organism_genes[organism] = [(replicon, lo, hi, strand), ...]`` (ALL
        genes, for the null model);
      * ``pathway_names[pathway_id] = name``;
      * ``organism_meta[organism] = {pgdb_dir, organism_name, domain, n_genes}``.

    Organisms are keyed by their (unique) species binomial for readability.
    """
    data_root = Path(data_root)
    selected = normalize_organisms(organisms)

    pathway_data: dict[str, dict] = {}
    organism_genes: dict[str, list] = {}
    pathway_names: dict[str, str] = {}
    organism_meta: dict[str, dict] = {}

    n = len(selected)
    for i, entry in enumerate(selected, 1):
        pgdb_dir = entry["pgdb_dir"]
        org = entry.get("species_binomial") or entry.get("organism_name") or pgdb_dir
        if org in organism_meta:  # guard against an unexpected binomial collision
            org = f"{org} [{pgdb_dir}]"
        organism_meta[org] = {
            "pgdb_dir": pgdb_dir,
            "organism_name": entry.get("organism_name", ""),
            "domain": entry.get("domain", ""),
            "n_genes": entry.get("n_genes", 0),
        }

        t = time.time()
        pgdb = load_pgdb(data_root / pgdb_dir,
                         organism_name=entry.get("organism_name", ""))
        coords, names = extract_pathway_coords(pgdb)

        for pid, tuples in coords.items():
            pathway_data.setdefault(pid, {})[org] = tuples
        for pid, nm in names.items():
            pathway_names.setdefault(pid, nm)

        # Compact full-gene position list for the null model.
        positions = [
            (_intern(c.replicon), c.lo, c.hi, _intern(c.strand))
            for c in pgdb.gene_index.values()
        ]
        organism_genes[org] = positions

        print(f"  [{i:2d}/{n}] {org:<42} genes={len(positions):5d} "
              f"pathways={len(coords):4d} ({time.time()-t:.1f}s)", flush=True)

        del pgdb, coords, names, positions
        gc.collect()

    return pathway_data, organism_genes, pathway_names, organism_meta


# --------------------------------------------------------------------------- #
# per-pathway analysis
# --------------------------------------------------------------------------- #
def analyze_pathway(pathway_id, org_map, max_gap):
    """Compute every conservation component for one pathway.

    ``org_map = {organism: [gene tuples]}`` (only organisms with >=1 mapped
    gene). See the module docstring for the exact definition of each component.
    """
    n_organisms = len(org_map)

    per_org: dict[str, dict] = {}
    cluster_ratios = []
    symbol_counts: dict[str, int] = {}
    n_organisms_ge2 = 0

    for org, tuples in org_map.items():
        k = len(tuples)
        # common-gene counting: each organism contributes its distinct symbols
        for s in {t[SYM] for t in tuples if t[SYM]}:
            symbol_counts[s] = symbol_counts.get(s, 0) + 1

        clusters = compute_clusters(tuples, max_gap)
        largest = max(clusters, key=len) if clusters else []
        largest_size = len(largest)
        n_modules = len(clusters) if clusters else (1 if k else 0)
        ratio = largest_size / max(k, 1) if k else 0.0
        if largest_size >= 1:
            maj_strand, maj_frac = _majority_strand(largest)
        else:
            maj_strand, maj_frac = None, None
        gaps = [
            largest[idx + 1][LO] - largest[idx][HI]
            for idx in range(largest_size - 1)
        ]

        per_org[org] = {
            "n_genes": k,
            "cluster_ratio": ratio,
            "largest_size": largest_size,
            "n_modules": n_modules,
            "largest_genes": [t[SYM] for t in largest],
            "majority_strand": maj_strand,
            "majority_frac": maj_frac,
            "gaps": gaps,
        }
        if k >= 2:
            n_organisms_ge2 += 1
            cluster_ratios.append(ratio)

    common_genes = sorted(s for s, c in symbol_counts.items() if c >= 2)
    common_set = set(common_genes)

    cluster_score = _mean(cluster_ratios)

    # ---- ORDER: per-organism common-gene chromosomal order vectors ----
    order_vecs: dict[str, list] = {}
    for org, tuples in org_map.items():
        by_rep: dict[str, list] = {}
        seen_sym = set()
        for t in sorted(tuples, key=lambda x: x[LO]):
            s = t[SYM]
            if not s or s not in common_set or s in seen_sym or t[REP] is None:
                continue
            seen_sym.add(s)
            by_rep.setdefault(t[REP], []).append(s)  # appended in lo order
        if not by_rep:
            continue
        best_rep = max(by_rep, key=lambda r: len(by_rep[r]))
        if len(by_rep[best_rep]) >= 2:
            order_vecs[org] = by_rep[best_rep]

    concordances = []
    vec_orgs = list(order_vecs)
    for i in range(len(vec_orgs)):
        oi = order_vecs[vec_orgs[i]]
        for j in range(i + 1, len(vec_orgs)):
            c = kendall_concordance(oi, order_vecs[vec_orgs[j]])
            if c is not None:
                concordances.append(c)
    order_score = _mean(concordances) if concordances else None

    # ---- STRAND ----
    strand_fracs = [
        po["majority_frac"] for po in per_org.values() if po["largest_size"] >= 2
    ]
    strand_score = _mean(strand_fracs) if strand_fracs else None

    # ---- mean intergenic gap within largest clusters ----
    all_gaps = []
    for po in per_org.values():
        if po["largest_size"] >= 2:
            all_gaps.extend(po["gaps"])
    mean_cluster_gap = _mean(all_gaps) if all_gaps else None

    # ---- transparent combined score ----
    if order_score is not None:
        synteny_score = 0.6 * cluster_score + 0.4 * order_score
    else:
        synteny_score = cluster_score

    order_conserved = order_score is not None and order_score >= 0.7

    # ---- dominant cluster (modal largest-cluster gene set across organisms) ----
    set_counts: Counter = Counter()
    set_best: dict = {}
    for org, po in per_org.items():
        if po["n_genes"] >= 2 and po["largest_size"] >= 2:
            fs = frozenset(po["largest_genes"])
            set_counts[fs] += 1
            prev = set_best.get(fs)
            if prev is None or po["largest_size"] > prev[0]:
                set_best[fs] = (po["largest_size"], org, po["largest_genes"],
                                po["majority_strand"])
    if set_counts:
        dom_fs = max(set_counts, key=lambda fs: (set_counts[fs], set_best[fs][0]))
        size, org, genes, strand = set_best[dom_fs]
        dominant_cluster = {
            "genes": genes,
            "organism": org,
            "size": size,
            "strand": strand,
            "n_organisms": set_counts[dom_fs],
        }
    else:
        dominant_cluster = None

    # compact per-organism view for serialisation
    per_org_out = {
        org: {
            "n": po["n_genes"],
            "ratio": po["cluster_ratio"],
            "size": po["largest_size"],
            "n_modules": po["n_modules"],
            "genes": po["largest_genes"],
            "strand": po["majority_strand"],
        }
        for org, po in per_org.items()
    }

    # Module-aware aggregates over organisms with >=2 mapped genes (v2).
    ge2_orgs = [po for po in per_org.values() if po["n_genes"] >= 2]
    n_modules_mean = _mean([po["n_modules"] for po in ge2_orgs]) if ge2_orgs else None
    largest_module_size_mean = (
        _mean([po["largest_size"] for po in ge2_orgs]) if ge2_orgs else None
    )
    # Same formula as cluster_score under co-directional clustering; stored
    # explicitly so callers can treat it as the module-level compactness score.
    module_score = cluster_score

    return {
        "pathway_id": pathway_id,
        "n_organisms": n_organisms,
        "n_organisms_ge2": n_organisms_ge2,
        "n_common_genes": len(common_genes),
        "common_genes": common_genes,
        "cluster_score": cluster_score,
        "n_modules_mean": n_modules_mean,
        "largest_module_size_mean": largest_module_size_mean,
        "module_score": module_score,
        "order_score": order_score,
        "strand_score": strand_score,
        "mean_cluster_gap": mean_cluster_gap,
        "synteny_score": synteny_score,
        "conservation_level": conservation_level(cluster_score),
        "order_conserved": order_conserved,
        "method_version": "v2_codirectional",
        "cluster_score_v1_note": (
            "this run is v2 (co-directional clustering); cluster_score uses the "
            "same largest/n formula and HIGH/MEDIUM thresholds as v1 for "
            "comparability, but values differ because strand changes break clusters"
        ),
        "dominant_cluster": dominant_cluster,
        "per_organism": per_org_out,
        # keep the full-precision per-org ratios for the null model
        "_per_org_full": per_org,
    }


# --------------------------------------------------------------------------- #
# null model
# --------------------------------------------------------------------------- #
def build_null_cache(organism_genes, needed, max_gap,
                     n_samples=N_NULL_SAMPLES, rng=None):
    """Empirical null of ``cluster_ratio`` per ``(organism, k)``.

    ``needed[organism]`` is the set of gene-set sizes ``k`` required across all
    pathways. For each ``(organism, k)`` draw ``n_samples`` random sets of size
    ``k`` (without replacement) from the organism's full gene-position list and
    cluster each with ``max_gap``. Returns ``{(organism, k): [ratios]}``.
    """
    rng = rng or random.Random(DEFAULT_SEED)
    cache: dict[tuple, list] = {}
    total = sum(len(ks) for ks in needed.values())
    done = 0
    for org, ks in needed.items():
        positions = organism_genes[org]
        n_pos = len(positions)
        for k in sorted(ks):
            kk = min(k, n_pos)
            if kk < 2:
                cache[(org, k)] = [1.0] * n_samples
            else:
                cache[(org, k)] = [
                    _cluster_ratio(rng.sample(positions, kk), max_gap, 0, 1, 2, 3)
                    for _ in range(n_samples)
                ]
            done += 1
            if done % 100 == 0:
                print(f"    null cache {done}/{total} (org,k) pairs", flush=True)
    return cache


def pathway_null(org_map, cache, max_gap, rng, n_mc=N_MC):
    """Significance of a pathway's cluster_score against the empirical null.

    Recomputes the observed per-organism ``cluster_ratio`` from ``org_map`` for
    organisms with >=2 mapped genes, then compares the observed ``cluster_score``
    (their mean) to (a) the mean of the per-organism null means and (b) a
    Monte-Carlo null distribution of ``cluster_score``. Returns a dict with the
    observed score, null mean, empirical p-value (add-one smoothed) and z-score.
    """
    qual = []  # (organism, k, observed cluster_ratio)
    for org, tuples in org_map.items():
        k = len(tuples)
        if k >= 2:
            qual.append((org, k, _cluster_ratio(tuples, max_gap, REP, LO, HI, STR)))
    if not qual:
        return None

    observed = _mean([cr for _, _, cr in qual])

    null_means = [
        _mean(cache[(org, k)]) for org, k, _ in qual if (org, k) in cache
    ]
    null_cluster_score = _mean(null_means) if null_means else None

    dist = []
    for _ in range(n_mc):
        draws = [
            rng.choice(cache[(org, k)]) for org, k, _ in qual if (org, k) in cache
        ]
        if draws:
            dist.append(_mean(draws))

    if dist:
        nm = _mean(dist)
        if len(dist) > 1:
            var = sum((x - nm) ** 2 for x in dist) / (len(dist) - 1)
            sd = var ** 0.5
        else:
            sd = 0.0
        ge = sum(1 for x in dist if x >= observed)
        p_value = (ge + 1) / (len(dist) + 1)
        z_score = (observed - nm) / sd if sd > 0 else None
    else:
        nm, sd, p_value, z_score = None, None, None, None

    return {
        "observed_cluster_score": observed,
        "null_cluster_score": null_cluster_score,
        "null_mc_mean": nm,
        "null_mc_sd": sd,
        "p_value": p_value,
        "z_score": z_score,
        "n_qualifying_organisms": len(qual),
    }


# --------------------------------------------------------------------------- #
# serialisation helper
# --------------------------------------------------------------------------- #
def _round_floats(obj, nd=4):
    if isinstance(obj, float):
        return round(obj, nd)
    if isinstance(obj, dict):
        return {k: _round_floats(v, nd) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_round_floats(v, nd) for v in obj]
    return obj


# --------------------------------------------------------------------------- #
# orchestration
# --------------------------------------------------------------------------- #
def collect_pathway_data_from_pgdbs(pgdbs, max_gap=DEFAULT_MAX_GAP):
    """Accumulate pathway/gene data from in-memory ``PGDB`` objects.

    The BioCyc-free mirror of :func:`collect_pathway_data`: instead of streaming
    PGDB directories from a ``DATA_ROOT``, it reduces already-loaded
    :class:`~synpal.models.PGDB` objects (e.g. built by :mod:`synpal.generic_io`
    from GTF/GFF + FASTA + a pathway gene-list). It returns the SAME
    ``(pathway_data, organism_genes, pathway_names, organism_meta)`` 4-tuple, so
    several user organisms (each a GTF + FASTA + pathways set) can be analysed
    together for cross-species conservation. ``max_gap`` is accepted for a stable
    signature (clustering happens later, in :func:`analyze_pathway`). Organisms
    are keyed by ``pgdb.organism`` (an unexpected collision falls back to
    ``organism [pgdb_dir]``).
    """
    pathway_data: dict[str, dict] = {}
    organism_genes: dict[str, list] = {}
    pathway_names: dict[str, str] = {}
    organism_meta: dict[str, dict] = {}

    for pgdb in pgdbs:
        org = pgdb.organism or pgdb.pgdb_dir
        if org in organism_meta:  # guard against an unexpected name collision
            org = f"{org} [{pgdb.pgdb_dir}]"
        organism_meta[org] = {
            "pgdb_dir": pgdb.pgdb_dir,
            "organism_name": pgdb.organism,
            "domain": "",
            "n_genes": len(pgdb.gene_index),
        }

        coords, names = extract_pathway_coords(pgdb)
        for pid, tuples in coords.items():
            pathway_data.setdefault(pid, {})[org] = tuples
        for pid, nm in names.items():
            pathway_names.setdefault(pid, nm)

        # Compact full-gene position list for the null model.
        organism_genes[org] = [
            (_intern(c.replicon), c.lo, c.hi, _intern(c.strand))
            for c in pgdb.gene_index.values()
        ]

    return pathway_data, organism_genes, pathway_names, organism_meta


def _run_analysis_core(pathway_data, organism_genes, pathway_names,
                       organism_meta, *, max_gap, seed, n_null, n_mc,
                       verbose, data_root_label, n_requested, t0=None):
    """Shared analysis body behind :func:`run_analysis` and
    :func:`run_analysis_from_pgdbs`.

    Consumes the already-collected ``(pathway_data, organism_genes,
    pathway_names, organism_meta)`` structures and runs pathway selection,
    per-pathway scoring, the empirical null model, and summary assembly.
    ``data_root_label`` and ``n_requested`` feed only the ``config`` block (for
    provenance). Returns the full result dict.
    """
    if t0 is None:
        t0 = time.time()
    if verbose:
        print(f"Distinct pathways seen: {len(pathway_data)}; "
              f"selecting analyzable pathways ...", flush=True)

    results: dict[str, dict] = {}
    needed: dict[str, set] = {}
    for pid, org_map in pathway_data.items():
        n_org = len(org_map)
        n_ge2 = sum(1 for ts in org_map.values() if len(ts) >= 2)
        if n_org < 2 or n_ge2 < 2:
            continue
        res = analyze_pathway(pid, org_map, max_gap)
        res["name"] = pathway_names.get(pid, "")
        results[pid] = res
        for org, ts in org_map.items():
            if len(ts) >= 2:
                needed.setdefault(org, set()).add(len(ts))

    if verbose:
        print(f"Analyzable pathways: {len(results)}; building null cache ...",
              flush=True)
    rng = random.Random(seed)
    cache = build_null_cache(organism_genes, needed, max_gap, n_null, rng)

    if verbose:
        print("Computing per-pathway null significance ...", flush=True)
    for pid, res in results.items():
        null = pathway_null(pathway_data[pid], cache, max_gap, rng, n_mc)
        res["null"] = null
        res.pop("_per_org_full", None)

    # ---- round for serialisation ----
    for pid in results:
        results[pid] = _round_floats(results[pid])

    # ---- summary ----
    n_analyzed = len(results)
    level_counts = Counter(r["conservation_level"] for r in results.values())
    level_dist = {
        lvl: {
            "count": level_counts.get(lvl, 0),
            "pct": (100.0 * level_counts.get(lvl, 0) / n_analyzed)
            if n_analyzed else 0.0,
        }
        for lvl in ("HIGH", "MEDIUM", "LOW", "VERY_LOW")
    }
    n_order_conserved = sum(1 for r in results.values() if r["order_conserved"])
    obs_scores = [r["cluster_score"] for r in results.values()
                  if r["cluster_score"] is not None]
    null_scores = [r["null"]["null_cluster_score"] for r in results.values()
                   if r.get("null") and r["null"]["null_cluster_score"] is not None]

    high = [r for r in results.values() if r["conservation_level"] == "HIGH"]
    high_sig = sum(
        1 for r in high
        if r.get("null") and r["null"]["p_value"] is not None
        and r["null"]["p_value"] < 0.05
    )
    all_sig = sum(
        1 for r in results.values()
        if r.get("null") and r["null"]["p_value"] is not None
        and r["null"]["p_value"] < 0.05
    )

    summary = {
        "n_pathways_analyzed": n_analyzed,
        "n_distinct_pathways_seen": len(pathway_data),
        "n_organisms": len(organism_meta),
        "conservation_level_distribution": _round_floats(level_dist, 1),
        "medium_plus_high_count":
            level_counts.get("HIGH", 0) + level_counts.get("MEDIUM", 0),
        "medium_plus_high_pct": _round_floats(
            100.0 * (level_counts.get("HIGH", 0) + level_counts.get("MEDIUM", 0))
            / n_analyzed, 1) if n_analyzed else 0.0,
        "n_order_conserved": n_order_conserved,
        "observed_mean_cluster_score": _round_floats(_mean(obs_scores)),
        "null_mean_cluster_score": _round_floats(_mean(null_scores)),
        "n_high": len(high),
        "n_high_significant_p005": high_sig,
        "frac_high_significant_p005": _round_floats(
            high_sig / len(high), 4) if high else None,
        "n_all_significant_p005": all_sig,
    }

    null_model = {
        "description": (
            "Per (organism, k) empirical null: mean cluster_ratio of "
            f"{n_null} random gene sets of size k drawn without replacement "
            f"from the organism's full gene list, clustered co-directionally "
            f"(same strand) at max_gap={max_gap}. "
            f"Pathway p-value from {n_mc} Monte-Carlo draws averaging one random "
            "per-organism null sample per qualifying organism (add-one smoothed)."
        ),
        "seed": seed,
        "n_null_samples": n_null,
        "n_mc": n_mc,
        "observed_mean_cluster_score": _round_floats(_mean(obs_scores)),
        "null_mean_cluster_score": _round_floats(_mean(null_scores)),
        "separation": _round_floats(
            (_mean(obs_scores) or 0) - (_mean(null_scores) or 0)),
        "n_high": len(high),
        "n_high_significant_p005": high_sig,
        "frac_high_significant_p005": _round_floats(
            high_sig / len(high), 4) if high else None,
        "n_all_significant_p005": all_sig,
        "frac_all_significant_p005": _round_floats(
            all_sig / n_analyzed, 4) if n_analyzed else None,
    }

    # ---- top conserved + case studies ----
    ranked = sorted(
        results.values(),
        key=lambda r: (
            r["synteny_score"] if r["synteny_score"] is not None else -1,
            r["cluster_score"] if r["cluster_score"] is not None else -1,
        ),
        reverse=True,
    )
    top_conserved = [r["pathway_id"] for r in ranked[:20]]
    case_studies = [
        r["pathway_id"] for r in ranked
        if r["conservation_level"] == "HIGH" and r["order_conserved"]
    ]

    config = {
        "metric": "real chromosomal synteny conservation (coordinate-based, co-directional)",
        "method_version": "v2_codirectional",
        "max_gap": max_gap,
        "n_organisms": len(organism_meta),
        "seed": seed,
        "n_null_samples": n_null,
        "n_mc": n_mc,
        "synteny_score_weights": {"cluster": 0.6, "order": 0.4},
        "conservation_level_thresholds": {
            "HIGH": ">=0.7", "MEDIUM": "0.5-0.7", "LOW": "0.3-0.5",
            "VERY_LOW": "<0.3",
        },
        "order_conserved_threshold": 0.7,
        "clustering_rule": (
            "same replicon + same strand + gap(next.lo-prev.hi) <= max_gap "
            "(v2 co-directional; v1 was proximity-only without strand requirement)"
        ),
        "cluster_score_v1_note": (
            "this run is v2; cluster_score formula and level thresholds match v1 "
            "for comparability"
        ),
        "data_root": data_root_label,
        "n_organisms_requested": n_requested,
        "runtime_seconds": round(time.time() - t0, 1),
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    return {
        "config": config,
        "organisms": organism_meta,
        "summary": summary,
        "null_model": null_model,
        "pathways": results,
        "top_conserved": top_conserved,
        "case_studies": case_studies,
    }


def run_analysis(organisms, data_root=DATA_ROOT, max_gap=DEFAULT_MAX_GAP,
                 seed=DEFAULT_SEED, n_null=N_NULL_SAMPLES, n_mc=N_MC,
                 verbose=True):
    """Run the full synteny-conservation analysis and return a result dict.

    ``organisms`` is an iterable of PGDB directory names (strings) or entry dicts
    (see :func:`normalize_organisms`); ``data_root`` is the BioCyc PGDB source
    tree they live under. Returns ``{"config", "organisms", "summary",
    "null_model", "pathways", "top_conserved", "case_studies"}``.
    """
    t0 = time.time()
    selected = normalize_organisms(organisms)
    if verbose:
        print("Collecting pathway/gene data (one organism at a time) ...",
              flush=True)
    pathway_data, organism_genes, pathway_names, organism_meta = \
        collect_pathway_data(selected, data_root=data_root, max_gap=max_gap)
    return _run_analysis_core(
        pathway_data, organism_genes, pathway_names, organism_meta,
        max_gap=max_gap, seed=seed, n_null=n_null, n_mc=n_mc, verbose=verbose,
        data_root_label=str(data_root), n_requested=len(selected), t0=t0,
    )


def run_analysis_from_pgdbs(pgdbs, max_gap=DEFAULT_MAX_GAP, seed=DEFAULT_SEED,
                            n_null=N_NULL_SAMPLES, n_mc=N_MC, verbose=True):
    """Run the synteny-conservation analysis over in-memory ``PGDB`` objects.

    BioCyc-free counterpart of :func:`run_analysis`: ``pgdbs`` is an iterable of
    :class:`~synpal.models.PGDB` objects (e.g. from
    :func:`synpal.generic_io.load_generic_organism`). Collection is done by
    :func:`collect_pathway_data_from_pgdbs`; everything downstream (scoring,
    null model, summary) is identical. Returns the same result dict.
    """
    t0 = time.time()
    pgdbs = list(pgdbs)
    if verbose:
        print("Collecting pathway/gene data from in-memory PGDBs ...",
              flush=True)
    pathway_data, organism_genes, pathway_names, organism_meta = \
        collect_pathway_data_from_pgdbs(pgdbs, max_gap=max_gap)
    return _run_analysis_core(
        pathway_data, organism_genes, pathway_names, organism_meta,
        max_gap=max_gap, seed=seed, n_null=n_null, n_mc=n_mc, verbose=verbose,
        data_root_label="(in-memory PGDBs; generic GTF/GFF + FASTA input)",
        n_requested=len(pgdbs), t0=t0,
    )


# --------------------------------------------------------------------------- #
# human-readable summary text
# --------------------------------------------------------------------------- #
def _fmt(x, nd=3):
    return f"{x:.{nd}f}" if isinstance(x, (int, float)) else "NA"


def format_summary_txt(result) -> str:
    """Render the headline ``synteny_summary.txt`` from a run_analysis result."""
    cfg = result["config"]
    s = result["summary"]
    nm = result["null_model"]
    pathways = result["pathways"]
    lines: list[str] = []
    w = lines.append

    w("=" * 78)
    w("SynGen re-analysis: REAL chromosomal synteny conservation of metabolic")
    w("pathways across representative prokaryotes")
    w("=" * 78)
    w("")
    w("CONFIG")
    w(f"  method_version:                             {cfg.get('method_version', 'v1')}")
    w(f"  organisms (one representative per species): {cfg['n_organisms']}")
    w(f"  max intergenic gap (max_gap):               {cfg['max_gap']} bp")
    w(f"  clustering: same-replicon + same-strand + gap<=max_gap (co-directional)")
    w(f"  random seed:                                {cfg['seed']}")
    w(f"  synteny_score = 0.6*cluster_score + 0.4*order_score")
    w(f"                  (= cluster_score when order_score is unavailable)")
    w(f"  conservation_level (on cluster_score): "
      f"HIGH>=0.7, MEDIUM 0.5-0.7, LOW 0.3-0.5, VERY_LOW<0.3")
    w(f"  (cluster_score formula/thresholds match v1; this run is v2 co-directional)")
    w(f"  generated: {cfg['generated']}  runtime: {cfg['runtime_seconds']}s")
    w("")
    w("HEADLINE")
    w(f"  distinct pathways seen in any organism: {s['n_distinct_pathways_seen']}")
    w(f"  analyzable pathways (>=2 orgs, >=2 genes in >=2 orgs): "
      f"{s['n_pathways_analyzed']}")
    w("")
    w("  conservation_level distribution (by cluster_score):")
    for lvl in ("HIGH", "MEDIUM", "LOW", "VERY_LOW"):
        d = s["conservation_level_distribution"][lvl]
        w(f"    {lvl:<9} {d['count']:5d}  ({d['pct']:.1f}%)")
    w(f"    -> MEDIUM+HIGH: {s['medium_plus_high_count']} "
      f"({s['medium_plus_high_pct']:.1f}%)")
    w(f"  order_conserved (order_score>=0.7): {s['n_order_conserved']}")
    w("")
    w("NULL MODEL (is clustering stronger than chance?)")
    w(f"  observed mean cluster_score: {_fmt(nm['observed_mean_cluster_score'])}")
    w(f"  null mean cluster_score:     {_fmt(nm['null_mean_cluster_score'])}")
    w(f"  separation (observed - null): {_fmt(nm['separation'])}")
    w(f"  HIGH pathways significant vs null (p<0.05): "
      f"{nm['n_high_significant_p005']}/{nm['n_high']} "
      f"({_fmt(nm['frac_high_significant_p005'], 3) if nm['frac_high_significant_p005'] is not None else 'NA'})")
    w(f"  ALL pathways significant vs null (p<0.05): "
      f"{nm['n_all_significant_p005']}/{s['n_pathways_analyzed']} "
      f"({_fmt(nm['frac_all_significant_p005'], 3) if nm['frac_all_significant_p005'] is not None else 'NA'})")
    w(f"  ({nm['description']})")
    w("")
    w("TOP 20 MOST-CONSERVED PATHWAYS (ranked by synteny_score)")
    w("-" * 78)
    hdr = (f"  {'pathway_id':<14} {'nOrg':>4} {'clust':>6} {'order':>6} "
           f"{'strand':>6} {'gap':>6}  dominant cluster (organism)")
    w(hdr)
    for pid in result["top_conserved"]:
        r = pathways[pid]
        dom = r["dominant_cluster"]
        if dom:
            dom_s = (f"{'->'.join(dom['genes'])} "
                     f"[{dom['strand']}, {dom['organism']}]")
        else:
            dom_s = "(no cluster >=2)"
        name = r.get("name", "")
        if len(name) > 34:
            name = name[:31] + "..."
        w(f"  {pid:<14} {r['n_organisms']:>4} "
          f"{_fmt(r['cluster_score'], 3):>6} {_fmt(r['order_score'], 3):>6} "
          f"{_fmt(r['strand_score'], 3):>6} "
          f"{(str(int(r['mean_cluster_gap'])) if isinstance(r['mean_cluster_gap'], (int, float)) else 'NA'):>6}  "
          f"{dom_s}")
        w(f"      name: {name}")
    w("")
    w("PRIME CASE-STUDY CANDIDATES (HIGH cluster AND order_conserved)")
    w("-" * 78)
    cs = result["case_studies"]
    if not cs:
        w("  (none)")
    for pid in cs[:40]:
        r = pathways[pid]
        dom = r["dominant_cluster"]
        dom_s = (f"{'->'.join(dom['genes'])}" if dom else "(no cluster)")
        w(f"  {pid:<14} clust={_fmt(r['cluster_score'], 3)} "
          f"order={_fmt(r['order_score'], 3)} nOrg={r['n_organisms']} "
          f"{dom_s}  | {r.get('name', '')}")
    if len(cs) > 40:
        w(f"  ... and {len(cs) - 40} more")
    w("")
    w("HONEST COMPARISON TO THE OLD RESULT")
    w("-" * 78)
    w("  OLD metric: 370 pathways, 78.9% MEDIUM+HIGH -- but scored on the COLUMN")
    w("    order of genes in pathways.col (a BioCyc table-layout artefact with NO")
    w("    relation to the chromosome), across 69 PGDBs that wrongly included")
    w("    plants/animals/fungi/protists and the MetaCyc reference DB.")
    w(f"  NEW metric (this run): {s['n_pathways_analyzed']} analyzable pathways "
      f"across {cfg['n_organisms']} prokaryotes,")
    w(f"    scored on REAL chromosomal coordinates: {s['medium_plus_high_pct']:.1f}% "
      f"MEDIUM+HIGH by cluster_score")
    w(f"    ({s['conservation_level_distribution']['HIGH']['count']} HIGH, "
      f"{s['conservation_level_distribution']['MEDIUM']['count']} MEDIUM, "
      f"{s['conservation_level_distribution']['LOW']['count']} LOW, "
      f"{s['conservation_level_distribution']['VERY_LOW']['count']} VERY_LOW).")
    w("    These numbers are NOT meant to match the old 78.9% -- they measure a")
    w("    different, real thing. The null model above shows whether the observed")
    w("    clustering exceeds chance. Name-based common-gene matching understates")
    w("    true orthology (documented limitation), so order_score is conservative.")
    w("")
    return "\n".join(lines)
