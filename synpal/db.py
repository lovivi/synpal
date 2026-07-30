"""Gene -> cluster lookup and tier summaries against a ``synpal.db``.

Standard library only (``sqlite3``). These functions work entirely offline
against a prebuilt tiered database (``reanalysis/database/synpal.db``) and do
NOT need the BioCyc source tree -- unlike :mod:`synpal.synteny` (scan) and
:mod:`synpal.design` (design), which parse PGDB flat files at runtime.

The ``gene_cluster_index`` table holds one row per gene occurrence in an
organism's largest co-directional cluster for a pathway. A *cluster* is
identified here by ``(pathway_id, organism_key, cluster_order, strand,
cluster_size)``. Multi-gene lookup intersects on that identity: a cluster is
returned only when ALL query genes occur in it (``HAVING COUNT(DISTINCT
gene_symbol) = n``).
"""
from __future__ import annotations

import sqlite3
from pathlib import Path
from typing import Optional, Sequence, Union

__all__ = ["lookup_genes", "tier_summary", "database_meta", "TIER_RANK"]

# Design-readiness ranking: T1 is the most design-ready, T4 the least.
TIER_RANK = {"T1": 1, "T2": 2, "T3": 3, "T4": 4}


def _connect(db_path: Union[str, Path]) -> sqlite3.Connection:
    """Open ``synpal.db`` read-only-ish with dict rows; raise if missing."""
    path = Path(db_path)
    if not path.exists():
        raise FileNotFoundError(f"synpal.db not found: {path}")
    con = sqlite3.connect(str(path))
    con.row_factory = sqlite3.Row
    return con


def lookup_genes(
    db_path: Union[str, Path],
    genes: Sequence[str],
    min_tier: Optional[str] = None,
) -> list:
    """Find clusters (and their pathways) containing the given gene(s).

    Parameters
    ----------
    db_path:
        Path to a ``synpal.db`` file.
    genes:
        One or more gene symbols. With a single gene, every cluster containing
        it is returned. With several genes, only clusters containing ALL of them
        are returned (set intersection on the cluster identity).
    min_tier:
        Optional worst tier to include, e.g. ``"T2"`` keeps T1 and T2 (the tiers
        at least as design-ready as T2) and drops T3/T4. Tiers rank
        T1 < T2 < T3 < T4 by design-readiness (see :data:`TIER_RANK`).

    Returns
    -------
    list of dict, one per matching cluster, with keys ``pathway_id``,
    ``pathway_name``, ``tier``, ``cluster_order`` (``--``-joined), ``strand``,
    ``cluster_size``, ``conservation_level``, ``cluster_score``,
    ``organism_key``, ``species_binomial`` and ``query_genes``.
    """
    clean = [g.strip() for g in genes if g and g.strip()]
    if not clean:
        raise ValueError("at least one gene symbol is required")
    if min_tier is not None and min_tier not in TIER_RANK:
        raise ValueError(
            f"unknown min_tier {min_tier!r}; expected one of "
            f"{', '.join(TIER_RANK)}"
        )

    con = _connect(db_path)
    try:
        placeholders = ",".join("?" * len(clean))
        sql = f"""
            SELECT pathway_id, pathway_name, organism_key, species_binomial,
                   cluster_order, strand, cluster_size, conservation_level,
                   tier, cluster_score
            FROM gene_cluster_index
            WHERE gene_symbol IN ({placeholders})
            GROUP BY pathway_id, organism_key, cluster_order, strand,
                     cluster_size, conservation_level, tier, pathway_name,
                     species_binomial, cluster_score
            HAVING COUNT(DISTINCT gene_symbol) = ?
            ORDER BY pathway_id, tier, organism_key
        """
        rows = [dict(r) for r in con.execute(sql, (*clean, len(clean)))]
    finally:
        con.close()

    if min_tier is not None:
        cutoff = TIER_RANK[min_tier]
        rows = [
            r for r in rows
            if r.get("tier") in TIER_RANK and TIER_RANK[r["tier"]] <= cutoff
        ]

    for r in rows:
        r["query_genes"] = list(clean)
    return rows


def tier_summary(db_path: Union[str, Path]) -> dict:
    """Return the design-readiness tier distribution of a ``synpal.db``.

    Returns ``{"tiers": [{tier, count, mean_cluster_score}, ...],
    "total_pathways": int}`` (one entry per tier present, ordered T1..T4).
    """
    con = _connect(db_path)
    try:
        tiers = [
            dict(r) for r in con.execute(
                "SELECT tier, COUNT(*) AS count, "
                "ROUND(AVG(cluster_score), 4) AS mean_cluster_score "
                "FROM pathways GROUP BY tier ORDER BY tier"
            )
        ]
        total = con.execute("SELECT COUNT(*) FROM pathways").fetchone()[0]
    finally:
        con.close()
    return {"tiers": tiers, "total_pathways": total}


def database_meta(db_path: Union[str, Path]) -> dict:
    """Return the ``meta`` table of a ``synpal.db`` as a ``{key: value}`` dict."""
    con = _connect(db_path)
    try:
        return {r["key"]: r["value"] for r in con.execute("SELECT * FROM meta")}
    finally:
        con.close()
