"""Offline lookups against reanalysis/database/synpal.db.

These need only the prebuilt DB (no BioCyc data). They skip gracefully if the
DB file is absent.
"""
from pathlib import Path

import pytest

import synpal
from synpal.cli import main

# reanalysis/toolkit/tests/ -> reanalysis/database/synpal.db
DB = Path(__file__).resolve().parents[2] / "database" / "synpal.db"

pytestmark = pytest.mark.skipif(not DB.exists(), reason=f"synpal.db not found: {DB}")


def test_lookup_nana_returns_pwy0_1324():
    rows = synpal.lookup_genes(str(DB), ["nanA"])
    assert rows, "nanA should match at least one cluster"
    pathway_ids = {r["pathway_id"] for r in rows}
    assert "PWY0-1324" in pathway_ids
    # every row carries the expected fields
    for r in rows:
        assert {"pathway_id", "pathway_name", "tier", "cluster_order",
                "organism_key", "conservation_level"} <= set(r)


def test_intersection_nana_nane():
    rows = synpal.lookup_genes(str(DB), ["nanA", "nanE"])
    assert rows, "nanA+nanE intersection should be non-empty"
    pathway_ids = {r["pathway_id"] for r in rows}
    assert "PWY0-1324" in pathway_ids
    # every returned cluster must actually contain BOTH genes
    for r in rows:
        genes = (r["cluster_order"] or "").split("--")
        assert "nanA" in genes and "nanE" in genes, r["cluster_order"]


def test_min_tier_filter():
    all_rows = synpal.lookup_genes(str(DB), ["nanA", "nanE"])
    t1t2 = synpal.lookup_genes(str(DB), ["nanA", "nanE"], min_tier="T2")
    assert {r["tier"] for r in t1t2} <= {"T1", "T2"}
    assert len(t1t2) <= len(all_rows)
    assert t1t2, "PWY0-1324 is T1, so a T2 cutoff must keep at least one row"


def test_tier_summary_has_four_tiers():
    summary = synpal.tier_summary(str(DB))
    tiers = {t["tier"] for t in summary["tiers"]}
    assert tiers == {"T1", "T2", "T3", "T4"}
    assert summary["total_pathways"] > 0


def test_cli_tiers_prints_four_tiers(capsys):
    rc = main(["tiers", "--db", str(DB)])
    out = capsys.readouterr().out
    assert rc == 0
    for tier in ("T1", "T2", "T3", "T4"):
        assert tier in out


def test_cli_lookup_intersection(capsys):
    rc = main(["lookup", "--genes", "nanA,nanE", "--db", str(DB)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "PWY0-1324" in out
