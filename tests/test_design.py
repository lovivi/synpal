"""End-to-end design test -- only runs when the BioCyc data tree is mounted.

Skips gracefully when ``/mnt/i`` (or ``$BIOCYC_DATA_ROOT``) is absent, since the
design pipeline parses live PGDB flat files.
"""
import os
from pathlib import Path

import pytest

import synpal

DATA_ROOT = Path(os.environ.get("BIOCYC_DATA_ROOT", "/mnt/i/U盘备份/bk_D/data_tier12"))
ORGANISMS = ["ecocyc", "pdif272563cyc"]

HAVE_BIOCYC = all((DATA_ROOT / d).exists() for d in ORGANISMS)

pytestmark = pytest.mark.skipif(
    not HAVE_BIOCYC, reason=f"BioCyc data not mounted at {DATA_ROOT}"
)


def test_design_pwy0_1324_writes_outputs(tmp_path):
    report = synpal.design_pathway(
        "PWY0-1324", ORGANISMS, data_root=str(DATA_ROOT), outdir=str(tmp_path)
    )
    assert not report.get("error"), report.get("error")
    assert report["tier"] in ("T1", "T2", "T3")

    paths = report["output_paths"]
    for key in ("fasta", "gff", "gbk", "primers"):
        p = Path(paths[key])
        assert p.exists(), f"{key} not written: {p}"
        assert p.stat().st_size > 0, f"{key} is empty: {p}"

    # FASTA starts with a header and contains sequence; GBK is terminated by //
    fasta = Path(paths["fasta"]).read_text(encoding="utf-8")
    assert fasta.startswith(">")
    gbk = Path(paths["gbk"]).read_text(encoding="utf-8")
    assert "LOCUS" in gbk and gbk.rstrip().endswith("//")
    gff = Path(paths["gff"]).read_text(encoding="utf-8")
    assert gff.startswith("##gff-version 3")
    primers_tsv = Path(paths["primers"]).read_text(encoding="utf-8")
    assert primers_tsv.startswith("fragment_id\t")
    assert "fwd" in primers_tsv and "rev" in primers_tsv
    assert report.get("primer_method") == "wallace_heuristic_v1"
    assert report["construct"].get("primer_method") == "wallace_heuristic_v1"
