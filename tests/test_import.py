"""The package imports and exposes its public API."""
import synpal


def test_import_and_version():
    assert synpal.__version__


def test_public_api_present():
    for name in ("design_pathway", "run_scan", "lookup_genes", "tier_summary"):
        assert callable(getattr(synpal, name)), name


def test_building_blocks_present():
    for name in ("DesignPipeline", "GeneCoord", "load_pgdb", "compute_clusters",
                 "extract_cluster_with_flanking", "rev_comp"):
        assert hasattr(synpal, name), name


def test_primers_module_importable():
    from synpal import primers
    from synpal.design import PRIMER_METHOD, PRIMER_LIMITATION

    assert primers.PRIMER_METHOD == "wallace_heuristic_v1"
    assert PRIMER_METHOD == primers.PRIMER_METHOD
    assert PRIMER_LIMITATION
    assert primers.simple_tm("ATGC") == 12.0  # 2*(A+T)+4*(G+C) = 2*2+4*2


def test_cli_main_importable():
    from synpal.cli import main
    assert callable(main)
