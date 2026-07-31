"""Tests for the generic (BioCyc-free) input path: GTF/GFF + FASTA + pathways.

Covers the parsers (:mod:`synpal.generic_io`), PGDB assembly, cross-species
conservation from in-memory PGDBs, design from the user's own FASTA, and the
``synpal analyze`` CLI -- all on the tiny self-consistent dataset under
``examples/generic/`` (no BioCyc data required, so these always run).
"""
from pathlib import Path

import pytest

from synpal.cli import main
from synpal.design import DesignPipeline
from synpal.generic_io import (
    build_pgdb_from_inputs,
    load_generic_organism,
    parse_fasta,
    parse_gtf_genes,
    read_pathways_file,
)
from synpal.models import GeneCoord
from synpal.synteny import (
    collect_pathway_data_from_pgdbs,
    run_analysis_from_pgdbs,
)

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "generic"

# (organism dir, annotation file) -- alpha=GTF, beta=GFF3, gamma=CDS-only GTF
ORGS = [
    ("org_alpha", "annotation.gtf"),
    ("org_beta", "annotation.gff"),
    ("org_gamma", "annotation.gtf"),
]


# --------------------------------------------------------------------------- #
# helpers / fixtures
# --------------------------------------------------------------------------- #
def _write(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


@pytest.fixture(scope="module")
def example_pgdbs():
    """(pgdbs, genomes) built from the examples/generic dataset."""
    pgdbs, genomes = [], {}
    for name, annot in ORGS:
        d = EXAMPLES / name
        genes = parse_gtf_genes(d / annot)
        genome = parse_fasta(d / "genome.fasta")
        pathways = read_pathways_file(d / "pathways.txt")
        pgdbs.append(build_pgdb_from_inputs(genes, pathways, name, pgdb_dir=name))
        genomes[name] = genome
    return pgdbs, genomes


# --------------------------------------------------------------------------- #
# GTF / GFF3 parsing
# --------------------------------------------------------------------------- #
def test_parse_gtf_genes_basic(tmp_path):
    gtf = _write(tmp_path, "a.gtf", (
        '##comment\n'
        'chr1\tsrc\tgene\t100\t500\t.\t+\t.\tgene_id "g1"; gene_name "symA";\n'
        'chr1\tsrc\tCDS\t100\t500\t.\t+\t0\tgene_id "g1"; gene_name "symA";\n'
        'chr2\tsrc\tgene\t900\t300\t.\t-\t.\tgene_id "g2";\n'
    ))
    genes = parse_gtf_genes(gtf)
    # CDS of g1 collapses into its gene feature (no duplicate locus).
    assert set(genes) == {"g1", "g2"}
    g1 = genes["g1"]
    assert (g1.symbol, g1.replicon, g1.lo, g1.hi, g1.strand) == \
        ("symA", "chr1", 100, 500, "+")
    # g2 has no gene_name -> symbol falls back to uid; lo/hi normalised.
    g2 = genes["g2"]
    assert (g2.symbol, g2.replicon, g2.lo, g2.hi, g2.strand) == \
        ("g2", "chr2", 300, 900, "-")


def test_parse_gff3_genes_with_transcript(tmp_path):
    gff = _write(tmp_path, "a.gff", (
        '##gff-version 3\n'
        'ctg1\tsrc\tgene\t10\t90\t.\t+\t.\tID=gene1;Name=abc\n'
        'ctg1\tsrc\tmRNA\t10\t90\t.\t+\t.\tID=mrna1;Parent=gene1\n'
        'ctg1\tsrc\tCDS\t10\t50\t.\t+\t0\tID=cds1;Parent=mrna1\n'
        'ctg1\tsrc\tCDS\t60\t90\t.\t+\t0\tID=cds2;Parent=mrna1\n'
    ))
    genes = parse_gtf_genes(gff)
    # The two CDS rows resolve (via the mRNA parent) to the one gene feature.
    assert set(genes) == {"gene1"}
    g = genes["gene1"]
    assert (g.symbol, g.replicon, g.lo, g.hi, g.strand) == ("abc", "ctg1", 10, 90, "+")


def test_parse_gff3_cds_only_merge(tmp_path):
    gff = _write(tmp_path, "a.gff", (
        '##gff-version 3\n'
        'ctg\tsrc\tCDS\t100\t200\t.\t-\t0\tID=c1;gene=xyz\n'
        'ctg\tsrc\tCDS\t300\t450\t.\t-\t1\tID=c2;gene=xyz\n'
        'ctg\tsrc\texon\t100\t200\t.\t-\t.\tID=e1;gene=xyz\n'  # ignored type
    ))
    genes = parse_gtf_genes(gff)
    # No gene feature -> CDS merged per gene into min-start/max-end.
    assert set(genes) == {"xyz"}
    g = genes["xyz"]
    assert (g.symbol, g.lo, g.hi, g.strand) == ("xyz", 100, 450, "-")


def test_parse_gtf_robust_to_malformed_rows(tmp_path):
    gtf = _write(tmp_path, "a.gtf", (
        '# leading comment\n'
        '\n'
        'chr1\tsrc\tgene\t10\t20\t.\t+\t.\tgene_id "ok";\n'
        'chr1\tsrc\tgene\tnotanumber\t20\t.\t+\t.\tgene_id "bad";\n'  # bad coords
        'chr1\tsrc\tgene\t30\t40\n'                                     # too few cols
        'chr1\tsrc\tregion\t1\t100\t.\t+\t.\tID=r1;\n'                  # ignored type
    ))
    genes = parse_gtf_genes(gtf)
    assert set(genes) == {"ok"}


# --------------------------------------------------------------------------- #
# FASTA parsing
# --------------------------------------------------------------------------- #
def test_parse_fasta_keyed_by_first_token(tmp_path):
    fa = _write(tmp_path, "g.fasta", ">chr1 some description\nACGT\nACGT\n>chr2\nNNNN\n")
    seqs = parse_fasta(fa)
    assert seqs == {"chr1": "ACGTACGT", "chr2": "NNNN"}


# --------------------------------------------------------------------------- #
# pathways file parsing
# --------------------------------------------------------------------------- #
def test_read_pathways_file_formats(tmp_path):
    pf = _write(tmp_path, "p.txt", (
        '# comment line\n'
        'pathway_id\tgenes\n'          # header row -> skipped
        'PWY1 g1 g2 g3\n'              # one pathway per line
        'PWY2\tgA\n'                   # 2-column TSV, grouped over two rows
        'PWY2\tgB\n'
        '\n'
        'PWY3\ta,b,c\n'                # comma separated genes
    ))
    pathways = read_pathways_file(pf)
    assert pathways["PWY1"] == ["g1", "g2", "g3"]
    assert pathways["PWY2"] == ["gA", "gB"]
    assert pathways["PWY3"] == ["a", "b", "c"]
    assert "pathway_id" not in pathways


# --------------------------------------------------------------------------- #
# PGDB assembly
# --------------------------------------------------------------------------- #
def test_build_pgdb_from_inputs_maps_symbols():
    genes = {
        "u1": GeneCoord("u1", "geneA", "chr1", 10, 20, "+"),
        "u2": GeneCoord("u2", "geneB", "chr1", 30, 40, "+"),
    }
    pathways = {"PWY": ["geneA", "geneB", "missing"]}
    pgdb = build_pgdb_from_inputs(genes, pathways, "myorg")
    assert pgdb.organism == "myorg" and pgdb.pgdb_dir == "myorg"
    assert pgdb.symbol_index == {"geneA": "u1", "geneB": "u2"}
    assert pgdb.replicons == {"chr1"}
    pw = pgdb.pathways[0]
    assert [g.name for g in pw.genes] == ["geneA", "geneB", "missing"]
    assert pw.genes[0].coord is genes["u1"]
    assert pw.genes[1].uid == "u2"
    assert pw.genes[2].coord is None  # unknown symbol stays unmapped


def test_load_generic_organism(tmp_path):
    gtf = _write(tmp_path, "a.gtf",
                 'c1\ts\tgene\t5\t15\t.\t+\t.\tgene_id "g"; gene_name "g";\n')
    fa = _write(tmp_path, "g.fa", ">c1\nACGTACGTACGTACGTACGT\n")
    pf = _write(tmp_path, "p.txt", "PWY g\n")
    pgdb = load_generic_organism(gtf, fa, pf, "orgX")
    assert pgdb.organism == "orgX"
    assert pgdb.pathways[0].genes[0].coord is not None


# --------------------------------------------------------------------------- #
# end-to-end on the examples dataset
# --------------------------------------------------------------------------- #
def test_example_annotations_self_consistent(example_pgdbs):
    pgdbs, genomes = example_pgdbs
    assert len(pgdbs) == 3
    for pgdb in pgdbs:
        # every gene lies within its replicon sequence
        for c in pgdb.gene_index.values():
            assert 1 <= c.lo <= c.hi <= len(genomes[pgdb.pgdb_dir][c.replicon])
        # every pathway gene resolved to a coordinate
        for pw in pgdb.pathways:
            assert all(g.coord is not None for g in pw.genes), \
                (pgdb.pgdb_dir, pw.pathway_id)


def test_collect_pathway_data_from_pgdbs(example_pgdbs):
    pgdbs, _ = example_pgdbs
    pathway_data, organism_genes, pathway_names, organism_meta = \
        collect_pathway_data_from_pgdbs(pgdbs)
    assert set(pathway_data) == {"CAROTENE-PWY", "SCATTER-PWY"}
    assert len(pathway_data["CAROTENE-PWY"]) == 3       # present in all orgs
    assert len(organism_genes) == 3 and len(organism_meta) == 3
    assert pathway_names["CAROTENE-PWY"] == "CAROTENE-PWY"


def test_example_conservation_levels(example_pgdbs):
    pgdbs, _ = example_pgdbs
    result = run_analysis_from_pgdbs(pgdbs, n_null=50, n_mc=100, verbose=False)
    pathways = result["pathways"]
    assert set(pathways) == {"CAROTENE-PWY", "SCATTER-PWY"}

    car = pathways["CAROTENE-PWY"]
    assert car["conservation_level"] == "HIGH"
    assert car["cluster_score"] >= 0.7
    assert car["order_conserved"] is True

    sca = pathways["SCATTER-PWY"]
    assert sca["conservation_level"] in ("LOW", "VERY_LOW")
    assert sca["cluster_score"] < 0.5


def test_example_design_outputs(example_pgdbs, tmp_path):
    pgdbs, genomes = example_pgdbs
    pipeline = DesignPipeline()
    for pgdb in pgdbs:
        pipeline.register_organism(pgdb, genomes[pgdb.pgdb_dir])
    organism_set = [p.pgdb_dir for p in pgdbs]

    # Conserved pathway -> design-ready (T1), all four outputs produced.
    report = pipeline.design_pathway("CAROTENE-PWY", organism_set,
                                     outdir=str(tmp_path))
    assert not report.get("error"), report.get("error")
    assert report["tier"] == "T1"
    paths = report["output_paths"]
    for key in ("fasta", "gff", "gbk", "primers"):
        p = Path(paths[key])
        assert p.exists() and p.stat().st_size > 0, f"{key} missing/empty: {p}"
    fasta = Path(paths["fasta"]).read_text(encoding="utf-8")
    assert fasta.startswith(">")
    gff = Path(paths["gff"]).read_text(encoding="utf-8")
    assert gff.startswith("##gff-version 3")
    gbk = Path(paths["gbk"]).read_text(encoding="utf-8")
    assert "LOCUS" in gbk and gbk.rstrip().endswith("//")
    # The construct's genes are the conserved carotene symbols.
    built = {g["symbol"] for g in report["construct"]["gene_feature_list"]}
    assert built == {"crtE", "crtB", "crtI", "crtY"}
    # The FASTA construct is real DNA (ACGT only) sourced from the user genome.
    seq_lines = [ln for ln in fasta.splitlines()[1:] if ln and not ln.startswith(">")]
    assert set("".join(seq_lines)) <= set("ACGT")

    # Scattered pathway -> T4, no construct written.
    sca = pipeline.design_pathway("SCATTER-PWY", organism_set,
                                  outdir=str(tmp_path))
    assert sca["tier"] == "T4"
    assert sca["output_paths"] == {}


def test_cli_analyze_end_to_end(tmp_path, capsys):
    outdir = tmp_path / "out"
    rc = main(["analyze", "--organisms-json", str(EXAMPLES / "organisms.json"),
               "--outdir", str(outdir)])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert (outdir / "synteny_scan.json").exists()
    assert (outdir / "synteny_summary.txt").exists()
    designs = outdir / "designs"
    assert (designs / "CAROTENE-PWY_T1.fasta").exists()
    assert (designs / "CAROTENE-PWY_T1.gbk").exists()
    assert (designs / "CAROTENE-PWY_T1.gff").exists()
    assert (designs / "CAROTENE-PWY_T1.primers.tsv").exists()
    assert "ANALYSIS COMPLETE" in out


def test_cli_analyze_organism_flag_mode(tmp_path, capsys):
    outdir = tmp_path / "out2"
    args = ["analyze", "--outdir", str(outdir)]
    for name, annot in ORGS:
        d = EXAMPLES / name
        spec = f"{name}={d / annot}:{d / 'genome.fasta'}:{d / 'pathways.txt'}"
        args += ["--organism", spec]
    rc = main(args)
    out = capsys.readouterr().out
    assert rc == 0, out
    assert (outdir / "designs" / "CAROTENE-PWY_T1.fasta").exists()
