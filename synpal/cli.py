"""Command-line interface for SynPAL (standard-library ``argparse`` only).

Commands
--------
* ``synpal analyze`` -- analyze + design from a user's own GTF/GFF + FASTA +
  pathway gene-list files (NO BioCyc required).
* ``synpal scan``   -- run the synteny-conservation scan (NEEDS BioCyc data).
* ``synpal design`` -- design a construct for one pathway (NEEDS BioCyc data).
* ``synpal lookup`` -- query a ``synpal.db`` for genes/clusters (offline).
* ``synpal tiers``  -- print a ``synpal.db`` tier distribution (offline).

Run ``synpal <command> -h`` for per-command options, or invoke as
``python -m synpal.cli <command> ...`` when the package is not installed.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .db import TIER_RANK, lookup_genes, tier_summary
from .design import DesignPipeline
from .generic_io import (
    build_pgdb_from_inputs,
    parse_fasta,
    parse_gtf_genes,
    read_pathways_file,
)
from .synteny import (
    DATA_ROOT,
    DEFAULT_MAX_GAP,
    format_summary_txt,
    run_analysis,
    run_analysis_from_pgdbs,
)

DEFAULT_DATA_ROOT = str(DATA_ROOT)


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _parse_organisms(spec: str):
    """Parse ``--organisms``: a JSON file path, or a CSV of PGDB dir names.

    A value ending in ``.json`` that exists as a file is loaded; it may be a
    plain list (of PGDB dir names or entry dicts) or a ``{"selected": [...]}``
    object (the ``selected_organisms.json`` layout). Anything else is split on
    commas into PGDB directory names.
    """
    spec = spec.strip()
    path = Path(spec)
    if spec.lower().endswith(".json") and path.exists():
        data = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(data, dict) and "selected" in data:
            return data["selected"]
        if isinstance(data, list):
            return data
        raise ValueError(f"unsupported organisms JSON structure in {spec}")
    return [s.strip() for s in spec.split(",") if s.strip()]


def _add_data_options(p: argparse.ArgumentParser) -> None:
    p.add_argument(
        "--data-root", default=DEFAULT_DATA_ROOT,
        help=f"BioCyc PGDB source tree (default: {DEFAULT_DATA_ROOT}; "
             f"also overridable via $BIOCYC_DATA_ROOT)",
    )
    p.add_argument(
        "--organisms", required=True,
        help="PGDB dir names as CSV (e.g. ecocyc,pdif272563cyc) OR a path to a "
             "JSON file (list of dirs, or a {'selected': [...]} object)",
    )
    p.add_argument("--max-gap", type=int, default=DEFAULT_MAX_GAP,
                   help=f"intergenic gap (bp) for clustering (default {DEFAULT_MAX_GAP})")
    p.add_argument("--outdir", required=True, help="output directory")


# --------------------------------------------------------------------------- #
# command handlers
# --------------------------------------------------------------------------- #
def cmd_scan(args: argparse.Namespace) -> int:
    """Run the synteny scan; write a results JSON + a human-readable summary."""
    organisms = _parse_organisms(args.organisms)
    if not organisms:
        print("error: no organisms given", file=sys.stderr)
        return 2

    result = run_analysis(
        organisms, data_root=args.data_root, max_gap=args.max_gap,
        seed=args.seed, verbose=True,
    )

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    json_path = outdir / "synteny_scan.json"
    txt_path = outdir / "synteny_summary.txt"
    json_path.write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    txt_path.write_text(format_summary_txt(result), encoding="utf-8")

    s = result["summary"]
    print("\nSCAN COMPLETE")
    print(f"  organisms:            {result['config']['n_organisms']}")
    print(f"  pathways analyzed:    {s['n_pathways_analyzed']}")
    print(f"  MEDIUM+HIGH:          {s['medium_plus_high_count']} "
          f"({s['medium_plus_high_pct']:.1f}%)")
    print(f"  results JSON:         {json_path}")
    print(f"  summary TXT:          {txt_path}")
    return 0


def cmd_design(args: argparse.Namespace) -> int:
    """Run the design pipeline; write FASTA/GFF/GBK/primers.tsv + report JSON."""
    organisms = _parse_organisms(args.organisms)
    if not organisms:
        print("error: no organisms given", file=sys.stderr)
        return 2

    universe = None
    if getattr(args, "genes_universe", None):
        universe = {g.strip() for g in args.genes_universe.split(",") if g.strip()}
        if not universe:
            print("error: --genes-universe is empty", file=sys.stderr)
            return 2

    recommended_order = None
    if getattr(args, "recommended_order", None):
        recommended_order = [
            g.strip() for g in args.recommended_order.split(",") if g.strip()
        ]

    pipeline = DesignPipeline(data_root=args.data_root, max_gap=args.max_gap)
    report = pipeline.design_pathway(
        args.pathway, organisms, outdir=args.outdir, mode=args.mode,
        name=args.name, universe=universe, recommended_order=recommended_order,
    )

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    base = args.name or (
        f"{args.pathway}_{report['tier']}" if report.get("tier") else args.pathway
    )
    report_path = outdir / f"{base}_design_report.json"
    report_path.write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    if report.get("error"):
        print(f"DESIGN FAILED: {report['error']}", file=sys.stderr)
        print(f"  report JSON: {report_path}")
        return 1

    print("\nDESIGN COMPLETE")
    print(f"  pathway:        {report['pathway_id']}  ({report.get('name', '')})")
    print(f"  tier:           {report['tier']}")
    print(f"  species:        {report['n_species']}   modules: {report['n_modules']}")
    print(f"  sources:        {', '.join(report['source_organisms'])}")
    if report.get("construct"):
        print(f"  construct:      {report['construct']['length']} bp, "
              f"{report['construct']['n_cassettes']} cassette(s)")
        if report.get("primer_method"):
            print(f"  primers:        {report['primer_method']}")
    for key in ("fasta", "gff", "gbk", "primers"):
        if key in report["output_paths"]:
            label = "PRIMERS" if key == "primers" else key.upper()
            print(f"  {label:<13} {report['output_paths'][key]}")
    print(f"  report JSON:    {report_path}")
    return 0


# conservation levels ordered from most to least design-ready
_LEVEL_RANK = {"HIGH": 0, "MEDIUM": 1, "LOW": 2, "VERY_LOW": 3, "NA": 4}


def _split_organism_paths(spec: str) -> list:
    """Split the ``GTF:FASTA:PATHWAYS`` part of an ``--organism`` spec.

    Paths are colon-separated. A leading single-letter segment followed by a
    drive-style path (``C:\\...``) is treated as a Windows drive letter and
    rejoined, so the common one-drive case still yields three paths. For
    trickier paths use ``--organisms-json``.
    """
    parts = spec.split(":")
    if len(parts) >= 4 and len(parts[0]) == 1 and parts[0].isalpha():
        parts = [parts[0] + ":" + parts[1]] + parts[2:]
    return parts


def _collect_organism_specs(args: argparse.Namespace) -> list:
    """Gather organism specs from the three ``analyze`` input modes.

    Returns a list of ``{"name", "gtf", "fasta", "pathways"}`` dicts, merging
    repeated ``--organism NAME=GTF:FASTA:PATHWAYS``, the single-organism
    ``--gtf/--fasta/--pathways`` flags, and ``--organisms-json``.
    """
    specs: list = []

    for spec in getattr(args, "organism", None) or []:
        name, sep, paths = spec.partition("=")
        name = name.strip()
        if not sep or not name or not paths:
            raise ValueError(
                f"--organism must be NAME=GTF:FASTA:PATHWAYS, got {spec!r}"
            )
        parts = _split_organism_paths(paths)
        if len(parts) != 3:
            raise ValueError(
                f"--organism {name!r}: expected 3 colon-separated paths "
                f"(GTF:FASTA:PATHWAYS), got {len(parts)}; use --organisms-json "
                "for paths containing colons"
            )
        specs.append({"name": name, "gtf": parts[0], "fasta": parts[1],
                      "pathways": parts[2]})

    if args.gtf or args.fasta or args.pathways:
        if not (args.gtf and args.fasta and args.pathways):
            raise ValueError(
                "--gtf, --fasta and --pathways must be given together"
            )
        specs.append({"name": args.name or "organism", "gtf": args.gtf,
                      "fasta": args.fasta, "pathways": args.pathways})

    if args.organisms_json:
        json_path = Path(args.organisms_json)
        data = json.loads(json_path.read_text(encoding="utf-8"))
        if isinstance(data, dict) and "organisms" in data:
            data = data["organisms"]
        if not isinstance(data, list):
            raise ValueError(
                "--organisms-json must be a list of "
                "{name, gtf, fasta, pathways} objects"
            )

        def _resolve(p: str) -> str:
            # Relative paths in the JSON are taken relative to the JSON file.
            pp = Path(p)
            return str(pp if pp.is_absolute() else json_path.parent / pp)

        for entry in data:
            if not all(entry.get(k) for k in ("name", "gtf", "fasta", "pathways")):
                raise ValueError(
                    f"organisms-json entry needs name/gtf/fasta/pathways: {entry!r}"
                )
            specs.append({"name": entry["name"], "gtf": _resolve(entry["gtf"]),
                          "fasta": _resolve(entry["fasta"]),
                          "pathways": _resolve(entry["pathways"])})

    names = [s["name"] for s in specs]
    if len(names) != len(set(names)):
        raise ValueError(f"duplicate organism names: {sorted(names)}")
    return specs


def cmd_analyze(args: argparse.Namespace) -> int:
    """Analyze + design from generic GTF/GFF + FASTA + pathways (no BioCyc).

    Builds an in-memory PGDB per organism, runs cross-species conservation
    analysis, then runs the design pipeline for design-ready pathways (sequence
    is extracted from the user's own FASTA). Writes ``synteny_scan.json`` +
    ``synteny_summary.txt`` and a ``designs/`` subdirectory of constructs.
    """
    specs = _collect_organism_specs(args)
    if not specs:
        print("error: no organisms given (use --organism, --gtf/--fasta/"
              "--pathways, or --organisms-json)", file=sys.stderr)
        return 2

    # ---- build in-memory PGDBs + genomes -------------------------------- #
    pgdbs: list = []
    genomes: dict = {}
    for s in specs:
        genes = parse_gtf_genes(s["gtf"])
        genome = parse_fasta(s["fasta"])
        pathways = read_pathways_file(s["pathways"])
        if not genes:
            print(f"error: no genes parsed from {s['gtf']}", file=sys.stderr)
            return 1
        pgdb = build_pgdb_from_inputs(genes, pathways, s["name"],
                                      pgdb_dir=s["name"])
        pgdbs.append(pgdb)
        genomes[s["name"]] = genome
        n_mapped = sum(1 for p in pgdb.pathways for g in p.genes if g.coord)
        print(f"  loaded {s['name']:<24} genes={len(genes):5d} "
              f"replicons={len(genome):3d} pathways={len(pathways):3d} "
              f"mapped_genes={n_mapped}")

    # ---- cross-species conservation analysis ---------------------------- #
    result = run_analysis_from_pgdbs(
        pgdbs, max_gap=args.max_gap, seed=args.seed, verbose=True,
    )
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    json_path = outdir / "synteny_scan.json"
    txt_path = outdir / "synteny_summary.txt"
    json_path.write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    txt_path.write_text(format_summary_txt(result), encoding="utf-8")

    s = result["summary"]
    print("\nANALYSIS COMPLETE")
    print(f"  organisms:            {result['config']['n_organisms']}")
    print(f"  pathways analyzed:    {s['n_pathways_analyzed']}")
    print(f"  MEDIUM+HIGH:          {s['medium_plus_high_count']} "
          f"({s['medium_plus_high_pct']:.1f}%)")
    print(f"  results JSON:         {json_path}")
    print(f"  summary TXT:          {txt_path}")

    # ---- design for design-ready pathways ------------------------------- #
    pipeline = DesignPipeline(max_gap=args.max_gap)
    for pgdb in pgdbs:
        pipeline.register_organism(pgdb, genomes[pgdb.pgdb_dir])
    organism_set = [p.pgdb_dir for p in pgdbs]

    cutoff = _LEVEL_RANK[args.min_level]
    designs_dir = outdir / "designs"
    print("\nDESIGN")
    if not result["pathways"]:
        print("  no analyzable pathways (need >=2 organisms sharing a pathway "
              "with >=2 mapped genes each)")
    n_designed = 0
    for pid in sorted(result["pathways"]):
        pw = result["pathways"][pid]
        level = pw.get("conservation_level", "NA")
        if not args.design_all and _LEVEL_RANK.get(level, 4) > cutoff:
            print(f"  {pid:<18} {level:<9} cluster="
                  f"{pw.get('cluster_score')}  (skipped; below --min-level "
                  f"{args.min_level})")
            continue
        report = pipeline.design_pathway(
            pid, organism_set, outdir=designs_dir, max_gap=args.max_gap,
        )
        report_path = designs_dir / f"{pid}_design_report.json"
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(
            json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        tier = report.get("tier")
        if report.get("error"):
            print(f"  {pid:<18} {level:<9} DESIGN FAILED: {report['error']}")
            continue
        n_designed += 1
        outs = report.get("output_paths", {})
        print(f"  {pid:<18} {level:<9} tier={tier}  species="
              f"{report.get('n_species')} modules={report.get('n_modules')}")
        for key in ("fasta", "gff", "gbk", "primers"):
            if key in outs:
                print(f"      {key:<8} {outs[key]}")
    print(f"  constructs written: {n_designed}")
    return 0


def cmd_lookup(args: argparse.Namespace) -> int:
    """Query gene_cluster_index; print matching pathways/clusters."""
    genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    if not genes:
        print("error: no genes given", file=sys.stderr)
        return 2

    rows = lookup_genes(args.db, genes, min_tier=args.min_tier)
    mode = "intersection (ALL genes)" if len(genes) > 1 else "single gene"
    print(f"lookup: {', '.join(genes)}  [{mode}]  min_tier={args.min_tier or '-'}")
    if not rows:
        print("  (no matching clusters)")
        return 0

    print(f"  {len(rows)} matching cluster(s):\n")
    header = (f"  {'pathway':<18} {'tier':<4} {'level':<9} {'size':>4} "
              f"{'strand':>6}  {'cluster_order':<28} organism")
    print(header)
    print("  " + "-" * (len(header) - 2))
    shown = 0
    for r in rows:
        if args.limit and shown >= args.limit:
            print(f"  ... ({len(rows) - shown} more; use --limit 0 for all)")
            break
        order = r["cluster_order"] or ""
        if len(order) > 28:
            order = order[:25] + "..."
        score = (f"{r['cluster_score']:.3f}"
                 if isinstance(r["cluster_score"], (int, float)) else "NA")
        print(f"  {r['pathway_id']:<18} {r['tier'] or '-':<4} "
              f"{r['conservation_level'] or '-':<9} "
              f"{r['cluster_size'] or 0:>4} {r['strand'] or '-':>6}  "
              f"{order:<28} {r['organism_key']}  (score={score})")
        shown += 1

    # distinct pathways represented
    pids = sorted({r["pathway_id"] for r in rows})
    print(f"\n  pathways: {', '.join(pids)}")
    return 0


def cmd_tiers(args: argparse.Namespace) -> int:
    """Print the design-readiness tier distribution of a synpal.db."""
    summary = tier_summary(args.db)
    total = summary["total_pathways"] or 1
    print(f"Tier distribution ({summary['total_pathways']} pathways):")
    print(f"  {'tier':<6} {'count':>6} {'pct':>7}  mean_cluster_score")
    print("  " + "-" * 40)
    for t in summary["tiers"]:
        pct = 100.0 * t["count"] / total
        mean = (f"{t['mean_cluster_score']:.4f}"
                if isinstance(t["mean_cluster_score"], (int, float)) else "NA")
        print(f"  {t['tier']:<6} {t['count']:>6} {pct:>6.1f}%  {mean}")
    print("\n  T1 = single species + single module (port as one operon)")
    print("  T2 = single species, multiple modules")
    print("  T3 = heterologous (>1 species)")
    print("  T4 = scattered (no cluster covers >= 2 genes)")
    return 0


# --------------------------------------------------------------------------- #
# parser
# --------------------------------------------------------------------------- #
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="synpal",
        description="SynPAL: Synteny Informed Pathway Assembly and Layout. "
                    "Compute synteny conservation and design synthetic pathway "
                    "constructs from your own GTF/GFF + FASTA (analyze), from "
                    "BioCyc PGDBs (scan/design), or a prebuilt synpal.db "
                    "(lookup/tiers).",
    )
    parser.add_argument("--version", action="version",
                        version=f"synpal {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_analyze = sub.add_parser(
        "analyze",
        help="analyze + design from your own GTF/GFF + FASTA + pathways "
             "(no BioCyc required)")
    p_analyze.add_argument(
        "--organism", action="append", metavar="NAME=GTF:FASTA:PATHWAYS",
        help="one organism (repeatable): a name, then its annotation "
             "(GTF/GFF3), genome FASTA, and pathway gene-list file, "
             "colon-separated")
    p_analyze.add_argument("--gtf", default=None,
                           help="single-organism mode: annotation file (GTF/GFF3)")
    p_analyze.add_argument("--fasta", default=None,
                           help="single-organism mode: genome FASTA")
    p_analyze.add_argument("--pathways", default=None,
                           help="single-organism mode: pathway gene-list file")
    p_analyze.add_argument("--name", default=None,
                           help="single-organism mode: organism name "
                                "(default 'organism')")
    p_analyze.add_argument(
        "--organisms-json", default=None, metavar="PATH",
        help="JSON file: a list of {name, gtf, fasta, pathways} objects "
             "(for many organisms or paths containing colons)")
    p_analyze.add_argument("--max-gap", type=int, default=DEFAULT_MAX_GAP,
                           help=f"intergenic gap (bp) for clustering "
                                f"(default {DEFAULT_MAX_GAP})")
    p_analyze.add_argument("--seed", type=int, default=42,
                           help="null-model random seed (default 42)")
    p_analyze.add_argument(
        "--min-level", default="MEDIUM",
        choices=["HIGH", "MEDIUM", "LOW", "VERY_LOW"],
        help="design pathways at least this conserved (default MEDIUM)")
    p_analyze.add_argument("--design-all", action="store_true",
                           help="design every analyzable pathway regardless of "
                                "--min-level")
    p_analyze.add_argument("--outdir", required=True, help="output directory")
    p_analyze.set_defaults(func=cmd_analyze)

    p_scan = sub.add_parser(
        "scan", help="run the synteny-conservation scan (needs BioCyc data)")
    _add_data_options(p_scan)
    p_scan.add_argument("--seed", type=int, default=42,
                        help="null-model random seed (default 42)")
    p_scan.set_defaults(func=cmd_scan)

    p_design = sub.add_parser(
        "design", help="design a construct for one pathway (needs BioCyc data)")
    _add_data_options(p_design)
    p_design.add_argument("--pathway", required=True,
                          help="BioCyc pathway UNIQUE-ID (e.g. PWY0-1324)")
    p_design.add_argument("--name", default=None,
                          help="construct base name (default <pathway>_<tier>)")
    p_design.add_argument("--mode", default="auto",
                          choices=["auto", "reference", "completeness"],
                          help="strain-selection weight profile (default auto)")
    p_design.add_argument(
        "--genes-universe", default=None, metavar="CSV",
        help="explicit target gene set as CSV (e.g. nanA,nanE,nanK); required for "
             "multi-module T2/T3 when the default recommended order is a single "
             "operon already covered by one organism",
    )
    p_design.add_argument(
        "--recommended-order", default=None, metavar="CSV",
        help="optional transcriptional gene order as CSV for module ordering",
    )
    p_design.set_defaults(func=cmd_design)

    p_lookup = sub.add_parser(
        "lookup", help="query a synpal.db for genes/clusters (offline)")
    p_lookup.add_argument("--genes", required=True,
                          help="gene symbols, comma-separated (e.g. nanA,nanE)")
    p_lookup.add_argument("--db", required=True, help="path to synpal.db")
    p_lookup.add_argument("--min-tier", default=None, choices=list(TIER_RANK),
                          help="keep only tiers at least as design-ready as this "
                               "(e.g. T2 keeps T1,T2)")
    p_lookup.add_argument("--limit", type=int, default=0,
                          help="max rows to print (0 = all)")
    p_lookup.set_defaults(func=cmd_lookup)

    p_tiers = sub.add_parser(
        "tiers", help="print a synpal.db tier distribution (offline)")
    p_tiers.add_argument("--db", required=True, help="path to synpal.db")
    p_tiers.set_defaults(func=cmd_tiers)

    return parser


def main(argv=None) -> int:
    """CLI entry point (``synpal`` console script / ``python -m synpal.cli``)."""
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except FileNotFoundError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
