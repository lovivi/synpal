"""Command-line interface for SynPAL (standard-library ``argparse`` only).

Commands
--------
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
from .synteny import DATA_ROOT, DEFAULT_MAX_GAP, format_summary_txt, run_analysis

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
                    "constructs from BioCyc PGDBs or a prebuilt synpal.db.",
    )
    parser.add_argument("--version", action="version",
                        version=f"synpal {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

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
