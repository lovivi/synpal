#!/usr/bin/env python3
"""Generate the self-consistent synthetic GTF/GFF + FASTA example dataset.

Creates three tiny organisms (``org_alpha``, ``org_beta``, ``org_gamma``), each
with a genome FASTA, a matching annotation, and a pathway gene-list file:

* ``org_alpha`` -- GTF with ``gene`` + ``CDS`` features.
* ``org_beta``  -- GFF3 with ``gene`` + ``mRNA`` + ``CDS`` features.
* ``org_gamma`` -- GTF with ``CDS`` features ONLY (one gene split over two CDS
  rows, to exercise CDS-per-gene merging).

Two pathways are defined in every organism:

* ``CAROTENE-PWY`` (crtE crtB crtI crtY) -- a co-directional cluster on the
  large replicon in all three organisms (scores HIGH; design-ready, tier T1).
* ``SCATTER-PWY`` (scaA scaB scaC) -- genes on different replicons/strands
  (scores LOW; tier T4, no construct).

All coordinates are 1-based inclusive and lie within the FASTA lengths. The
script is deterministic (fixed seeds) and idempotent. Standard library only;
run from anywhere::

    python3 examples/generic/generate_examples.py
"""
from __future__ import annotations

import json
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent

# replicon suffix -> length (bp); each organism prefixes these with its name
REPLICON_LEN = {"chr1": 6000, "chr2": 3000}

# organism -> gene -> (replicon suffix, lo, hi, strand)
GENES = {
    "alpha": {
        "crtE": ("chr1", 500, 1400, "+"),
        "crtB": ("chr1", 1550, 2450, "+"),
        "crtI": ("chr1", 2600, 3650, "+"),
        "crtY": ("chr1", 3800, 4600, "+"),
        "scaA": ("chr1", 5200, 5700, "+"),
        "scaB": ("chr2", 400, 1000, "-"),
        "scaC": ("chr2", 2200, 2700, "+"),
        "fill1": ("chr1", 100, 400, "-"),
        "fill2": ("chr1", 4750, 5050, "+"),
        "fill3": ("chr2", 1200, 1500, "+"),
        "fill4": ("chr2", 1600, 1800, "-"),
        "fill5": ("chr2", 2800, 2950, "+"),
    },
    "beta": {
        "crtE": ("chr1", 600, 1500, "+"),
        "crtB": ("chr1", 1650, 2550, "+"),
        "crtI": ("chr1", 2700, 3750, "+"),
        "crtY": ("chr1", 3900, 4700, "+"),
        "scaB": ("chr1", 5200, 5700, "-"),
        "scaA": ("chr2", 500, 1100, "+"),
        "scaC": ("chr2", 2200, 2800, "-"),
        "fill1": ("chr1", 100, 450, "-"),
        "fill2": ("chr1", 4800, 5100, "+"),
        "fill3": ("chr2", 1300, 1600, "+"),
        "fill4": ("chr2", 1700, 1900, "-"),
        "fill5": ("chr2", 2900, 2990, "+"),
    },
    "gamma": {
        "crtE": ("chr1", 450, 1350, "+"),
        "crtB": ("chr1", 1500, 2400, "+"),   # written as two CDS rows
        "crtI": ("chr1", 2550, 3600, "+"),
        "crtY": ("chr1", 3750, 4550, "+"),
        "scaB": ("chr1", 100, 350, "-"),
        "scaA": ("chr1", 5100, 5600, "+"),
        "scaC": ("chr2", 400, 1000, "+"),
        "fill1": ("chr1", 4700, 5000, "+"),
        "fill2": ("chr2", 1200, 1500, "-"),
        "fill3": ("chr2", 1700, 2000, "+"),
        "fill4": ("chr2", 2500, 2800, "-"),
    },
}

PATHWAYS = [
    ("CAROTENE-PWY", ["crtE", "crtB", "crtI", "crtY"]),
    ("SCATTER-PWY", ["scaA", "scaB", "scaC"]),
]

_BASES = "ACGT"


def _seqid(org: str, rep: str) -> str:
    return f"{org}_{rep}"


def _random_seq(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(_BASES) for _ in range(length))


def _seed_for(org: str, rep: str) -> int:
    """Deterministic seed (str hash is randomised per process, so avoid it)."""
    return sum((i + 1) * ord(c) for i, c in enumerate(org + ":" + rep))


def _write_fasta(path: Path, org: str) -> None:
    lines: list = []
    for i, (rep, length) in enumerate(REPLICON_LEN.items()):
        seq = _random_seq(length, seed=_seed_for(org, rep))
        lines.append(f">{_seqid(org, rep)} {org} replicon {i + 1} length={length}")
        lines.extend(seq[j:j + 70] for j in range(0, length, 70))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_pathways(path: Path) -> None:
    lines = ["# pathway_id\tgenes (space separated)",
             "# CAROTENE-PWY is a conserved co-directional cluster;",
             "# SCATTER-PWY genes are on different replicons/strands."]
    for pid, genes in PATHWAYS:
        lines.append(f"{pid}\t{' '.join(genes)}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_gtf_alpha(path: Path, org: str) -> None:
    """GTF with gene + CDS features."""
    lines = ['##description: org_alpha synthetic annotation (GTF, gene+CDS)']
    for sym, (rep, lo, hi, strand) in GENES[org].items():
        sid = _seqid(org, rep)
        attrs = f'gene_id "{sym}"; gene_name "{sym}";'
        lines.append(f"{sid}\tsynpal\tgene\t{lo}\t{hi}\t.\t{strand}\t.\t{attrs}")
        cds = f'gene_id "{sym}"; gene_name "{sym}"; protein_id "{org}_{sym}";'
        lines.append(f"{sid}\tsynpal\tCDS\t{lo}\t{hi}\t.\t{strand}\t0\t{cds}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_gff_beta(path: Path, org: str) -> None:
    """GFF3 with gene + mRNA + CDS features (CDS parented to the mRNA)."""
    lines = ["##gff-version 3"]
    for sym, (rep, lo, hi, strand) in GENES[org].items():
        sid = _seqid(org, rep)
        lines.append(f"{sid}\tsynpal\tgene\t{lo}\t{hi}\t.\t{strand}\t.\t"
                     f"ID=gene-{sym};Name={sym}")
        lines.append(f"{sid}\tsynpal\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\t"
                     f"ID=mrna-{sym};Parent=gene-{sym};Name={sym}")
        lines.append(f"{sid}\tsynpal\tCDS\t{lo}\t{hi}\t.\t{strand}\t0\t"
                     f"ID=cds-{sym};Parent=mrna-{sym};Name={sym}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_gtf_gamma(path: Path, org: str) -> None:
    """GTF with CDS features only; crtB is split over two CDS rows."""
    lines = ['##description: org_gamma synthetic annotation (GTF, CDS only)']
    for sym, (rep, lo, hi, strand) in GENES[org].items():
        sid = _seqid(org, rep)
        if sym == "crtB":
            mid = (lo + hi) // 2
            rows = [(lo, mid, 0), (mid + 1, hi, 1)]
        else:
            rows = [(lo, hi, 0)]
        for a, b, frame in rows:
            attrs = f'gene_id "{sym}"; gene_name "{sym}";'
            lines.append(f"{sid}\tsynpal\tCDS\t{a}\t{b}\t.\t{strand}\t{frame}\t"
                         f"{attrs}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    writers = {
        "alpha": ("annotation.gtf", _write_gtf_alpha),
        "beta": ("annotation.gff", _write_gff_beta),
        "gamma": ("annotation.gtf", _write_gtf_gamma),
    }
    organisms_json = []
    for org, (annot_name, writer) in writers.items():
        org_dir = HERE / f"org_{org}"
        org_dir.mkdir(parents=True, exist_ok=True)
        fasta = org_dir / "genome.fasta"
        annot = org_dir / annot_name
        pathways = org_dir / "pathways.txt"
        _write_fasta(fasta, org)
        writer(annot, org)
        _write_pathways(pathways)
        organisms_json.append({
            "name": f"org_{org}",
            "gtf": str(annot.relative_to(HERE)),
            "fasta": str(fasta.relative_to(HERE)),
            "pathways": str(pathways.relative_to(HERE)),
        })
        print(f"wrote {org_dir}/{{genome.fasta, {annot_name}, pathways.txt}}")

    (HERE / "organisms.json").write_text(
        json.dumps({"organisms": organisms_json}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"wrote {HERE / 'organisms.json'}")


if __name__ == "__main__":
    main()
