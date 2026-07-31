"""Generic (BioCyc-free) inputs: GTF/GFF annotation + FASTA genome + pathways.

This module lets SynPAL run on nothing more than a user's own gene annotation
(``GTF`` or ``GFF3``), the matching genome ``FASTA``, and a tiny pathway
gene-list file -- no BioCyc PGDB tree required. It converts those standard
inputs into the same in-memory :class:`~synpal.models.PGDB` the rest of the
toolkit already consumes, so the existing synteny engine
(:mod:`synpal.synteny`) and design pipeline (:mod:`synpal.design`) work
unchanged.

Standard library only.

Supported annotation formats
----------------------------
Both GTF (GFF2) and GFF3 are read from the same parser; the attribute column is
parsed generically so the two styles can even be mixed in one file:

* GTF attributes look like ``gene_id "X"; gene_name "Y";`` (quoted values).
* GFF3 attributes look like ``ID=X;Name=Y;gene=Z`` (``key=value``).

Feature handling:

* ``gene`` features are preferred and define a locus directly.
* ``mRNA``/``transcript`` features are used only to resolve a CDS ``Parent``
  back to its gene (GFF3 graphs where CDS parents are transcripts).
* ``CDS`` features are a fallback: when a locus has no ``gene`` feature, all of
  that gene's CDS rows are merged into one span (min start / max end). This
  covers prokaryotic GFF/GTF files that annotate CDS only.
* All other feature types (exon, region, etc.) are ignored.

Per locus we extract a stable ``uid`` (``gene_id`` or GFF3 ``ID``), a ``symbol``
(``gene_name`` / ``Name`` / ``gene``, falling back to the uid), the replicon
(column 1 / seqid), 1-based inclusive ``lo``/``hi`` (min/max of start/end), and
the strand (``+``/``-``). Comment (``#``) and malformed rows are skipped.

Pathway gene-list file
----------------------
A plain-text file telling the toolkit which genes form each pathway. Two
equivalent layouts are accepted (they may be mixed):

* one pathway per line -- ``PATHWAY_ID`` then its genes, separated by tabs,
  spaces and/or commas::

      CAROTENE-PWY    crtE crtB crtI crtY

* a minimal 2-column TSV grouped by pathway (one gene per row)::

      CAROTENE-PWY    crtE
      CAROTENE-PWY    crtB

Blank lines and ``#`` comments are ignored; a header row whose first field is
``pathway_id``/``pathway``/``id`` is skipped. Gene tokens must match gene
symbols (or uids) present in the annotation.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Union

from .models import GeneCoord, Pathway, PathwayGene, PGDB

__all__ = [
    "parse_gtf_genes",
    "parse_fasta",
    "read_pathways_file",
    "build_pgdb_from_inputs",
    "load_generic_organism",
]

# Feature types we act on (lower-cased). Anything else is ignored.
_GENE_TYPES = {"gene"}
_TRANSCRIPT_TYPES = {"mrna", "transcript"}
_CDS_TYPES = {"cds"}

# First-field tokens that mark a pathway-file header row (case-insensitive).
_PATHWAY_HEADER_TOKENS = {
    "pathway_id", "pathway", "pathwayid", "pathway_name", "id",
}


# --------------------------------------------------------------------------- #
# attribute parsing (GTF + GFF3 in one pass)
# --------------------------------------------------------------------------- #
def _parse_attributes(attr_str: str) -> dict:
    """Parse a GTF/GFF3 attribute column into a ``{key: value}`` dict.

    GTF pairs (``key "value"`` or ``key value``) and GFF3 pairs (``key=value``)
    are both handled; surrounding double quotes are stripped. On repeated keys
    the first value wins (matches how a locus' identity fields appear once).
    """
    attrs: dict = {}
    for part in attr_str.split(";"):
        part = part.strip()
        if not part:
            continue
        if '"' in part:
            # GTF style with a quoted value (may itself contain '=').
            key, _, value = part.partition(" ")
            value = value.strip().strip('"')
        elif "=" in part:
            # GFF3 style: key=value.
            key, _, value = part.partition("=")
            value = value.strip()
        else:
            # GTF style with an unquoted value.
            key, _, value = part.partition(" ")
            value = value.strip().strip('"')
        key = key.strip()
        if key and key not in attrs:
            attrs[key] = value
    return attrs


def _first_token(value: str) -> str:
    """GFF3 ``Parent``/``ID`` may be comma-separated; take the first entry."""
    return value.split(",")[0].strip() if value else ""


# --------------------------------------------------------------------------- #
# GTF / GFF3 gene parsing
# --------------------------------------------------------------------------- #
def parse_gtf_genes(path: Union[str, Path]) -> dict:
    """Parse a GTF or GFF3 annotation into ``{uid: GeneCoord}``.

    ``gene`` features define a locus directly; ``CDS`` features are merged per
    gene (min start / max end) and used only for loci that have no ``gene``
    feature (see the module docstring). Coordinates are 1-based inclusive with
    ``lo <= hi``; the replicon is column 1 (seqid) and matches the FASTA header
    token. Comment (``#``) and malformed rows are skipped silently.
    """
    path = Path(path)
    genes: dict = {}          # uid -> info dict (from gene features)
    gene_order: list = []     # first-seen uid order, for stable output
    transcripts: dict = {}    # transcript id -> gene uid (GFF3 graphs)
    cds_groups: dict = {}     # raw grouping key -> merged info dict
    cds_order: list = []      # first-seen cds key order

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue  # malformed / not a feature row
            seqid = fields[0].strip()
            ftype = fields[2].strip().lower()
            if ftype not in _GENE_TYPES | _TRANSCRIPT_TYPES | _CDS_TYPES:
                continue
            try:
                start = int(fields[3].strip())
                end = int(fields[4].strip())
            except ValueError:
                continue  # unparseable coordinates
            strand = fields[6].strip()
            if strand not in ("+", "-"):
                strand = "+" if end >= start else "-"
            lo, hi = min(start, end), max(start, end)
            attrs = _parse_attributes(fields[8])

            if ftype in _GENE_TYPES:
                uid = attrs.get("gene_id") or attrs.get("ID") or ""
                if not uid:
                    continue
                symbol = (attrs.get("gene_name") or attrs.get("Name")
                          or attrs.get("gene") or uid)
                if uid not in genes:
                    gene_order.append(uid)
                genes[uid] = {"uid": uid, "symbol": symbol, "seqid": seqid,
                              "lo": lo, "hi": hi, "strand": strand}

            elif ftype in _TRANSCRIPT_TYPES:
                tid = attrs.get("ID") or attrs.get("transcript_id") or ""
                parent = _first_token(attrs.get("Parent") or attrs.get("gene_id")
                                      or "")
                if tid and parent:
                    transcripts[tid] = parent

            else:  # CDS
                key = (attrs.get("gene_id") or attrs.get("gene")
                       or _first_token(attrs.get("Parent") or "")
                       or attrs.get("ID") or "")
                if not key:
                    continue
                symbol = (attrs.get("gene_name") or attrs.get("gene")
                          or attrs.get("Name") or key)
                grp = cds_groups.get(key)
                if grp is None:
                    cds_groups[key] = {"uid": key, "symbol": symbol,
                                       "seqid": seqid, "lo": lo, "hi": hi,
                                       "strand": strand}
                    cds_order.append(key)
                else:
                    grp["lo"] = min(grp["lo"], lo)
                    grp["hi"] = max(grp["hi"], hi)
                    # Prefer a real symbol over the bare grouping key.
                    if grp["symbol"] == grp["uid"] and symbol != key:
                        grp["symbol"] = symbol

    # Gene features first ...
    result: dict = {}
    for uid in gene_order:
        g = genes[uid]
        result[uid] = GeneCoord(uid=uid, symbol=g["symbol"], replicon=g["seqid"],
                                lo=g["lo"], hi=g["hi"], strand=g["strand"])
    used_symbols = {c.symbol for c in result.values()}

    # ... then CDS-only loci not already covered by a gene feature (matched by
    # uid, by a resolved transcript parent, or by symbol).
    for key in cds_order:
        grp = cds_groups[key]
        resolved = transcripts.get(key, key)
        if resolved in result or key in result:
            continue
        if grp["symbol"] in used_symbols:
            continue
        result[key] = GeneCoord(uid=key, symbol=grp["symbol"],
                                replicon=grp["seqid"], lo=grp["lo"],
                                hi=grp["hi"], strand=grp["strand"])
        used_symbols.add(grp["symbol"])

    return result


# --------------------------------------------------------------------------- #
# FASTA genome parsing
# --------------------------------------------------------------------------- #
def parse_fasta(path: Union[str, Path]) -> dict:
    """Stream a genome FASTA into ``{replicon_id: sequence}``.

    The replicon id is the first whitespace-delimited token of each header, so
    it matches the annotation's seqid/column 1 (e.g. ``>chr1 ...`` -> ``chr1``).
    The file is read line-by-line and only one record's sequence is buffered at
    a time, so multi-replicon / multi-contig files stay memory-safe. Sequence
    lines are concatenated with whitespace removed.
    """
    path = Path(path)
    sequences: dict = {}
    key: Optional[str] = None
    chunks: list = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                if key is not None:
                    sequences[key] = "".join(chunks)
                header = line[1:].strip()
                key = header.split()[0] if header else header
                chunks = []
            elif key is not None:
                chunks.append(line.strip())
    if key is not None:
        sequences[key] = "".join(chunks)
    return sequences


# --------------------------------------------------------------------------- #
# pathway gene-list file
# --------------------------------------------------------------------------- #
def read_pathways_file(path: Union[str, Path]) -> dict:
    """Read a pathway gene-list file into ``{pathway_id: [gene_symbol, ...]}``.

    Accepts ``PATHWAY_ID`` followed by its genes on one line (tab/space/comma
    separated) and/or a 2-column TSV grouped by pathway (one gene per row); the
    two may be mixed. ``#`` comments, blank lines, and a header row whose first
    field is ``pathway_id``/``pathway``/``id`` are ignored. Gene order is
    preserved and de-duplicated. See the module docstring for the format.
    """
    path = Path(path)
    pathways: dict = {}
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            tokens = line.replace("\t", " ").replace(",", " ").split()
            if not tokens:
                continue
            pid = tokens[0]
            if pid.lower() in _PATHWAY_HEADER_TOKENS:
                continue
            bucket = pathways.setdefault(pid, [])
            for gene in tokens[1:]:
                if gene and gene not in bucket:
                    bucket.append(gene)
    return pathways


# --------------------------------------------------------------------------- #
# PGDB assembly
# --------------------------------------------------------------------------- #
def build_pgdb_from_inputs(
    genes_by_uid: dict,
    pathways_by_id: dict,
    organism_name: str,
    pgdb_dir: Optional[str] = None,
) -> PGDB:
    """Assemble an in-memory :class:`PGDB` from parsed generic inputs.

    ``genes_by_uid`` is the output of :func:`parse_gtf_genes`; ``pathways_by_id``
    the output of :func:`read_pathways_file`. Each pathway's gene symbols are
    resolved to coordinates via the symbol index (a gene token may also be a
    uid). The result is compatible with :func:`synpal.synteny.collect_pathway_data_from_pgdbs`
    and :class:`synpal.design.DesignPipeline` (once the matching genome sequence
    is registered). ``pgdb_dir`` defaults to ``organism_name`` and is used as the
    organism's key by the in-memory engine.
    """
    gene_index = dict(genes_by_uid)
    symbol_index: dict = {}
    for uid, coord in gene_index.items():
        if coord.symbol:
            symbol_index.setdefault(coord.symbol, uid)
    replicons = {c.replicon for c in gene_index.values() if c.replicon}

    pathways: list = []
    for pid, symbols in pathways_by_id.items():
        members: list = []
        for sym in symbols:
            uid = symbol_index.get(sym, "")
            coord = gene_index.get(uid) if uid else None
            if coord is None and sym in gene_index:  # token was a uid directly
                uid = sym
                coord = gene_index[sym]
            members.append(PathwayGene(name=sym, uid=uid, coord=coord))
        pathways.append(Pathway(pathway_id=pid, name=pid, genes=members))

    return PGDB(
        pgdb_dir=pgdb_dir or organism_name,
        organism=organism_name,
        replicons=replicons,
        gene_index=gene_index,
        symbol_index=symbol_index,
        pathways=pathways,
    )


def load_generic_organism(
    gtf_path: Union[str, Path],
    fasta_path: Union[str, Path],
    pathways_path: Union[str, Path],
    organism_name: str,
) -> PGDB:
    """Convenience: build a :class:`PGDB` from a GTF/GFF + FASTA + pathways file.

    ``fasta_path`` is parsed to validate that the annotation's replicons have
    sequence, but the returned :class:`PGDB` does not carry sequence data -- the
    design pipeline needs it separately (register the genome dict from
    :func:`parse_fasta` via ``DesignPipeline.register_organism``). Raises
    ``FileNotFoundError`` for any missing input.
    """
    gtf_path, fasta_path, pathways_path = (Path(p) for p in
                                           (gtf_path, fasta_path, pathways_path))
    for p in (gtf_path, fasta_path, pathways_path):
        if not p.exists():
            raise FileNotFoundError(f"input file not found: {p}")

    genes = parse_gtf_genes(gtf_path)
    genome = parse_fasta(fasta_path)  # validated below; sequence kept separately
    pathways = read_pathways_file(pathways_path)

    placed = {c.replicon for c in genes.values() if c.replicon}
    missing = sorted(placed - set(genome))
    if missing:
        # Not fatal for synteny, but design would fail to extract sequence.
        import warnings
        warnings.warn(
            f"{organism_name}: replicon(s) in annotation have no FASTA "
            f"sequence: {', '.join(missing)}"
        )

    return build_pgdb_from_inputs(genes, pathways, organism_name,
                                  pgdb_dir=organism_name)
