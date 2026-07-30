"""Parser for BioCyc PGDB flat files (standard library only).

The goal is to obtain, for every gene referenced by a metabolic pathway, its
chromosomal coordinates (replicon, lo, hi, strand) so that real synteny
analysis can be done.

File formats handled (all tab- or ``ATTR - VALUE``-based flat files):

* ``pathways.col`` -- one row per pathway; col 1 = UNIQUE-ID, col 2 = NAME (may
  contain HTML), then a block of repeated GENE-NAME columns positionally paired
  with a block of repeated GENE-ID columns.
* ``genes.col``    -- PRIMARY coordinate source. Column names vary across PGDBs
  (some have a BLATTNER-ID column, some do not), so it is parsed by header name,
  never by fixed index. Omits interrupted/pseudo genes.
* ``genes.dat``    -- FALLBACK for genes referenced by pathways but absent from
  ``genes.col`` (e.g. interrupted genes such as ecocyc ilvG/G8221).

All files are streamed line-by-line; multi-megabyte files are never slurped
whole.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Optional

from .models import GeneCoord, Pathway, PathwayGene

__all__ = [
    "strip_html",
    "parse_genes_col",
    "parse_genes_dat",
    "build_gene_index",
    "parse_pathways_col",
    "map_pathway",
    "load_pgdb",
]

_HTML_TAG = re.compile(r"<[^>]*>")


def strip_html(s: str) -> str:
    """Remove HTML tags (e.g. ``<i>...</i>``) from a string and trim whitespace.

    Only tags are stripped; HTML entities are left untouched so that no stray
    ``<``/``>`` characters are introduced.
    """
    if not s:
        return ""
    return _HTML_TAG.sub("", s).strip()


def _field(fields: list[str], idx: int) -> str:
    """Safely fetch a stripped field, tolerating ragged (short) rows."""
    if 0 <= idx < len(fields):
        return fields[idx].strip()
    return ""


def _first_non_comment_line(fh):
    """Return the first line that is not a ``#`` comment / blank, else None.

    Used to locate the header row of a ``.col`` file (the ruler line that
    precedes it also starts with ``#`` and is skipped here).
    """
    for line in fh:
        if line.startswith("#"):
            continue
        if line.strip() == "":
            continue
        return line
    return None


# --------------------------------------------------------------------------- #
# genes.col -- primary coordinate source
# --------------------------------------------------------------------------- #
def parse_genes_col(path) -> tuple[dict[str, GeneCoord], set[str]]:
    """Parse ``genes.col`` into ``(uid -> GeneCoord, replicons seen)``.

    Columns are located by header name (UNIQUE-ID, NAME, REPLICON, START-BASE,
    END-BASE) because the column layout differs across PGDBs. Strand follows the
    BioCyc convention: ``+`` when END > START, ``-`` otherwise; ``lo``/``hi`` are
    the min/max of the two. Rows with a blank START or END are skipped.
    """
    path = Path(path)
    gene_index: dict[str, GeneCoord] = {}
    replicons: set[str] = set()

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        header = _first_non_comment_line(fh)
        if header is None:
            return gene_index, replicons

        cols = header.rstrip("\n").split("\t")
        # A column name may repeat (e.g. SYNONYMS); the ones we need appear once,
        # so record the first occurrence of each.
        col_idx: dict[str, int] = {}
        for i, name in enumerate(c.strip() for c in cols):
            col_idx.setdefault(name, i)

        required = ("UNIQUE-ID", "START-BASE", "END-BASE")
        missing = [c for c in required if c not in col_idx]
        if missing:
            raise ValueError(
                f"{path}: genes.col header missing required column(s): "
                f"{', '.join(missing)}"
            )

        uid_i = col_idx["UNIQUE-ID"]
        start_i = col_idx["START-BASE"]
        end_i = col_idx["END-BASE"]
        name_i = col_idx.get("NAME", -1)
        rep_i = col_idx.get("REPLICON", -1)

        for line in fh:
            if line.startswith("#") or line.strip() == "":
                continue
            fields = line.rstrip("\n").split("\t")
            uid = _field(fields, uid_i)
            if not uid:
                continue
            start_s = _field(fields, start_i)
            end_s = _field(fields, end_i)
            if not start_s or not end_s:
                continue  # unplaced / no coordinates
            try:
                start = int(start_s)
                end = int(end_s)
            except ValueError:
                continue

            strand = "+" if end > start else "-"
            replicon = _field(fields, rep_i) or None
            if replicon:
                replicons.add(replicon)
            gene_index[uid] = GeneCoord(
                uid=uid,
                symbol=_field(fields, name_i),
                replicon=replicon,
                lo=min(start, end),
                hi=max(start, end),
                strand=strand,
                interrupted=False,
            )

    return gene_index, replicons


# --------------------------------------------------------------------------- #
# genes.dat -- fallback for genes absent from genes.col
# --------------------------------------------------------------------------- #
def _infer_replicon(
    components: list[str],
    known_replicons: set[str],
    single_replicon: Optional[str],
) -> Optional[str]:
    """Infer a replicon for a genes.dat-only gene from its COMPONENT-OF values.

    A COMPONENT-OF value matches a known replicon if it equals it or begins with
    it followed by a ``-``/``_`` boundary (so ``CHROM-1`` does not match
    ``CHROM-10``). The longest matching replicon wins. If nothing matches but the
    organism has exactly one replicon, that one is used; otherwise ``None``.
    """
    best: Optional[str] = None
    # Longest first so CHROM-10 is preferred over CHROM-1 when both exist.
    for rep in sorted(known_replicons, key=len, reverse=True):
        for comp in components:
            if comp == rep:
                return rep
            if len(comp) > len(rep) and comp.startswith(rep) and comp[len(rep)] in "-_":
                if best is None or len(rep) > len(best):
                    best = rep
    if best is not None:
        return best
    return single_replicon


def parse_genes_dat(
    path,
    known_replicons: set[str],
    single_replicon: Optional[str],
) -> dict[str, GeneCoord]:
    """Parse ``genes.dat`` into ``uid -> GeneCoord``.

    Records are separated by a line containing only ``//``; each line is
    ``ATTRIBUTE - VALUE`` and multi-valued attributes repeat the line. A line
    beginning with a single ``/`` (but not ``//``) continues the previous
    attribute's free-text value (coordinate/id fields never continue).

    Per record we extract UNIQUE-ID, COMMON-NAME (the symbol; there is no NAME
    attribute), SYNONYMS, LEFT-END-POSITION (=lo), RIGHT-END-POSITION (=hi),
    TRANSCRIPTION-DIRECTION, and an interrupted flag (``INTERRUPTED?`` set, or a
    ``TYPES`` value of ``Interrupted-Genes``). The replicon is inferred via
    :func:`_infer_replicon`. Records lacking positions are skipped.
    """
    path = Path(path)
    result: dict[str, GeneCoord] = {}

    def finalize(attrs: dict[str, list[str]]) -> None:
        uid = (attrs.get("UNIQUE-ID") or [""])[0].strip()
        if not uid:
            return
        left_s = (attrs.get("LEFT-END-POSITION") or [""])[0].strip()
        right_s = (attrs.get("RIGHT-END-POSITION") or [""])[0].strip()
        if not left_s or not right_s:
            return
        try:
            left = int(left_s)
            right = int(right_s)
        except ValueError:
            return

        symbol = (attrs.get("COMMON-NAME") or [""])[0].strip()
        if not symbol:
            syns = attrs.get("SYNONYMS") or []
            symbol = syns[0].strip() if syns else ""

        direction = (attrs.get("TRANSCRIPTION-DIRECTION") or [""])[0].strip()
        if direction in ("+", "-"):
            strand = direction
        else:
            strand = "+" if right >= left else "-"

        interrupted = bool(attrs.get("INTERRUPTED?")) or any(
            v.strip() == "Interrupted-Genes" for v in attrs.get("TYPES", [])
        )

        replicon = _infer_replicon(
            [v.strip() for v in attrs.get("COMPONENT-OF", [])],
            known_replicons,
            single_replicon,
        )

        result[uid] = GeneCoord(
            uid=uid,
            symbol=symbol,
            replicon=replicon,
            lo=min(left, right),
            hi=max(left, right),
            strand=strand,
            interrupted=interrupted,
        )

    attrs: dict[str, list[str]] = {}
    last_attr: Optional[str] = None

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            stripped = line.strip()

            if stripped == "//":  # record separator
                if attrs:
                    finalize(attrs)
                attrs = {}
                last_attr = None
                continue

            if line.startswith("/") and not line.startswith("//"):
                # Continuation of the previous attribute's free-text value.
                if last_attr is not None and attrs.get(last_attr):
                    attrs[last_attr][-1] += " " + line[1:].strip()
                continue

            if " - " not in line:
                continue  # not an ATTR - VALUE line; ignore

            attr, _, value = line.partition(" - ")
            attr = attr.strip()
            value = value.strip()
            if not attr:
                continue
            attrs.setdefault(attr, []).append(value)
            last_attr = attr

        # Finalize a trailing record if the file did not end with '//'.
        if attrs:
            finalize(attrs)

    return result


# --------------------------------------------------------------------------- #
# combined gene index
# --------------------------------------------------------------------------- #
def build_gene_index(
    pgdb_dir,
) -> tuple[dict[str, GeneCoord], dict[str, str], set[str]]:
    """Build ``(gene_index, symbol_index, replicons)`` for a PGDB directory.

    ``genes.col`` is the primary source; ``genes.dat`` fills in ONLY uids that
    are missing from ``genes.col`` (e.g. interrupted genes). ``symbol_index``
    maps gene symbol -> uid, preferring genes.col assignments on collision.
    Raises ``FileNotFoundError`` if ``genes.col`` is missing.
    """
    pgdb_dir = Path(pgdb_dir)
    genes_col = pgdb_dir / "genes.col"
    if not genes_col.exists():
        raise FileNotFoundError(f"genes.col not found in PGDB dir: {pgdb_dir}")

    gene_index, replicons = parse_genes_col(genes_col)

    genes_dat = pgdb_dir / "genes.dat"
    if genes_dat.exists():
        single_replicon = next(iter(replicons)) if len(replicons) == 1 else None
        fallback = parse_genes_dat(genes_dat, replicons, single_replicon)
        for uid, coord in fallback.items():
            if uid not in gene_index:  # genes.col wins; only fill gaps
                gene_index[uid] = coord

    symbol_index: dict[str, str] = {}
    for uid, coord in gene_index.items():  # insertion order: genes.col first
        if coord.symbol:
            symbol_index.setdefault(coord.symbol, uid)

    return gene_index, symbol_index, replicons


# --------------------------------------------------------------------------- #
# pathways.col
# --------------------------------------------------------------------------- #
def parse_pathways_col(path) -> list[Pathway]:
    """Parse ``pathways.col`` into a list of :class:`Pathway`.

    Pathway NAME is HTML-stripped. The repeated GENE-NAME columns are paired
    positionally with the repeated GENE-ID columns (both located from the
    header). Reading genes for a row stops at the first empty GENE-ID. Genes are
    returned with ``coord=None`` (use :func:`map_pathway` to resolve).
    Raises ``FileNotFoundError`` if the file is missing.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"pathways.col not found: {path}")

    pathways: list[Pathway] = []

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        header = _first_non_comment_line(fh)
        if header is None:
            return pathways

        cols = [c.strip() for c in header.rstrip("\n").split("\t")]
        name_cols = [i for i, c in enumerate(cols) if c == "GENE-NAME"]
        id_cols = [i for i, c in enumerate(cols) if c == "GENE-ID"]
        n_pairs = min(len(name_cols), len(id_cols))

        for line in fh:
            if line.startswith("#") or line.strip() == "":
                continue
            fields = line.rstrip("\n").split("\t")
            pid = _field(fields, 0)
            if not pid:
                continue
            name = strip_html(_field(fields, 1))

            genes: list[PathwayGene] = []
            for k in range(n_pairs):
                uid = _field(fields, id_cols[k])
                if not uid:
                    break  # stop at first empty GENE-ID
                gname = _field(fields, name_cols[k]) if k < len(name_cols) else ""
                genes.append(PathwayGene(name=gname, uid=uid, coord=None))

            pathways.append(Pathway(pathway_id=pid, name=name, genes=genes))

    return pathways


# --------------------------------------------------------------------------- #
# mapping
# --------------------------------------------------------------------------- #
def map_pathway(
    pathway: Pathway,
    gene_index: dict[str, GeneCoord],
    symbol_index: dict[str, str],
) -> Pathway:
    """Return a copy of ``pathway`` with each gene's ``coord`` resolved.

    Resolution is by uid first; if that fails, the gene symbol is looked up in
    ``symbol_index`` to find a uid (and the gene's uid is filled in when it was
    empty). Returns a new :class:`Pathway`; the input is not mutated.
    """
    mapped: list[PathwayGene] = []
    for g in pathway.genes:
        coord = gene_index.get(g.uid)
        uid = g.uid
        if coord is None and g.name:
            resolved = symbol_index.get(g.name)
            if resolved is not None:
                coord = gene_index.get(resolved)
                if coord is not None and not uid:
                    uid = resolved
        mapped.append(PathwayGene(name=g.name, uid=uid, coord=coord))
    return Pathway(pathway_id=pathway.pathway_id, name=pathway.name, genes=mapped)


# --------------------------------------------------------------------------- #
# orchestration
# --------------------------------------------------------------------------- #
def _read_organism(species_dat: Path) -> str:
    """Read the ``# Organism:`` line from ``species.dat`` (empty if absent)."""
    if not species_dat.exists():
        return ""
    prefix = "# Organism:"
    with open(species_dat, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(prefix):
                return line[len(prefix):].strip()
    return ""


def load_pgdb(pgdb_dir, organism_name: str = "") -> "PGDB":
    """Load a full PGDB: gene index, symbol index, replicons, mapped pathways.

    ``organism_name`` is taken from ``species.dat`` (``# Organism:`` line) when
    not supplied, falling back to the directory name. Raises
    ``FileNotFoundError`` if ``pathways.col`` or ``genes.col`` is missing.
    """
    from .models import PGDB  # local import avoids a cycle at module import time

    pgdb_dir = Path(pgdb_dir)
    pathways_col = pgdb_dir / "pathways.col"
    genes_col = pgdb_dir / "genes.col"
    if not pathways_col.exists():
        raise FileNotFoundError(f"pathways.col not found in PGDB dir: {pgdb_dir}")
    if not genes_col.exists():
        raise FileNotFoundError(f"genes.col not found in PGDB dir: {pgdb_dir}")

    organism = organism_name or _read_organism(pgdb_dir / "species.dat")
    if not organism:
        organism = pgdb_dir.name

    gene_index, symbol_index, replicons = build_gene_index(pgdb_dir)

    pathways = [
        map_pathway(p, gene_index, symbol_index)
        for p in parse_pathways_col(pathways_col)
    ]

    return PGDB(
        pgdb_dir=str(pgdb_dir),
        organism=organism,
        replicons=replicons,
        gene_index=gene_index,
        symbol_index=symbol_index,
        pathways=pathways,
    )
