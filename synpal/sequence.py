"""Sequence + regulatory-flanking extraction for SynPAL pathway design.

This module is the bridge from *gene coordinates* (the ``GeneCoord`` records
produced by the v2 synteny engine in ``reanalysis/synteny/``: replicon, lo, hi,
strand) to *real DNA sequence* with regulatory flanking -- i.e. the raw material
for a buildable synthetic construct.

Standard library only. Large FASTA files are streamed record-by-record so that
only one replicon's sequence is held in memory at a time.

Coordinate convention
---------------------
All coordinates are **1-based, inclusive**, matching BioCyc ``genes.col``
(``START-BASE``/``END-BASE``) and the engine's ``GeneCoord.lo``/``.hi``. ``lo``
is always the smaller genomic position and ``hi`` the larger, regardless of
strand; ``strand`` is ``'+'`` or ``'-'`` (BioCyc convention: ``+`` when
``END-BASE > START-BASE`` else ``-``).

BioCyc genome FASTA format (discovered by inspection)
-----------------------------------------------------
Each PGDB directory holds TWO kinds of ``.fsa`` file, which are easy to confuse:

* ``dnaseq.fsa`` -- a **per-gene** FASTA: one record per gene, header
  ``>gnl|ORG|GENE-ID symbol protein-id coords organism``. Despite its name it is
  NOT the genome sequence and cannot be used for coordinate-based extraction or
  flanking (e.g. ecocyc ``dnaseq.fsa`` has 4733 short gene records).
* ``<prefix>-<REPLICON>[-<suffix>].fsa`` -- the **whole-replicon** genome FASTA:
  one record per replicon (chromosome/plasmid). These are every ``*.fsa`` in the
  PGDB dir except ``dnaseq.fsa`` and ``protseq.fsa``. Examples::

      ecocyc/ecoli-COLI-K12-3659364498.fsa   >gnl|ECOLI|COLI-K12 ...   (1 replicon)
      agrocyc/agro-CHROMOSOME-1.fsa          >gnl|AGRO|CHROMOSOME-1 ... (4 replicons)
      bsubcyc/bsub-CHROM-1.fsa               >gnl|BSUB|CHROM-1 ...

Replicon-name mapping rule
--------------------------
The ``genes.col`` ``REPLICON`` column equals the **third pipe-delimited field of
the FASTA header's first whitespace token**, i.e. ``gnl|ORG|REPLICON`` -> the
``REPLICON`` part. Verified across PGDBs: ``COLI-K12`` (ecocyc), ``CHROMOSOME-1``
(agrocyc), ``CHROM-1`` (bsubcyc), ``CHROM`` (mtbh37rvcyc), ``CC-CHROM``
(caulocyc), ``GEN-EL1701628`` (gcf_000006865cyc). The *file name* is NOT a
reliable key (the prefix varies and ecocyc appends a numeric suffix), so mapping
is done from the header via :func:`replicon_id_from_header`. Note ``genes.col``
column layout itself varies across PGDBs (e.g. REPLICON is column 6 in ecocyc
but column 5 in agrocyc), so it must be located by header name -- the engine's
``biocyc_parser.parse_genes_col`` already does this.

Flanking rule (from the legacy R pipeline)
------------------------------------------
``archive/src/pathway_linkres_count_ready.R`` (``frank_up`` / ``frank_down``)
defines the regulatory flank on each side of a gene cluster from the *neighboring
gene* on the replicon, clamped to ``[40, 800]`` bp. In this module's terms
(``prev_gene_end`` = end of the neighbor at lower coordinates, ``next_gene_start``
= start of the neighbor at higher coordinates; both in genomic coordinate terms
regardless of strand):

* ``gap_up   = cluster_lo - prev_gene_end``  (``prev_gene_end`` defaults to 1,
  the replicon origin, when there is no lower neighbor -- the legacy default).
* ``gap_down = next_gene_start - cluster_hi`` (defaults to the replicon end when
  there is no higher neighbor).
* ``flank_len = clamp(gap, 40, 800)`` per side.

Consequences (faithful to the legacy code, documented rather than "fixed"):

* Neighbor **closer than 40 bp**: the flank is still forced to 40 bp, so it
  **overlaps the neighboring gene's coding sequence** (the legacy code does not
  stop at the neighbor).
* Neighbor **farther than 800 bp**: exactly 800 bp is taken.
* Neighbor **between 40 and 800 bp**: the whole gap is taken. Because the legacy
  code uses inclusive GFF coordinates (``frank_start = last_end``,
  ``frank_end = next_start``), this includes the neighbor's boundary base -- a
  1 bp overlap with the adjacent gene.
* **No neighbor / replicon edge**: the flank is truncated at the replicon end and
  may be shorter than 40 bp. No wrap-around is done for circular replicons (the
  legacy code did not wrap either).

Transcriptional orientation (divergence from legacy naming)
-----------------------------------------------------------
The legacy R labels ``frank_up``/``frank_down`` in *genomic coordinate order*
(low/high coordinate) independent of strand. This module instead returns flanks
in **transcriptional orientation** (5' upstream / 3' downstream of the mRNA),
because the whole unit is returned as a buildable, transcribed sequence:

* ``+`` strand: transcriptional up/down == genomic low/high side.
* ``-`` strand: transcriptional upstream is the *high*-coordinate side, so the
  genomic right flank becomes ``flank_up_seq`` (reverse-complemented) and the
  genomic left flank becomes ``flank_down_seq`` (reverse-complemented). Genes are
  concatenated in transcriptional order (highest coordinate first).

The ``[40, 800]`` clamp is applied identically on each genomic side in both
conventions; only the up/down *labelling* differs for minus-strand clusters.

The returned ``full_seq`` is ``flank_up_seq + genes_seq + flank_down_seq`` and
contains the gene bodies plus their two flanks only: **intergenic sequence
between genes inside the cluster is not included** (a construct joins the gene
bodies directly). The contiguous genomic region, internal intergenic sequence
included, is also returned as ``genomic_span_seq`` for reference.
"""
from __future__ import annotations

from pathlib import Path
from typing import Iterator, Optional, Sequence, Tuple, Union

__all__ = [
    "parse_fasta",
    "parse_dnaseq",
    "replicon_id_from_header",
    "find_genome_fastas",
    "iter_replicons",
    "load_genome",
    "rev_comp",
    "extract_gene",
    "extract_cluster_with_flanking",
]

# Files that are per-gene / per-protein, NOT whole-replicon genome sequence.
_NON_GENOME_FSA = {"dnaseq.fsa", "protseq.fsa"}

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

# A gene record: (symbol, lo, hi, strand), 1-based inclusive, lo <= hi.
GeneTuple = Tuple[str, int, int, str]


# --------------------------------------------------------------------------- #
# FASTA parsing
# --------------------------------------------------------------------------- #
def parse_fasta(path: Union[str, Path]) -> Iterator[Tuple[str, str]]:
    """Stream ``(header, sequence)`` records from a FASTA file, one at a time.

    ``header`` is the text after ``>`` with surrounding whitespace stripped.
    Sequence lines are concatenated with all whitespace removed. The file is read
    line-by-line; only one record's sequence is held in memory at a time, so this
    is safe for multi-replicon files. Handles LF and CRLF line endings.
    """
    header: Optional[str] = None
    chunks: list[str] = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            elif header is not None:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def parse_dnaseq(path: Union[str, Path]) -> dict:
    """Parse a FASTA file into ``{header: sequence}``.

    Named for the task API, but note the data-format caveat: BioCyc's literal
    ``dnaseq.fsa`` is a *per-gene* FASTA and is NOT the genome. For coordinate
    based extraction pass a **whole-replicon** FASTA (one of the files returned
    by :func:`find_genome_fastas`, e.g. ``ecoli-COLI-K12-*.fsa``). This loads the
    whole file into a dict, so use it on a single-replicon file; for many
    replicons stream with :func:`iter_replicons` instead.
    """
    return {header: seq for header, seq in parse_fasta(path)}


def replicon_id_from_header(header: str) -> str:
    """Map a whole-replicon FASTA header to its ``genes.col`` REPLICON id.

    Rule: take the first whitespace token and, if it has the BioCyc form
    ``gnl|ORG|REPLICON``, return the third pipe field (``REPLICON``). Otherwise
    return the first token unchanged as a best-effort fallback.

    >>> replicon_id_from_header("gnl|ECOLI|COLI-K12 gi|49175990|ref|NC_000913.3| ...")
    'COLI-K12'
    >>> replicon_id_from_header("gnl|AGRO|CHROMOSOME-1 atuCC.1")
    'CHROMOSOME-1'
    """
    token = header.split()[0] if header.strip() else header
    parts = token.split("|")
    if len(parts) >= 3 and parts[0] == "gnl":
        return parts[2]
    return token


def find_genome_fastas(pgdb_dir: Union[str, Path]) -> list:
    """Return the whole-replicon FASTA paths in a PGDB dir, sorted by name.

    These are all ``*.fsa`` files except the per-gene ``dnaseq.fsa`` and the
    per-protein ``protseq.fsa``. Each such file holds one record per replicon.
    """
    pgdb_dir = Path(pgdb_dir)
    return sorted(
        p for p in pgdb_dir.glob("*.fsa") if p.name not in _NON_GENOME_FSA
    )


def iter_replicons(
    pgdb_dir: Union[str, Path],
) -> Iterator[Tuple[str, str, str]]:
    """Yield ``(replicon_id, header, sequence)`` for every replicon in a PGDB.

    Streams one replicon at a time across all whole-replicon FASTA files, so a
    multi-replicon organism (e.g. agrocyc with 4, or draft PGDBs with 100+
    contigs) never has more than one replicon's sequence in memory.
    """
    for fasta in find_genome_fastas(pgdb_dir):
        for header, seq in parse_fasta(fasta):
            yield replicon_id_from_header(header), header, seq


def load_genome(pgdb_dir: Union[str, Path]) -> dict:
    """Return ``{replicon_id: sequence}`` for every replicon in a PGDB.

    Convenience wrapper over :func:`iter_replicons`. Memory note: this holds ALL
    replicons at once, which is fine for typical complete genomes (1-5 replicons)
    but large for draft PGDBs with many contigs; prefer :func:`iter_replicons`
    when processing one replicon at a time.
    """
    return {rid: seq for rid, _header, seq in iter_replicons(pgdb_dir)}


# --------------------------------------------------------------------------- #
# sequence operations
# --------------------------------------------------------------------------- #
def rev_comp(seq: str) -> str:
    """Return the reverse complement of ``seq``.

    Complements A/C/G/T in both cases; any other character (e.g. ``N``) is left
    unchanged. Returns a new string.
    """
    return seq.translate(_COMPLEMENT)[::-1]


def extract_gene(seq: str, lo: int, hi: int, strand: str) -> str:
    """Return a gene's sequence in transcriptional orientation.

    ``lo``/``hi`` are 1-based inclusive genomic coordinates with ``lo <= hi``.
    The raw slice ``seq[lo-1:hi]`` is returned for ``+`` strand and its reverse
    complement for ``-`` strand, so the result always reads 5'->3' in the
    direction of transcription. Raises ``ValueError`` on out-of-range or
    malformed coordinates.
    """
    if strand not in ("+", "-"):
        raise ValueError(f"strand must be '+' or '-', got {strand!r}")
    if lo < 1 or hi < lo:
        raise ValueError(f"invalid coordinates lo={lo} hi={hi} (need 1 <= lo <= hi)")
    if hi > len(seq):
        raise ValueError(
            f"hi={hi} exceeds sequence length {len(seq)} (lo={lo}, strand={strand})"
        )
    raw = seq[lo - 1 : hi]
    return rev_comp(raw) if strand == "-" else raw


def _clamp(value: int, lo: int, hi: int) -> int:
    """Clamp ``value`` into the inclusive range ``[lo, hi]``."""
    return max(lo, min(value, hi))


def extract_cluster_with_flanking(
    seq: str,
    genes: Sequence[GeneTuple],
    up_bounds: Tuple[int, int] = (40, 800),
    down_bounds: Tuple[int, int] = (40, 800),
    prev_gene_end: Optional[int] = None,
    next_gene_start: Optional[int] = None,
) -> dict:
    """Extract a co-directional gene cluster with regulatory flanking.

    Parameters
    ----------
    seq:
        The whole replicon sequence (1-based indexing; ``seq[0]`` is position 1).
    genes:
        Cluster genes as ``(symbol, lo, hi, strand)`` tuples, 1-based inclusive.
        All genes must share one strand (a v2 synteny cluster is same-replicon,
        same-strand). They need not be pre-sorted; they are sorted by ``lo``.
    up_bounds, down_bounds:
        ``(min_bp, max_bp)`` clamp for the flank length on each side, default
        ``(40, 800)`` per the legacy rule.
    prev_gene_end:
        End coordinate of the neighboring gene at *lower* genomic coordinates
        (genomic terms, regardless of strand). Defaults to 1 (replicon origin)
        when there is no such neighbor -- the legacy default.
    next_gene_start:
        Start coordinate of the neighboring gene at *higher* genomic coordinates.
        Defaults to the replicon end when there is no such neighbor.

    Returns
    -------
    dict with keys:
        ``orientation``      strand of the cluster (``'+'``/``'-'``).
        ``flank_up_seq``     upstream flank in transcriptional orientation.
        ``flank_up_len``     its length (after clamping and edge truncation).
        ``flank_down_seq``   downstream flank in transcriptional orientation.
        ``flank_down_len``   its length.
        ``genes_seq``        gene bodies concatenated in transcriptional order
                             (each already oriented; internal intergenic sequence
                             is NOT included).
        ``full_seq``         ``flank_up_seq + genes_seq + flank_down_seq`` -- the
                             buildable unit, in transcriptional orientation.
        ``gene_records``     per-gene dicts (symbol, lo, hi, strand, seq, length)
                             in transcriptional order.
        ``n_genes``          number of genes.
        ``cluster_lo/hi``    genomic span of the gene bodies only.
        ``genomic_span_seq`` the contiguous genomic region including flanks AND
                             internal intergenic sequence (reference only).
        ``genomic_span_lo/hi`` its 1-based inclusive genomic bounds.

    See the module docstring for the flanking rule and the transcriptional vs
    genomic up/down labelling.
    """
    if not genes:
        raise ValueError("genes must contain at least one gene")

    ordered = sorted(genes, key=lambda g: g[1])  # sort by lo
    strands = {g[3] for g in ordered}
    if len(strands) != 1:
        raise ValueError(
            f"cluster genes must share one strand, got {sorted(strands)}"
        )
    orientation = next(iter(strands))

    cluster_lo = ordered[0][1]
    cluster_hi = max(g[2] for g in ordered)

    seq_len = len(seq)
    up_min, up_max = up_bounds
    down_min, down_max = down_bounds

    # --- upstream (genomic low-coordinate side), legacy clamp rule ----------- #
    # gap measured to the lower neighbor's end (default: replicon origin = 1).
    neighbor_end = prev_gene_end if prev_gene_end is not None else 1
    gap_up = cluster_lo - neighbor_end
    left_len = _clamp(gap_up, up_min, up_max)
    left_start = cluster_lo - left_len
    if left_start < 1:  # replicon edge: truncate, may drop below the min bound
        left_start = 1
        left_len = cluster_lo - 1

    # --- downstream (genomic high-coordinate side) --------------------------- #
    # gap measured to the higher neighbor's start (default: replicon end).
    neighbor_start = next_gene_start if next_gene_start is not None else seq_len + 1
    gap_down = neighbor_start - cluster_hi
    right_len = _clamp(gap_down, down_min, down_max)
    right_end = cluster_hi + right_len
    if right_end > seq_len:  # replicon edge: truncate
        right_end = seq_len
        right_len = seq_len - cluster_hi

    left_flank = seq[left_start - 1 : cluster_lo - 1]
    right_flank = seq[cluster_hi:right_end]

    # Per-gene sequences, each in its own transcriptional orientation.
    records_plus_order = [
        {
            "symbol": g[0],
            "lo": g[1],
            "hi": g[2],
            "strand": g[3],
            "seq": extract_gene(seq, g[1], g[2], g[3]),
            "length": g[2] - g[1] + 1,
        }
        for g in ordered
    ]

    genomic_span = seq[left_start - 1 : right_end]

    if orientation == "+":
        gene_records = records_plus_order
        flank_up_seq, flank_down_seq = left_flank, right_flank
        flank_up_len, flank_down_len = left_len, right_len
    else:
        # Transcription runs high -> low on the minus strand: reverse the gene
        # order, and the transcriptional upstream flank is the genomic RIGHT side
        # (reverse-complemented), downstream is the genomic LEFT side.
        gene_records = list(reversed(records_plus_order))
        flank_up_seq, flank_down_seq = rev_comp(right_flank), rev_comp(left_flank)
        flank_up_len, flank_down_len = right_len, left_len

    genes_seq = "".join(r["seq"] for r in gene_records)
    full_seq = flank_up_seq + genes_seq + flank_down_seq

    return {
        "orientation": orientation,
        "flank_up_seq": flank_up_seq,
        "flank_up_len": flank_up_len,
        "flank_down_seq": flank_down_seq,
        "flank_down_len": flank_down_len,
        "genes_seq": genes_seq,
        "full_seq": full_seq,
        "gene_records": gene_records,
        "n_genes": len(gene_records),
        "cluster_lo": cluster_lo,
        "cluster_hi": cluster_hi,
        "genomic_span_seq": genomic_span,
        "genomic_span_lo": left_start,
        "genomic_span_hi": right_end,
    }
