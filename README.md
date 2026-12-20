# SynPAL toolkit (`synpal`)

SynPAL identifies metabolic pathway genes conserved as co-directional
chromosomal clusters across prokaryotes and scores pathways for co-directional clustering and proposes
layout-oriented construct drafts (computational priors, not wet-lab validation). Gene order is scored per pathway by
co-directional clustering (same replicon, same strand, intergenic distance
≤ 2000 bp) across a panel of prokaryotic genomes derived from BioCyc, and each
pathway is assigned a design-readiness tier.

The package is standard-library only: it has no third-party runtime
dependencies.

## Contents

- `synpal/` — the Python package (parser, synteny scoring, sequence extraction,
  design pipeline, primer heuristics, database queries, CLI).
- `data/synpal.db` — the scored pathway atlas: a prebuilt SQLite database of
  per-pathway conservation scores, design-readiness tiers, and a gene-to-cluster
  index.
- `examples/design_outputs/` — six showcase constructs (four T1, one T2, one
  T3), each as FASTA, GFF, GenBank, and a primer table.
- `examples/generic/` — a tiny self-consistent GTF/GFF + FASTA + pathways
  dataset (3 organisms) for the BioCyc-free `analyze` workflow, plus a
  deterministic generator script.
- `tests/` — pytest suite.


## Layout-prior construct drafts

The scored atlas (`data/synpal.db`) covers **887 pathways / 55 prokaryotes**.
Sequence-backed **T1 layout drafts** (222 FASTA/GFF/GBK sets) are published on the
project website under [`/data/design_outputs/`](https://synpal.sjtu.bio/data/design_outputs/)
as computational layout priors (not wet-lab validated constructs). This repository
ships six showcase examples under `examples/design_outputs/` for offline tests.

Claim framing: **layout prior**, not layout priors for multi-gene constructs proven by experiment.

## Install

Requires Python >= 3.10. Standard library only; no runtime dependencies.

```bash
pip install -e .
```

This registers the `synpal` console script. If the package is not installed,
the same commands can be run from the source tree as `python -m synpal.cli`.

## Quick start

### Run on your own genomes (no BioCyc required)

If you just have a few gene-annotation files (GTF or GFF3) and genome FASTA
files, `synpal analyze` runs the whole workflow — cross-species conservation
scoring plus construct design for the conserved pathways — using only your
files. For each organism you provide three things: the annotation, the genome
FASTA, and a tiny pathway gene-list file.

```bash
synpal analyze \
  --organism orgA=orgA/annotation.gtf:orgA/genome.fasta:orgA/pathways.txt \
  --organism orgB=orgB/annotation.gff:orgB/genome.fasta:orgB/pathways.txt \
  --outdir out
```

This writes `out/synteny_scan.json` + `out/synteny_summary.txt` (conservation
results) and `out/designs/<pathway>_<tier>.{fasta,gff,gbk,primers.tsv}` for
every design-ready pathway (sequence is extracted from your own FASTA). See
[Generic input (GTF/GFF + FASTA)](#generic-input-gtfgff--fasta) below for the
exact file formats and more options. A complete runnable mini-dataset lives in
[`examples/generic/`](examples/generic/).

### Offline lookup against the prebuilt atlas

Gene-to-cluster lookup and tier reporting run offline against `data/synpal.db`:

```bash
synpal lookup --genes nanA,nanE --db data/synpal.db
synpal tiers --db data/synpal.db
```

With one gene, every cluster containing it is returned; with several genes,
only clusters containing all of them are returned. `lookup` reports pathway,
tier, conservation level, cluster size, strand, cluster order, organism, and
pathway cluster score.

Construct design parses BioCyc PGDB flat files at runtime and therefore
requires the external data tree via `--data-root`:

```bash
synpal design --pathway PWY0-1324 \
  --organisms ecocyc,pdif272563cyc \
  --data-root /path/to/biocyc/pgdbs \
  --outdir out
```

| Command          | Needs BioCyc PGDB data (`--data-root`) | Needs `synpal.db` (`--db`) | Needs your GTF/GFF + FASTA |
|------------------|:--------------------------------------:|:--------------------------:|:--------------------------:|
| `synpal analyze` | no                                     | no                         | yes                        |
| `synpal lookup`  | no                                     | yes                        | no                         |
| `synpal tiers`   | no                                     | yes                        | no                         |
| `synpal scan`    | yes                                    | no                         | no                         |
| `synpal design`  | yes                                    | no                         | no                         |

`scan` and `design` read `genes.col`, `genes.dat`, `pathways.col`, and
whole-replicon FASTA from the PGDB directories named in `--organisms`. The
BioCyc source tree is treated as read-only and is not bundled with this
repository.

## Generic input (GTF/GFF + FASTA)

`synpal analyze` needs **only** standard files you likely already have — a gene
annotation (GTF or GFF3), the genome FASTA, and a pathway gene-list — for each
organism. No BioCyc data, no database. It reuses the same synteny engine and
design pipeline as the BioCyc commands: conservation is scored by co-directional
clustering (same replicon, same strand, intergenic gap ≤ `--max-gap`, default
2000 bp) across your organisms, and design-ready pathways are turned into
FASTA/GFF/GenBank constructs + a primer table, with sequence extracted from your
own FASTA.

### 1. Annotation file (GTF or GFF3)

Both formats are read by the same parser and may even be mixed. `gene` features
are preferred; if a locus has only `CDS` features, its CDS rows are merged into
one span (min start / max end). Coordinates are 1-based inclusive. The first
column (seqid) must match a FASTA header token (below).

GTF example (`annotation.gtf`):

```
chr1	synpal	gene	500	1400	.	+	.	gene_id "crtE"; gene_name "crtE";
chr1	synpal	CDS	500	1400	.	+	0	gene_id "crtE"; gene_name "crtE";
```

GFF3 example (`annotation.gff`):

```
##gff-version 3
chr1	synpal	gene	500	1400	.	+	.	ID=gene-crtE;Name=crtE
chr1	synpal	mRNA	500	1400	.	+	.	ID=mrna-crtE;Parent=gene-crtE
chr1	synpal	CDS	500	1400	.	+	0	ID=cds-crtE;Parent=mrna-crtE
```

Per gene the toolkit keeps: a stable id (`gene_id` or GFF3 `ID`), a symbol
(`gene_name` / `Name` / `gene`, falling back to the id), the replicon (column 1),
`lo`/`hi`, and the strand. Comment (`#`) and malformed rows are skipped.

### 2. Genome FASTA

One record per replicon/contig; the **first whitespace-delimited header token**
is the replicon id and must equal the annotation's first column.

```
>chr1 organism replicon 1
ACGTACGTACGT...
```

### 3. Pathway gene-list file

Plain text: a pathway id followed by its gene symbols. Two equivalent layouts
(may be mixed); gene symbols must match the annotation.

```
# one pathway per line (tab/space/comma separated genes)
CAROTENE-PWY	crtE crtB crtI crtY
SCATTER-PWY	scaA scaB scaC
```

or a minimal 2-column TSV grouped by pathway:

```
CAROTENE-PWY	crtE
CAROTENE-PWY	crtB
```

`#` comments, blank lines, and a `pathway_id` header row are ignored.

### Running it

Three equivalent ways to supply organisms:

```bash
# (a) repeated --organism NAME=GTF:FASTA:PATHWAYS
synpal analyze \
  --organism orgA=orgA/annotation.gtf:orgA/genome.fasta:orgA/pathways.txt \
  --organism orgB=orgB/annotation.gff:orgB/genome.fasta:orgB/pathways.txt \
  --outdir out

# (b) a single organism via separate flags
synpal analyze --gtf orgA/annotation.gtf --fasta orgA/genome.fasta \
  --pathways orgA/pathways.txt --name orgA --outdir out

# (c) many organisms via JSON (relative paths resolve against the JSON file)
synpal analyze --organisms-json examples/generic/organisms.json --outdir out
```

`organisms.json` is a list of `{name, gtf, fasta, pathways}` objects (optionally
wrapped in `{"organisms": [...]}`):

```json
{"organisms": [
  {"name": "orgA", "gtf": "orgA/annotation.gtf",
   "fasta": "orgA/genome.fasta", "pathways": "orgA/pathways.txt"}
]}
```

Useful options: `--max-gap` (clustering gap, bp; default 2000), `--seed`
(null-model seed), `--min-level {HIGH,MEDIUM,LOW,VERY_LOW}` (design pathways at
least this conserved; default `MEDIUM`), `--design-all` (design every analyzable
pathway). Outputs: `synteny_scan.json`, `synteny_summary.txt`, and
`designs/<pathway>_<tier>.{fasta,gff,gbk,primers.tsv}` plus a per-pathway
`designs/<pathway>_design_report.json`.

A pathway is analyzable when it appears with ≥ 2 mapped genes in ≥ 2 organisms;
pathways whose genes are scattered (no cluster covers ≥ 2 genes) score low and
get tier `T4` (no construct). Cross-organism gene matching is name-based, so use
consistent gene symbols across your annotations.

### Try the bundled example

```bash
cd examples/generic
python3 generate_examples.py        # (re)create the tiny 3-organism dataset
synpal analyze --organisms-json organisms.json --outdir /tmp/synpal_demo
# CAROTENE-PWY -> HIGH, tier T1 (construct written); SCATTER-PWY -> LOW, T4
```

## The database

`data/synpal.db` covers 887 pathways across 55 prokaryotic genomes
(52 Bacteria, 3 Archaea), with annotations derived from BioCyc. Conservation is
scored under the method v2 co-directional criterion: genes assigned to the same
replicon and the same strand with intergenic distance ≤ 2000 bp.

Each pathway carries a design-readiness tier:

| Tier | Count |
|------|------:|
| T1   |   224 |
| T2   |    83 |
| T3   |   409 |
| T4   |   171 |

Cross-species conservation is reported at four levels: HIGH, MEDIUM, LOW, and
VERY_LOW.

## Package modules

- `synpal.parser` — parses BioCyc PGDB flat files (`pathways.col`, `genes.col`,
  `genes.dat`) into gene chromosomal coordinates and pathway membership.
- `synpal.generic_io` — parses standard GTF/GFF3 + genome FASTA + a pathway
  gene-list file into the same in-memory `PGDB`, so the toolkit runs with no
  BioCyc data (drives `synpal analyze`).
- `synpal.synteny` — computes co-directional clusters and cross-species
  conservation scores from chromosomal coordinates.
- `synpal.sequence` — extracts real DNA sequence with regulatory flanking for a
  cluster, streamed record-by-record from replicon FASTA.
- `synpal.design` — turns a conserved cluster into a buildable construct,
  writing FASTA, GFF, GenBank, and a primer table plus a design report.
- `synpal.primers` — Gibson primer design heuristics (Wallace-rule Tm) as a
  structural starting point for assembly planning.
- `synpal.db` — offline gene-to-cluster lookup and tier summaries against a
  `synpal.db` (standard-library `sqlite3`).
- `synpal.cli` — command-line interface (`analyze`, `scan`, `design`, `lookup`,
  `tiers`).

## Provenance and scope

- Annotations are BioCyc-derived; the external BioCyc PGDB data are not
  redistributed here.
- The constructs in `examples/design_outputs/` are in silico designs produced by
  the pipeline. They have not been wet-lab validated.
- Gene matching across organisms is name-based, so true orthology can be
  understated.
- Primers use a Wallace-rule heuristic and are a structural starting point, not
  a foundry-ready oligo design; re-design with a thermodynamic tool before
  ordering.

## License

MITNC-1.0 (MIT + NO CLAUDE, not OSI open source). See [LICENSE](LICENSE).

## Citation

Cite: [manuscript in preparation]
