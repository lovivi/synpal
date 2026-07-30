# SynPAL toolkit (`synpal`)

SynPAL identifies metabolic pathway genes conserved as co-directional
chromosomal clusters across prokaryotes and ranks pathways by readiness for
cluster-based heterologous reconstruction. Gene order is scored per pathway by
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
- `tests/` — pytest suite.

## Install

Requires Python >= 3.10. Standard library only; no runtime dependencies.

```bash
pip install -e .
```

This registers the `synpal` console script. If the package is not installed,
the same commands can be run from the source tree as `python -m synpal.cli`.

## Quick start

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

| Command         | Needs BioCyc PGDB data (`--data-root`) | Needs `synpal.db` (`--db`) |
|-----------------|:--------------------------------------:|:--------------------------:|
| `synpal lookup` | no                                     | yes                        |
| `synpal tiers`  | no                                     | yes                        |
| `synpal scan`   | yes                                    | no                         |
| `synpal design` | yes                                    | no                         |

`scan` and `design` read `genes.col`, `genes.dat`, `pathways.col`, and
whole-replicon FASTA from the PGDB directories named in `--organisms`. The
BioCyc source tree is treated as read-only and is not bundled with this
repository.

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
- `synpal.cli` — command-line interface (`scan`, `design`, `lookup`, `tiers`).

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

MIT. See [LICENSE](LICENSE).

## Citation

Cite: [manuscript in preparation]
