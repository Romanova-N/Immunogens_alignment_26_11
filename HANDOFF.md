# Project handoff

Current state of the project, so the next session (agent or person) can continue without reading old chats.
Keep it short and current: rewrite sections instead of appending. The dated history goes in `docs/notes.md`.
State facts that can be verified, and link the notebook, script or report that supports them.
This file is in git: no unpublished results in detail, no sample-level details, no private paths or credentials.
Sensitive details go in `docs/project_context.private.md`.

## Current state

Code for steps 01 and 02 written on 2026-11-10 from the earlier single-notebook version (`1_croc_orthologs.ipynb`).
It has NOT been run yet: no test data and no access to the server where the genomes are.
Pure-Python parts (table reading, epitope parsing, plots) were checked offline on small made-up inputs only.

## Next step

1. On the server: create the environment (`mamba env create -f environment.yml`) and fill in `config/species_draft.tsv`.
2. Run `01_genomes.ipynb` (choose accessions, download genomes), then `02_orthologs.ipynb` once per antibody sheet.
3. Fix whatever breaks on the first real run; check the miniprot/gffread/BLAST steps carefully.

## Analysis steps

| Step | Notebook / script | Status | Last run (data) | Notes |
|---|---|---|---|---|
| 01 | `notebooks/01_genomes.ipynb` | written, not run | — | NCBI inventory + genome download into `data/raw/genomes/` |
| 02 | `notebooks/02_orthologs.ipynb` | written, not run | — | immunogens → orthologs per species → identity plots + MSA; `mono/` or `poly/` |

## Decisions and evidence

| Date | Step | Decision | Reason / evidence |
|---|---|---|---|
| 2026-11-10 | 02 | Nile crocodile part removed; any number of species from `config/species.tsv` | user request |
| 2026-11-10 | 02 | Species with annotation: proteins from genome + GTF/GFF (gffread). Without: miniprot + gffread | user request |
| 2026-11-10 | 02 | Ortholog = best-scoring candidate whose best Swiss-Prot hit has the same gene symbol or protein name | as in the earlier notebook, gene symbol check added |
| 2026-11-10 | 02 | Epitope given as a sequence is located in the UniProt protein (exact match, else local alignment); a sequence wins over a stated range | ranges in vendor sheets can refer to other isoforms |
| 2026-11-10 | 02 | MSA: MAFFT (`--auto`), plotted with pyMSAviz | user request |

## Environment and verification

- Environment: `environment.yml`; lock file for result runs: not yet
- Last checks run (2026-11-10, offline, made-up inputs): `ruff check`; all notebook cells parse; immunogen sheets of
  `Antibodies.xlsx` read (mono 22 rows / 14 with UniProt ID, poly 42 / 40); epitope parsing of every poly cell;
  miniprot GFF, GTF and GFF3 parsing; ortholog choice incl. manual pick; identity plot and pyMSAviz plot drawn
- Known limitations or failures: external tools (datasets, miniprot, gffread, BLAST, MAFFT), UniProt/NCBI downloads
  and both notebooks end to end were never run. First things to check on the server:
  - BLAST `sseqid` must equal the protein FASTA IDs (otherwise a KeyError in section 5 of 02)
  - gffread writes a `.fai` index next to the genome: a read-only reference folder will make it fail
  - `datasets download --include genome,gtf,gff3` for assemblies without annotation (fallback: genome only)

## Open questions

Undecided points. Agents flag these; they don't resolve them.

- ACTA1 and other gene families: the reciprocal check cannot separate paralogs well; `MANUAL` picks per species may be needed.
- Which identity threshold makes an antibody "worth trying" in crocodile? Not defined yet.
