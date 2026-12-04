# Project handoff

Current state of the project, so the next session (agent or person) can continue without reading old chats.
Keep it short and current: rewrite sections instead of appending. The dated history goes in `docs/notes.md`.
State facts that can be verified, and link the notebook, script or report that supports them.
This file is in git: no unpublished results in detail, no sample-level details, no private paths or credentials.
Sensitive details go in `docs/project_context.private.md`.

## Current state

Steps 01 and 02 written on 2026-11-10 and run on the server since 2026-11-12 (fixes in `docs/notes.md`).
Step 03 (ranking) written on 2026-11-13; run offline on made-up 02 outputs only, not on real results yet.

## Next step

1. Rerun section 8 of `02_orthologs.ipynb` for both sheets (identity now counts insertions; plots change).
2. Run `03_ranking.ipynb` (ranks both types in one run) and check the Excel files and the "not included" line.

## Analysis steps

| Step | Notebook / script | Status | Last run (data) | Notes |
|---|---|---|---|---|
| 01 | `notebooks/01_genomes.ipynb` | run on server | — | NCBI inventory + genome download into `data/raw/genomes/` |
| 02 | `notebooks/02_orthologs.ipynb` | running on server | — | immunogens → orthologs per species → identity plots + MSA; `mono/` or `poly/` |
| 03 | `notebooks/03_ranking.ipynb` | written, tested on made-up data | — | ranked Excel per antibody type + plot copies `03_<rank>_*` in `figures/<ab>/ranked/` |

## Decisions and evidence

| Date | Step | Decision | Reason / evidence |
|---|---|---|---|
| 2026-11-10 | 02 | Nile crocodile part removed; any number of species from `config/species.tsv` | user request |
| 2026-11-12 | 02 | Species proteins: protein file (e.g. NCBI `protein.faa`) if given, else genome + GTF/GFF via gffread, else miniprot | official protein sequences differ from gffread translation for selenoproteins, RefSeq/genome mismatches, non-AUG starts |
| 2026-11-10 | 02 | Ortholog = best-scoring candidate whose best Swiss-Prot hit has the same gene symbol or protein name | as in the earlier notebook, gene symbol check added |
| 2026-11-10 | 02 | Epitope given as a sequence is located in the UniProt protein (exact match, else local alignment); a sequence wins over a stated range | ranges in vendor sheets can refer to other isoforms |
| 2026-11-10 | 02 | MSA: MAFFT (`--auto`), plotted with pyMSAviz | user request |
| 2026-11-13 | 03 | Ranking: level 1 = more than `cross_reactivity_min` (5) species in `# species` (`all` = unlimited), ordered by that number, alignment not used; then level 2 = epitope known, by mean epitope identity; level 3 = no epitope, by mean whole-protein identity | user request |
| 2026-11-13 | 03 | Ranking and per-species columns use identity (`ranking_metric: identity`), as in the 02 plots; similarity (identical or BLOSUM62 > 0) kept as extra mean columns | user choice: consistency with the plots; identity is the stricter measure for epitopes |
| 2026-11-13 | 02, 03 | Identity and similarity count insertions in the ortholog (between aligned residues) in the denominator; extra residues at the ortholog's ends are ignored. Same function (`common.align_to_reference` + `region_percent`) for the 02 plots and the 03 ranking | an insertion inside an epitope breaks it but was invisible before (e.g. a ~55-aa repeat in one ortholog) |
| 2026-11-13 | 03 | The reference protein's own species (by UniProt organism) is left out of the mean; missing orthologs are left out, not counted as 0 | user choice |
| 2026-11-13 | 03 | Level-1 proteins that could not be analysed stay ranked with NA; all other left-out proteins are listed in one cell under the table | user choice |

## Environment and verification

- Environment: `environment.yml`; lock file for result runs: not yet
- Last checks run (2026-11-10, offline, made-up inputs): `ruff check`; all notebook cells parse; immunogen sheets of
  `Antibodies.xlsx` read (mono 22 rows / 14 with UniProt ID, poly 42 / 40); epitope parsing of every poly cell;
  miniprot GFF, GTF and GFF3 parsing; ortholog choice incl. manual pick; identity plot and pyMSAviz plot drawn
- Insertion counting (2026-11-13, offline): toy alignments give the expected values (e.g. 10/15 for a 10-aa
  epitope with a 5-aa insertion; end extensions ignored); without insertions the window line equals the old one
- Step 03 check (2026-11-13, offline): ran top to bottom on made-up 02 outputs (random sequences) with the real
  `Antibodies` sheet; both Excel files and the ranked plot copies written; `ruff check` passed
- Known limitations or failures: external tools (datasets, miniprot, gffread, BLAST, MAFFT), UniProt/NCBI downloads
  and both notebooks end to end were never run. First things to check on the server:
  - BLAST `sseqid` must equal the protein FASTA IDs (otherwise a KeyError in section 5 of 02)
  - gffread writes a `.fai` index next to the genome: a read-only reference folder will make it fail
  - `datasets download --include genome,gtf,gff3` for assemblies without annotation (fallback: genome only)

## Open questions

Undecided points. Agents flag these; they don't resolve them.

- ACTA1 and other gene families: the reciprocal check cannot separate paralogs well; `MANUAL` picks per species may be needed.
- Which identity threshold makes an antibody "worth trying" in crocodile? Not defined yet.
- miniprot outputs only hits scoring ≥ 99% of the best (`--outs 0.99` default), so croc and Acomys get one candidate
  per reference and the reciprocal check cannot fall back to a second one. Loosen (`--outs`/`-p`) or keep?
- Paralogs: the epitope is only compared with the ortholog; off-target binding to croc paralogs is not assessed.
