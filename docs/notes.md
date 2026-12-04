# Project notes

Dated log of decisions, problems and results. Newest at the top. One short entry per event.
The current summary is in `HANDOFF.md`; this file keeps the history.

Format:

```
## YYYY-MM-DD — step NN
- Decision / finding / problem, in one or two lines
- Reason or evidence (link to notebook, report or paper)
```

## 2026-11-13 — step 03
- Ranking switched from similarity to identity (`ranking_metric` in `params.yaml`), so the table matches the plots.
- New `03_ranking.ipynb` + `src/nb03_ranking.py`: ranked Excel per antibody type from the 02 outputs and the
  `Antibodies` sheet; plot copies with the rank in `results/figures/<ab>/ranked/` (originals untouched).
- Ranking rules and the similarity measure: see the decision table in `HANDOFF.md`.
- Tested only on made-up 02 outputs (random sequences); numbers from that run mean nothing.
- Identity/similarity now count insertions in the ortholog inside the aligned region (not its end extensions) in the
  denominator, in both the 02 plots and 03; insertions are marked on the plot strips and counted in the legend.
  `residue_states` (02) and `residue_matches` (03) replaced by `common.align_to_reference`.

## 2026-11-12 — steps 01, 02
- New `proteins` column in the species table; NCBI `protein.faa` is used directly when available (also downloaded by 01).
- Reason: gffread translates the genome, which differs from the curated protein for selenoproteins (e.g. GPX2), RefSeq
  transcripts that don't match the reference genome, and non-AUG starts.
- Gene names for proteome hits come from `protein_id` on the GFF/GTF CDS lines; U is written as X before alignment.
- Fixes from the first server run: PATH for tools in Jupyter kernels (`src/paths.py`); miniprot index built under a
  temporary name; `cds_from_genomic.fna` no longer mistaken for the genome.

## 2026-11-10 — steps 01, 02
- Project moved to the template structure; the single notebook split into 01_genomes and 02_orthologs with functions in `src/`.
- Nile crocodile part removed; species now come from `config/species.tsv` (annotation → gffread, none → miniprot).
- Immunogen table read from Excel (sheet chosen in `params.yaml`), epitope sequences located in the protein, MSA added.
- Not run yet: written without access to the server or test data.
