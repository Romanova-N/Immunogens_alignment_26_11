# Project notes

Dated log of decisions, problems and results. Newest at the top. One short entry per event.
The current summary is in `HANDOFF.md`; this file keeps the history.

Format:

```
## YYYY-MM-DD — step NN
- Decision / finding / problem, in one or two lines
- Reason or evidence (link to notebook, report or paper)
```

## 2026-11-10 — steps 01, 02
- Project moved to the template structure; the single notebook split into 01_genomes and 02_orthologs with functions in `src/`.
- Nile crocodile part removed; species now come from `config/species.tsv` (annotation → gffread, none → miniprot).
- Immunogen table read from Excel (sheet chosen in `params.yaml`), epitope sequences located in the protein, MSA added.
- Not run yet: written without access to the server or test data.
