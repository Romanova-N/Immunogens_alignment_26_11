# Project context

General, non-sensitive context: enough to understand and run the code.
Hypotheses, sample details and unpublished findings go in `project_context.private.md` (not in git).
Current state, decisions and open questions are in `HANDOFF.md`.

## In one sentence

Find the crocodile orthologs of cochlea marker proteins and compare them with the immunogens of commercial
antibodies, to rank which antibodies are likely to work on crocodile tissue (cryosections, Visium HD).

## Data overview

| Data type | Species | Source | Notes |
|---|---|---|---|
| Antibody / immunogen table | — | `data/raw/Antibodies.xlsx` (own) | sheets `Immunogens_mono`, `Immunogens_poly` |
| Reference proteins | immunogen species | UniProt, by accession | downloaded in step 02 |
| Genomes (+ annotation if any) | crocodilians and others | NCBI or `refs.env` | listed in `config/species.tsv` |
| Swiss-Prot | — | UniProt FTP | for the reciprocal BLAST check |

- Full dataset registry: `data/README.md`
- Reference genomes and annotations: `config/refs.example.env`, `config/species.tsv`
- Local test subset: none yet

## Conventions

- Reference protein ID: `GENE|UniProtAccession` (e.g. `PVALB|P02625`)
- Species codes: first letter of the genus + first four of the species name (`Crocodylus rhombifer` → `crhom`),
  or as set in `config/species.tsv`
- Candidate IDs in combined files: `<species code>__<protein or miniprot ID>`

## Analysis plan

1. Inventory and download genomes (step 01)
2. Orthologs, identity to immunogen regions, MSA (step 02)
3. Rank antibodies: cross-reactivity, then similarity in the epitope, then whole-protein similarity (step 03)

## Terms and abbreviations

- miniprot: spliced protein-to-genome aligner, used for species without gene annotation
- Reciprocal check: the best Swiss-Prot hit of a candidate must be the same protein as the reference
