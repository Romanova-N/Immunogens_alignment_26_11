# Crocodile orthologs of antibody targets

> How similar are crocodile proteins to the immunogens of commercial antibodies, and which antibodies are worth trying?

## Status

See `HANDOFF.md` for the current state and next step.

## Setup

```bash
mamba env create -f environment.yml
mamba activate croc_orthologs
python -m ipykernel install --user --name croc_orthologs --display-name "Python (croc_orthologs)"
nbstripout --install
pre-commit install
```

Reference files are read from `~/refs.env` (one per machine). The variables this project needs are listed in
`config/refs.example.env`.

## How to run

1. Put the antibody table (`Antibodies.xlsx`, sheets `Immunogens_mono` / `Immunogens_poly`) in `data/raw/`.
2. List the species in `config/species_draft.tsv` and run `notebooks/01_genomes.ipynb`.
   It shows which NCBI assemblies exist, downloads the ones you choose and writes `config/species.tsv`.
3. Set `immunogen_sheet` in `config/params.yaml` and run `notebooks/02_orthologs.ipynb`.
   Results go to `results/tables/mono/` or `.../poly/` (same for figures). Run again with the other sheet.
4. Run `notebooks/03_ranking.ipynb`: one ranked Excel per antibody type (`results/tables/<ab>/03_ranking_<ab>.xlsx`)
   and the plots copied with their rank to `results/figures/<ab>/ranked/`.

## Layout

| Folder | Contents | In git |
|---|---|---|
| `notebooks/` | Analysis notebooks `NN_name.ipynb` and their `.html` exports | `.ipynb` only, without outputs |
| `src/`, `R/` | Python and R functions: `common`, `nbNN_name`, `plotting` | Yes |
| `scripts/` | Command-line scripts and SLURM jobs | Yes |
| `workflows/` | Workflow definitions (e.g. Snakemake) | Yes |
| `config/` | Parameters, species table and required reference variables | Yes |
| `metadata/` | Sample sheet and data dictionary | Depends on data policy |
| `data/` | `raw/` (read-only), `interim/`, `processed/`; registry in `data/README.md` | Only README |
| `results/` | `figures/`, `tables/` | No |
| `logs/` | Tool logs | No |
| `docs/` | Project context, decision log | Yes, except `*.private.*` |

All files from one analysis step share the prefix `NN_`. Rules for people and AI agents: `AGENTS.md`, `RULES.md`.
