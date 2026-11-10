# Data

Data files are not in git. This file records where every dataset comes from, so results can be traced to their inputs.

## Folders

- `raw/` — inputs exactly as received or downloaded. Never modified.
  - `Antibodies.xlsx` — antibody table with the immunogen sheets (put here by hand)
  - `genomes/<code>_<accession>/` — NCBI genomes downloaded by `01_genomes.ipynb`
  - `uniprot_sprot.fasta` — Swiss-Prot, downloaded by `02_orthologs.ipynb`
- `interim/` — intermediate files from individual steps (`NN_` prefix); can be regenerated
- `processed/` — analysis-ready data (`NN_` prefix)

On a laptop, these folders contain only the small test subset.

## Dataset registry

| Dataset | Source / accession | Version or date | Location (server) | Checksum (md5) | Access notes |
|---|---|---|---|---|---|
| Antibodies.xlsx | own table | <!-- date --> | `data/raw/` |  |  |
| C. rhombifer genome | GCA_038503035.1 | ASM3850303v1 | `refs.env: CUBAN_C_GENOME` |  |  |
| Swiss-Prot | UniProt FTP, current release | <!-- release --> | `data/raw/` |  |  |
| Other genomes | see `config/species.tsv` | | `data/raw/genomes/` |  |  |

Make a checksum with `md5sum file > file.md5` (Linux) or `md5 file` (macOS).

## Test subset

| File | Made from | How (script / notebook) | Size |
|---|---|---|---|
|  |  |  |  |
