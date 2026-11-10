# Metadata

The sample sheet is the only source of sample information (species, condition, time point, replicate, batch).
Code and agents must read it from here and never infer it from sample IDs or file names.

This project has no samples yet (it works on public genomes and an antibody table), so `samples.tsv` is empty.

- `samples.tsv` — sample sheet, if it may be in git (pseudonymous IDs, no sensitive details)
- `samples.private.tsv` — use this name instead if the sheet contains sensitive or unpublished details (not in git)

| Column | Description | Allowed values / format |
|---|---|---|
| `sample_id` | Stable sample identifier | e.g. `S01` |
| `species` | Species code | see `docs/project_context.md` |
| `tissue` | Tissue | |
| `condition` | Experimental condition | |
| `timepoint` | Time point | e.g. `d0`, `d7` |
| `replicate` | Biological replicate (animal) | integer |
| `batch` | Processing / sequencing batch | |
| `file` | Path or identifier of the raw input | relative to `data/raw/` |
