"""Functions for 03_ranking.ipynb: rank the antibodies by cross-reactivity and by how conserved their target is."""

import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

from src.common import align_to_reference, read_fasta, region_percent
from src.nb02_orthologs import clean_protein

# a 'Cat' cell with one of these values means there is no antibody of that type
NO_ANTIBODY = {"", "none found", "no antibody", "none", "-", "n/a", "na", "nan"}

# the measure used for ranking and for the per-species columns ('identity' matches the 02 identity plots)
METRICS = ("identity", "similarity")


def check_metric(metric):
    """Raise a clear error if ranking_metric in params.yaml is not 'identity' or 'similarity'.

    Used in: 03_ranking.ipynb
    """
    if metric not in METRICS:
        raise ValueError(f"ranking_metric must be one of {METRICS}, not '{metric}' (config/params.yaml)")


# ----------------------------------------------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------------------------------------------


def normalise_gene(gene):
    """Gene name as in 02 (read_immunogen_table): stripped, upper case, inner spaces as '_'.

    Used in: 03_ranking.ipynb (through read_antibody_sheet)
    """
    return str(gene).strip().upper().replace(" ", "_")


def species_count(value):
    """Number from the '# species' cell: 'all' counts as unlimited, anything else non-numeric as NaN.

    Used in: 03_ranking.ipynb (through read_antibody_sheet)
    """
    if pd.isna(value):
        return np.nan
    if str(value).strip().lower() == "all":
        return np.inf
    return pd.to_numeric(str(value).strip(), errors="coerce")


def read_antibody_sheet(path, sheet, ab):
    """Gene, name and the antibody columns of one type ('mono' or 'poly') from the Antibodies sheet.

    The sheet has two header rows: row 1 has the groups ('Gene/Protein', 'Name', 'Monoclonal', 'Polyclonal', ...),
    row 2 the column names inside a group (Cat, Company, # species, Species, Link). A group runs from its cell in
    row 1 to the next filled cell. Returns (table, antibody_columns); the table has one row per gene plus
    'n_species' (number), 'has_antibody' and 'sheet_row' (order in the sheet).
    Used in: 03_ranking.ipynb
    """
    raw = pd.read_excel(path, sheet_name=sheet, header=None, dtype=object)
    top = [str(value).strip().lower() if pd.notna(value) else "" for value in raw.iloc[0]]
    sub = [str(value).strip() if pd.notna(value) else "" for value in raw.iloc[1]]
    for column in ("gene/protein", "name"):
        if column not in top:
            raise ValueError(f"Sheet '{sheet}': no '{column}' in the first header row. Found: {top}")
    starts = [i for i, value in enumerate(top) if value.startswith(ab)]
    if len(starts) != 1:
        raise ValueError(f"Sheet '{sheet}': expected one group starting with '{ab}' in row 1, found {len(starts)}")
    start = starts[0]
    end = next((i for i in range(start + 1, len(top)) if top[i]), len(top))
    antibody_columns = [sub[i] for i in range(start, end)]
    lower = [column.lower() for column in antibody_columns]
    for column in ("cat", "# species"):
        if column not in lower:
            raise ValueError(f"Sheet '{sheet}', group '{ab}': no '{column}' column. Found: {antibody_columns}")

    table = raw.iloc[2:, [top.index("gene/protein"), top.index("name")] + list(range(start, end))].copy()
    table.columns = ["gene", "name"] + antibody_columns
    table = table[table["gene"].notna() & (table["gene"].astype(str).str.strip() != "")]
    table["gene"] = table["gene"].map(normalise_gene)
    cat = antibody_columns[lower.index("cat")]
    count = antibody_columns[lower.index("# species")]
    table["has_antibody"] = ~table[cat].fillna("").astype(str).str.strip().str.lower().isin(NO_ANTIBODY)
    table["n_species"] = table[count].map(species_count)
    table["sheet_row"] = range(len(table))
    return table.reset_index(drop=True), antibody_columns


def step02_files(tables_dir, interim_dir):
    """The 02 outputs that 03 reads, for one antibody type.

    Used in: 03_ranking.ipynb
    """
    return {
        "references": Path(tables_dir) / "02_references.tsv",
        "epitopes": Path(tables_dir) / "02_epitopes.tsv",
        "orthologs": Path(tables_dir) / "02_orthologs.tsv",
        "not_analysed": Path(tables_dir) / "02_not_analysed.tsv",
        "reference_faa": Path(interim_dir) / "02_reference_proteins.faa",
        "ortholog_faa": Path(interim_dir) / "02_orthologs.faa",
    }


def load_step02(files):
    """Read the 02 outputs of one antibody type into a dict of tables and sequences.

    Used in: 03_ranking.ipynb
    """
    run = {
        name: pd.read_csv(files[name], sep="\t", dtype=str).fillna("")
        for name in ("references", "epitopes", "orthologs", "not_analysed")
    }
    run["reference_seqs"] = read_fasta(files["reference_faa"])
    run["ortholog_seqs"] = read_fasta(files["ortholog_faa"])
    run["epitope_positions"] = {
        row["reference"]: (int(row["start"]), int(row["end"]))
        for _, row in run["epitopes"].iterrows()
        if row["start"] != ""
    }
    return run


# ----------------------------------------------------------------------------------------------------------------
# Identity and similarity
# ----------------------------------------------------------------------------------------------------------------


def immunogen_species_codes(uniprot_organism, species_table):
    """Codes of the species in the species table that are the reference protein's own species.

    Compared by genus + species name, so 'Mus musculus' matches 'Mus musculus (Mouse)'.
    Used in: 03_ranking.ipynb (through similarity_table)
    """

    def binomial(name):
        return " ".join(str(name).lower().replace("(", " ").split()[:2])

    target = binomial(uniprot_organism)
    return [
        code for code, species in zip(species_table["code"], species_table["species"]) if binomial(species) == target
    ]


def similarity_table(run, species_table, global_aligner):
    """One row per reference and species with an ortholog: % identical and % similar residues over the whole
    reference and over the epitope (NaN without epitope), insertions in the ortholog counted in the denominator
    (common.region_percent, same as the 02 identity plots). 'used' is False for the reference's own species.

    Used in: 03_ranking.ipynb
    """
    organism = dict(zip(run["references"]["reference"], run["references"]["uniprot_organism"]))
    rows = []
    for _, row in run["orthologs"].iterrows():
        reference = row["reference"]
        aligned = align_to_reference(
            clean_protein(run["reference_seqs"][reference]),
            clean_protein(run["ortholog_seqs"][row["combined_id"]]),
            global_aligner,
        )
        identical = aligned["states"] == 0
        similar = aligned["similar"]
        inserted = aligned["inserted_after"]
        length = len(identical)
        result = {
            "reference": reference,
            "code": row["code"],
            "candidate_id": row["candidate_id"],
            "used": row["code"] not in immunogen_species_codes(organism[reference], species_table),
            "inserted_aa": int(inserted.sum()),
            "protein_identity_pct": region_percent(identical, inserted, 1, length),
            "protein_similarity_pct": region_percent(similar, inserted, 1, length),
            "epitope_identity_pct": np.nan,
            "epitope_similarity_pct": np.nan,
        }
        if reference in run["epitope_positions"]:
            start, end = run["epitope_positions"][reference]
            result["epitope_inserted_aa"] = int(inserted[start - 1 : end - 1].sum())
            result["epitope_identity_pct"] = region_percent(identical, inserted, start, end)
            result["epitope_similarity_pct"] = region_percent(similar, inserted, start, end)
        rows.append(result)
    return pd.DataFrame(rows)


def protein_summary(scores, species_codes, metric):
    """Per reference: means over the used species (identity and similarity), which species were used or left out,
    and one column per species with the ranking metric (whole protein and epitope; left-out species shown too).

    Used in: 03_ranking.ipynb
    """
    columns = ["epitope_similarity_pct", "protein_similarity_pct", "epitope_identity_pct", "protein_identity_pct"]
    summary = pd.DataFrame(index=sorted(scores["reference"].unique()))
    used = scores[scores["used"]]
    means = used.groupby("reference")[columns].mean()
    for column in columns:
        summary[f"mean_{column}"] = means[column]
    ordered = {code: i for i, code in enumerate(species_codes)}

    def code_list(codes):
        return ", ".join(sorted(codes, key=lambda code: ordered.get(code, len(ordered))))

    summary["n_species_used"] = used.groupby("reference")["code"].nunique()
    summary["n_species_used"] = summary["n_species_used"].fillna(0).astype(int)
    summary["species_used"] = used.groupby("reference")["code"].agg(code_list)
    summary["species_left_out"] = scores[~scores["used"]].groupby("reference")["code"].agg(code_list)
    summary[["species_used", "species_left_out"]] = summary[["species_used", "species_left_out"]].fillna("")

    for kind in ("protein", "epitope"):
        wide = scores.pivot(index="reference", columns="code", values=f"{kind}_{metric}_pct")
        for code in species_codes:
            if code in wide.columns:
                summary[f"{code} {kind} {metric} (%)"] = wide[code]
    return summary


# ----------------------------------------------------------------------------------------------------------------
# Ranking
# ----------------------------------------------------------------------------------------------------------------


def rank_antibodies(antibodies, run, summary, cross_reactivity_min, ab, metric):
    """Ranked list of the proteins with an antibody of this type, plus the ones left out with the reason.

    Level 1: more than cross_reactivity_min species in '# species', ordered by that number (alignment not used;
    NA if the protein could not be analysed). The rest: level 2 if the epitope position is known, by mean epitope
    <metric>; level 3 otherwise, by mean whole-protein <metric>. Ties: protein <metric>, then sheet order.
    Returns (ranked, not_included); not_included has gene and reason.
    Used in: 03_ranking.ipynb
    """
    gene_to_reference = dict(zip(run["references"]["gene"], run["references"]["reference"]))
    no_uniprot = set(run["not_analysed"]["gene"]) if "gene" in run["not_analysed"] else set()
    rows = []
    not_included = []
    for _, antibody in antibodies.iterrows():
        gene = antibody["gene"]
        if not antibody["has_antibody"]:
            not_included.append({"gene": gene, "reason": f"no {ab}clonal antibody"})
            continue

        reference = gene_to_reference.get(gene)
        if reference is None:
            reason = "no UniProt ID in the immunogen sheet" if gene in no_uniprot else "not in the immunogen sheet"
        elif reference not in summary.index:
            reason = "no ortholog found"
        elif summary.loc[reference, "n_species_used"] == 0:
            reason = "ortholog only in the immunogen's own species"
        else:
            reason = ""

        if antibody["n_species"] > cross_reactivity_min:
            level = 1
        elif reason:
            not_included.append({"gene": gene, "reason": reason})
            continue
        elif reference in run["epitope_positions"]:
            level = 2
        else:
            level = 3

        row = {"level": level, "gene": gene, "reference": reference or "", "note": reason}
        row.update(antibody.drop(["gene", "has_antibody"]).to_dict())
        if reference in summary.index:
            row.update(summary.loc[reference].to_dict())
        if reference in run["epitope_positions"]:
            start, end = run["epitope_positions"][reference]
            row["epitope (aa)"] = f"{start}-{end}"
        rows.append(row)

    ranked = pd.DataFrame(rows)
    if ranked.empty:
        return ranked, pd.DataFrame(not_included, columns=["gene", "reason"])
    epitope_mean = f"mean_epitope_{metric}_pct"
    protein_mean = f"mean_protein_{metric}_pct"
    for column in (epitope_mean, protein_mean, "epitope (aa)"):
        if column not in ranked:
            ranked[column] = np.nan
    # one sort key per level: higher is better, so sort on the negative
    ranked["_key"] = np.select(
        [ranked["level"] == 1, ranked["level"] == 2],
        [-ranked["n_species"], -ranked[epitope_mean]],
        -ranked[protein_mean],
    )
    ranked["_tie"] = -ranked[protein_mean].fillna(-1)
    ranked = ranked.sort_values(["level", "_key", "_tie", "sheet_row"]).drop(columns=["_key", "_tie"])
    ranked.insert(0, "rank", range(1, len(ranked) + 1))
    levels = {1: "1: cross-reactivity", 2: f"2: epitope {metric}", 3: f"3: protein {metric}"}
    ranked["level"] = ranked["level"].map(levels)
    return ranked.reset_index(drop=True), pd.DataFrame(not_included, columns=["gene", "reason"])


def not_included_text(not_included):
    """All left-out genes in one line, grouped by reason: 'reason: GENE1, GENE2; reason: ...'.

    Used in: 03_ranking.ipynb
    """
    if not_included.empty:
        return "none"
    groups = not_included.groupby("reason", sort=False)["gene"].agg(lambda genes: ", ".join(genes))
    return "; ".join(f"{reason}: {genes}" for reason, genes in groups.items())


# ----------------------------------------------------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------------------------------------------------

EXCEL_NAMES = {
    "rank": "Rank",
    "level": "Level",
    "gene": "Gene/Protein",
    "name": "Name",
    "uniprot_id": "UniProt ID",
    "uniprot_organism": "Reference organism",
    "epitope (aa)": "Epitope (aa)",
    "mean_epitope_similarity_pct": "Mean epitope similarity (%)",
    "mean_protein_similarity_pct": "Mean protein similarity (%)",
    "mean_epitope_identity_pct": "Mean epitope identity (%)",
    "mean_protein_identity_pct": "Mean protein identity (%)",
    "n_species_used": "N species in mean",
    "species_used": "Species in mean",
    "species_left_out": "Left out (immunogen's species)",
    "note": "Note",
}


def excel_table(ranked, antibody_columns, references, metric):
    """The ranked table with readable column names, antibody columns right after the protein, and the
    ranking metric's columns before the other metric's.

    Used in: 03_ranking.ipynb
    """
    table = ranked.merge(references[["reference", "uniprot_id", "uniprot_organism"]], on="reference", how="left")
    species_columns = [column for column in table.columns if column.endswith(f" {metric} (%)")]
    other = [m for m in METRICS if m != metric][0]
    means = [f"mean_{kind}_{m}_pct" for m in (metric, other) for kind in ("epitope", "protein")]
    order = (
        ["rank", "level", "gene", "name"]
        + antibody_columns
        + ["uniprot_id", "uniprot_organism", "epitope (aa)"]
        + means
        + ["n_species_used", "species_used", "species_left_out", "note"]
        + species_columns
    )
    for column in order:
        if column not in table:
            table[column] = np.nan
    table = table[order].rename(columns=EXCEL_NAMES)
    percent = [column for column in table.columns if column.endswith("(%)")]
    table[percent] = table[percent].astype(float).round(1)
    return table


def write_ranking_excel(table, not_included_line, out_path, title):
    """Write the ranked table to Excel, with the left-out genes in one cell under the table.

    Used in: 03_ranking.ipynb
    """
    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        table.to_excel(writer, sheet_name="ranking", index=False)
        sheet = writer.sheets["ranking"]
        for cell in sheet[1]:
            cell.font = Font(bold=True)
            cell.alignment = Alignment(wrap_text=True, vertical="top")
        sheet.freeze_panes = "D2"
        for i, column in enumerate(table.columns, start=1):
            letter = get_column_letter(i)
            if column.endswith("(%)"):
                for cell in sheet[letter][1:]:
                    cell.number_format = "0.0"
                width = 12
            elif column in ("Link", "Species", "Note", "Name"):
                width = 40
            elif column == "Level":
                width = 22
            elif column == "Rank":
                width = 6
            else:
                width = 14
            sheet.column_dimensions[letter].width = width
            if column == "Link":
                for cell in sheet[letter][1:]:
                    if isinstance(cell.value, str) and cell.value.startswith("http"):
                        cell.hyperlink = cell.value
                        cell.style = "Hyperlink"

        # one merged cell under the table for the left-out proteins, then a line saying what the ranking is
        last_column = min(len(table.columns), 9)
        for row, text, font in [
            (len(table) + 3, f"Not included: {not_included_line}", Font(bold=False)),
            (len(table) + 4, title, Font(italic=True, color="777777")),
        ]:
            cell = sheet.cell(row=row, column=1, value=text)
            cell.font = font
            cell.alignment = Alignment(wrap_text=True, vertical="top")
            sheet.merge_cells(start_row=row, start_column=1, end_row=row, end_column=last_column)
            sheet.row_dimensions[row].height = 15 * (1 + len(text) // 140)


def copy_ranked_figures(ranked, figure_dir, out_dir):
    """Copy the 02 identity and MSA plots of every ranked protein to out_dir as 03_<rank>_<rest of the name>.

    The originals are not touched. Returns (copied, missing, stale): stale are files already in out_dir that
    this ranking did not write (from an earlier ranking); they are listed, not deleted.
    Used in: 03_ranking.ipynb
    """
    figure_dir = Path(figure_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    copied = []
    missing = []
    for _, row in ranked.iterrows():
        if not row["reference"]:
            missing.append(f"{row['gene']} (not analysed)")
            continue
        label = row["reference"].replace("|", "_")
        for kind in ("identity", "msa"):
            sources = sorted((figure_dir / kind).glob(f"02_{kind}_{label}.*"))
            if not sources:
                missing.append(f"02_{kind}_{label}")
            for source in sources:
                target = out_dir / f"03_{row['rank']:02d}_{source.name.removeprefix('02_')}"
                shutil.copy2(source, target)
                copied.append(target.name)
    stale = sorted(path.name for path in out_dir.iterdir() if path.is_file() and path.name not in copied)
    return copied, missing, stale
