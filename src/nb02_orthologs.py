"""Functions for 02_orthologs.ipynb: immunogens, species proteins, orthologs, identity and MSA."""

import gzip
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from Bio.Align import PairwiseAligner, substitution_matrices

from src.common import fetch_uniprot, run_command

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"

# Excel column (lower case, stripped) -> short name used in the code
IMMUNOGEN_COLUMNS = {
    "gene/protein": "gene",
    "name": "name",
    "animal of immunogen origin": "immunogen_species",
    "epitope seq": "epitope",
    "uniprot id": "uniprot_id",
    "link": "link",
    "notes": "notes",
}

SWISSPROT_URL = (
    "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz"
)


# ----------------------------------------------------------------------------------------------------------------
# Immunogen table
# ----------------------------------------------------------------------------------------------------------------


def antibody_type(sheet):
    """'mono' or 'poly' from the sheet name (e.g. 'Immunogens_mono'); results go to a subfolder with that name.

    Used in: 02_orthologs.ipynb
    """
    name = sheet.lower()
    if "mono" in name:
        return "mono"
    if "poly" in name:
        return "poly"
    raise ValueError(f"Sheet name '{sheet}' contains neither 'mono' nor 'poly'")


def read_immunogen_table(path, sheet):
    """Read one immunogen sheet; column names are matched ignoring case and surrounding spaces.

    Returns a table with the short column names from IMMUNOGEN_COLUMNS, all values as stripped text.
    Used in: 02_orthologs.ipynb
    """
    table = pd.read_excel(path, sheet_name=sheet, dtype=str).fillna("")
    table.columns = [str(column).strip().lower() for column in table.columns]
    missing = [column for column in IMMUNOGEN_COLUMNS if column not in table.columns]
    if missing:
        raise ValueError(f"Sheet '{sheet}' has no column(s) {missing}. Found: {list(table.columns)}")
    table = table[list(IMMUNOGEN_COLUMNS)].rename(columns=IMMUNOGEN_COLUMNS)
    for column in table.columns:
        table[column] = table[column].str.strip()
    table["gene"] = table["gene"].str.upper().str.replace(" ", "_")
    return table


def split_by_uniprot(table):
    """Split the immunogen table into rows with a UniProt ID and rows without (those are not analysed).

    Duplicated UniProt IDs are kept once (first row). Returns (with_id, without_id, duplicates).
    Used in: 02_orthologs.ipynb
    """
    has_id = table["uniprot_id"] != ""
    with_id = table[has_id]
    duplicates = with_id[with_id.duplicated("uniprot_id")]
    with_id = with_id.drop_duplicates("uniprot_id").reset_index(drop=True)
    return with_id, table[~has_id].reset_index(drop=True), duplicates


# ----------------------------------------------------------------------------------------------------------------
# Reference proteins (UniProt)
# ----------------------------------------------------------------------------------------------------------------


def header_field(header, key):
    """Value of a UniProt header field such as OS= (organism) or GN= (gene); '' if absent.

    Used in: 02_orthologs.ipynb (through other functions)
    """
    if key == "OS":
        match = re.search(r" OS=(.+?) OX=", str(header))
    else:
        match = re.search(rf" {key}=(\S+)", str(header))
    return match.group(1) if match else ""


def protein_name(header):
    """Protein name from a UniProt header (text between the entry name and ' OS='), lower case; '' if none.

    Used in: 02_orthologs.ipynb (through other functions)
    """
    match = re.search(r"\|\S+ (.+?) OS=", str(header))
    return match.group(1).lower() if match else ""


def download_references(immunogens):
    """Download the UniProt protein of every immunogen row.

    Returns (sequences, info): sequences is {reference_id: sequence} with reference_id = 'GENE|ACCESSION';
    info has one row per reference with UniProt organism, gene symbol and protein name.
    Selenocysteine (U) is replaced by X, because the alignment matrices have no U.
    Used in: 02_orthologs.ipynb
    """
    sequences = {}
    rows = []
    for _, row in immunogens.iterrows():
        accession = row["uniprot_id"]
        header, sequence = fetch_uniprot(accession)
        if header.split("|")[1] != accession:
            raise ValueError(f"{accession}: UniProt returned a different entry: {header}")
        if "U" in sequence:
            print(f"{accession}: selenocysteine (U) replaced by X")
            sequence = sequence.replace("U", "X")
        unexpected = set(sequence) - set(AMINO_ACIDS + "X")
        if unexpected:
            raise ValueError(f"{accession}: unexpected characters {unexpected}")

        reference_id = f"{row['gene']}|{accession}"
        sequences[reference_id] = sequence
        rows.append(
            {
                "reference": reference_id,
                "gene": row["gene"],
                "uniprot_id": accession,
                "uniprot_organism": header_field(header, "OS"),
                "uniprot_gene": header_field(header, "GN"),
                "protein_name": protein_name(header),
                "length": len(sequence),
                "immunogen_species": row["immunogen_species"],
                "epitope_text": row["epitope"],
            }
        )
    return sequences, pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------------
# Epitopes
# ----------------------------------------------------------------------------------------------------------------


def make_aligner(mode, gap_open, gap_extend):
    """BLOSUM62 pairwise aligner ('global' or 'local'); end gaps are free in global mode.

    Used in: 02_orthologs.ipynb
    """
    aligner = PairwiseAligner(
        mode=mode,
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=gap_open,
        extend_gap_score=gap_extend,
    )
    if mode == "global":
        aligner.end_gap_score = 0
    return aligner


def find_epitope_sequence(text, min_length):
    """Longest run of amino-acid letters (at least min_length) in the epitope cell; '' if none.

    Used in: 02_orthologs.ipynb (through parse_epitope)
    """
    runs = re.findall(rf"[{AMINO_ACIDS}]{{{min_length},}}", text)
    return max(runs, key=len) if runs else ""


def find_epitope_range(text, protein_length):
    """Residue range written in the epitope cell, as (start, end); None if there is none.

    Understands 'aa 20–215', 'aa 100–C-terminus' and 'full length'.
    Used in: 02_orthologs.ipynb (through parse_epitope)
    """
    match = re.search(r"aa\s*(\d+)\s*[–—-]\s*(\d+)", text)
    if match:
        return int(match.group(1)), int(match.group(2))
    match = re.search(r"aa\s*(\d+)\s*[–—-]\s*C-?\s*term", text, flags=re.IGNORECASE)
    if match:
        return int(match.group(1)), protein_length
    if re.search(r"full[\s-]*length", text, flags=re.IGNORECASE):
        return 1, protein_length
    return None


def locate_sequence(epitope, protein, local_aligner):
    """Find an epitope sequence in a protein: exact match first, else the best local alignment.

    Returns (start, end, percent_identity, method) with 1-based protein coordinates.
    Used in: 02_orthologs.ipynb (through parse_epitope)
    """
    position = protein.find(epitope)
    if position >= 0:
        return position + 1, position + len(epitope), 100.0, "sequence, exact match"

    alignment = local_aligner.align(protein, epitope)[0]
    protein_blocks = alignment.aligned[0]
    epitope_blocks = alignment.aligned[1]
    matches = 0
    for (p_start, p_end), (e_start, _) in zip(protein_blocks, epitope_blocks):
        for offset in range(p_end - p_start):
            if protein[p_start + offset] == epitope[e_start + offset]:
                matches += 1
    start = int(protein_blocks[0][0]) + 1
    end = int(protein_blocks[-1][1])
    return start, end, round(100 * matches / len(epitope), 1), "sequence, local alignment"


def parse_epitope(text, protein, min_length, local_aligner):
    """Epitope position in the reference protein from the 'epitope seq' cell.

    A sequence in the cell wins over a written range (ranges often refer to another isoform); differences are noted.
    Returns a dict: start, end, source, identity_pct, note (start/end are None if nothing usable was found).
    Used in: 02_orthologs.ipynb
    """
    result = {"start": None, "end": None, "source": "", "identity_pct": None, "note": ""}
    if not text:
        result["source"] = "no epitope given"
        return result

    sequence = find_epitope_sequence(text, min_length)
    written_range = find_epitope_range(text, len(protein))
    other_accession = re.search(r"\b(BC\d+|[NX]P_\d+(\.\d+)?|NM_\d+)\b", text)
    notes = []

    if sequence:
        start, end, identity, method = locate_sequence(sequence, protein, local_aligner)
        result.update(start=start, end=end, source=method, identity_pct=identity)
        if identity < 100:
            notes.append(f"sequence matches the protein with {identity}% identity")
        if written_range and written_range != (start, end):
            notes.append(f"written range {written_range[0]}-{written_range[1]} differs from sequence position")
    elif written_range and written_range[0] > len(protein):
        result["source"] = "written range, not usable"
        notes.append(f"range {written_range[0]}-{written_range[1]} starts beyond the protein length {len(protein)}")
    elif written_range:
        start, end = written_range
        result.update(start=start, end=min(end, len(protein)), source="written range")
        if end > len(protein):
            notes.append(f"range end {end} is beyond the protein length {len(protein)}")
        if other_accession:
            notes.append(f"range refers to {other_accession.group(1)}, may differ from the UniProt isoform")
    else:
        result["source"] = "not readable"
        notes.append("no sequence or aa range found in the cell")

    result["note"] = "; ".join(notes)
    return result


def epitope_table(reference_info, reference_sequences, min_length, local_aligner):
    """One row per reference with the epitope position found by parse_epitope.

    Used in: 02_orthologs.ipynb
    """
    rows = []
    for _, row in reference_info.iterrows():
        protein = reference_sequences[row["reference"]]
        epitope = parse_epitope(row["epitope_text"], protein, min_length, local_aligner)
        rows.append({"reference": row["reference"], "epitope_text": row["epitope_text"], **epitope})
    table = pd.DataFrame(rows)
    table["start"] = table["start"].astype("Int64")
    table["end"] = table["end"].astype("Int64")
    return table


# ----------------------------------------------------------------------------------------------------------------
# Candidate proteins per species
# ----------------------------------------------------------------------------------------------------------------


def proteins_from_annotation(genome, annotation, out_faa, log_path):
    """Translate all annotated transcripts (genome + GTF/GFF) with gffread; skipped if out_faa exists.

    Used in: 02_orthologs.ipynb
    """
    if Path(out_faa).exists():
        print(f"{out_faa.name}: already there")
        return
    # -S writes stop codons as '*' (BLAST and the aligners understand '*', not '.')
    run_command(["gffread", str(annotation), "-g", str(genome), "-S", "-y", str(out_faa)], log_path)


def annotation_genes(annotation):
    """Map transcript IDs and protein IDs -> annotated gene name, from a GTF or GFF3 file.

    Transcript IDs match gffread proteins; protein IDs (protein_id on CDS lines) match NCBI protein.faa.
    Used in: 02_orthologs.ipynb
    """
    genes = {}
    with open(annotation) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in ("transcript", "mRNA", "CDS"):
                continue
            attributes = {}
            for item in fields[8].strip().split(";"):
                item = item.strip()
                if "=" in item:  # GFF3: key=value
                    key, value = item.split("=", 1)
                elif " " in item:  # GTF: key "value"
                    key, value = item.split(" ", 1)
                else:
                    continue
                attributes[key] = value.strip('"')
            gene = attributes.get("gene_name") or attributes.get("gene") or attributes.get("gene_id", "")
            if fields[2] == "CDS":
                identifier = attributes.get("protein_id")
            else:
                identifier = attributes.get("transcript_id") or attributes.get("ID")
            if identifier:
                genes[identifier] = gene
    return genes


def blast_forward(references_faa, proteins_faa, db_prefix, out_tsv, params, log_path):
    """BLAST the reference proteins against one species' proteins; return the hits as a table.

    Used in: 02_orthologs.ipynb
    """
    if not Path(f"{db_prefix}.pdb").exists():
        run_command(["makeblastdb", "-in", str(proteins_faa), "-dbtype", "prot", "-out", str(db_prefix)], log_path)
    run_command(
        [
            "blastp",
            "-query",
            str(references_faa),
            "-db",
            str(db_prefix),
            "-max_target_seqs",
            str(params["blast_max_target_seqs"]),
            "-evalue",
            str(params["blast_evalue"]),
            "-num_threads",
            str(params["threads"]),
            "-outfmt",
            "6 qseqid sseqid pident length qlen slen evalue bitscore",
        ],
        log_path,
        stdout_path=out_tsv,
    )
    columns = ["reference", "candidate_id", "identity_pct", "aln_len", "ref_len", "candidate_len", "evalue", "score"]
    if Path(out_tsv).stat().st_size == 0:
        print(f"{Path(out_tsv).name}: no BLAST hits")
        return pd.DataFrame(columns=columns + ["coverage_pct"])
    hits = pd.read_csv(out_tsv, sep="\t", names=columns)
    hits["coverage_pct"] = (100 * hits["aln_len"] / hits["ref_len"]).round(1)
    # one protein can be hit in two places: keep the best alignment per pair
    hits = hits.sort_values("score", ascending=False).drop_duplicates(["reference", "candidate_id"])
    return hits.reset_index(drop=True)


def run_miniprot(genome, references_faa, index_path, gff_path, params, log_path):
    """Align the reference proteins to a genome with miniprot (index built once and reused); write a clean GFF.

    Used in: 02_orthologs.ipynb
    """
    # target genome indexing
    if not Path(index_path).exists():
        # build under a temporary name, so a killed run (e.g. out of memory) never leaves a half-written index behind
        temporary_index = Path(index_path).with_suffix(".mpi.tmp")
        run_command(["miniprot", "-t", str(params["threads"]), "-d", str(temporary_index), str(genome)], log_path)
        temporary_index.rename(index_path)

    # predicting gene coordinates in the target genome
    raw_gff = Path(gff_path).with_suffix(".raw.gff")
    run_command(
        [
            "miniprot",
            "-t",
            str(params["threads"]),
            f"--outn={params['miniprot_outn']}",
            "--gff",
            str(index_path),
            str(references_faa),
        ],
        log_path,
        stdout_path=raw_gff,
    )

    # gffread stops at miniprot's '##PAF' comment lines, so all comment lines are removed
    with open(raw_gff) as fin, open(gff_path, "w") as fout:
        for line in fin:
            if not line.startswith("#"):
                fout.write(line)  # gff file with gene coordinates, CDS, exons


def read_miniprot_gff(gff_path, reference_lengths):
    """One row per miniprot hit (mRNA line): reference, ID, score, identity, coverage, location, problems.

    Used in: 02_orthologs.ipynb
    """
    rows = []
    exon_counts = {}
    with open(gff_path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attributes = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
            if fields[2] == "CDS":
                parent = attributes["Parent"]
                exon_counts[parent] = exon_counts.get(parent, 0) + 1
                continue
            if fields[2] != "mRNA":
                continue
            reference, target_start, target_end = attributes["Target"].split()
            coverage = 100 * (int(target_end) - int(target_start) + 1) / reference_lengths[reference]
            rows.append(
                {
                    "reference": reference,
                    "candidate_id": attributes["ID"],
                    "score": int(fields[5]),
                    "identity_pct": round(100 * float(attributes["Identity"]), 1),
                    "coverage_pct": round(coverage, 1),
                    "frameshifts": int(attributes.get("Frameshift", 0)),
                    "stop_codons": int(attributes.get("StopCodon", 0)),
                    "location": f"{fields[0]}:{fields[3]}-{fields[4]}{fields[6]}",
                    "gene_length_bp": int(fields[4]) - int(fields[3]) + 1,
                }
            )
    if not rows:
        print(f"{Path(gff_path).name}: no miniprot hits")
    columns = [
        "reference",
        "candidate_id",
        "score",
        "identity_pct",
        "coverage_pct",
        "frameshifts",
        "stop_codons",
        "location",
        "gene_length_bp",
    ]
    hits = pd.DataFrame(rows, columns=columns)
    hits["n_exons"] = hits["candidate_id"].map(exon_counts)
    return hits


def proteins_from_miniprot(genome, gff_path, out_faa, log_path):
    """Translate the miniprot hits into proteins with gffread.

    Used in: 02_orthologs.ipynb
    """
    run_command(["gffread", str(gff_path), "-g", str(genome), "-S", "-y", str(out_faa)], log_path)


# ----------------------------------------------------------------------------------------------------------------
# Reciprocal check against Swiss-Prot
# ----------------------------------------------------------------------------------------------------------------


def download_swissprot(out_fasta):
    """Download and unzip the current Swiss-Prot FASTA (skipped if it exists).

    Used in: 02_orthologs.ipynb
    """
    out_fasta = Path(out_fasta)
    if out_fasta.exists():
        print(f"{out_fasta.name}: already there")
        return
    gz_path = out_fasta.with_suffix(".fasta.gz")
    with requests.get(SWISSPROT_URL, stream=True, timeout=60) as response:
        response.raise_for_status()
        with open(gz_path, "wb") as f:
            for chunk in response.iter_content(chunk_size=1 << 20):
                f.write(chunk)
    with gzip.open(gz_path, "rb") as fin, open(out_fasta, "wb") as fout:
        shutil.copyfileobj(fin, fout)
    gz_path.unlink()


def reciprocal_best_hits(candidates_faa, swissprot_fasta, db_prefix, out_tsv, params, log_path):
    """BLAST every candidate against Swiss-Prot; return the best hit per candidate with its gene and name.

    Used in: 02_orthologs.ipynb
    """
    if not Path(f"{db_prefix}.pdb").exists():
        run_command(["makeblastdb", "-in", str(swissprot_fasta), "-dbtype", "prot", "-out", str(db_prefix)], log_path)
    run_command(
        [
            "blastp",
            "-query",
            str(candidates_faa),
            "-db",
            str(db_prefix),
            "-max_target_seqs",
            "5",
            "-evalue",
            str(params["blast_evalue"]),
            "-num_threads",
            str(params["threads"]),
            "-outfmt",
            "6 qseqid sseqid pident length evalue bitscore stitle",
        ],
        log_path,
        stdout_path=out_tsv,
    )
    columns = [
        "combined_id",
        "back_hit",
        "back_identity_pct",
        "back_aln_len",
        "back_evalue",
        "back_score",
        "back_title",
    ]
    if Path(out_tsv).stat().st_size == 0:
        raise ValueError("No candidate has a Swiss-Prot hit; check the reciprocal BLAST log")
    hits = pd.read_csv(out_tsv, sep="\t", names=columns)
    best = hits.groupby("combined_id").head(1).copy()
    best["back_gene"] = best["back_title"].map(lambda title: header_field(title, "GN"))
    best["back_name"] = best["back_title"].map(protein_name)
    return best.reset_index(drop=True)


def same_name(name_a, name_b):
    """True if one protein name starts with the other ('parvalbumin beta' vs 'parvalbumin beta 1').

    Used in: 02_orthologs.ipynb (through mark_orthologs)
    """
    return bool(name_a and name_b) and (name_a.startswith(name_b) or name_b.startswith(name_a))


def mark_orthologs(candidates, reference_info):
    """Add the reciprocal check to every candidate: same gene symbol or same protein name as the reference.

    Used in: 02_orthologs.ipynb
    """
    table = candidates.merge(reference_info[["reference", "uniprot_gene", "protein_name"]], on="reference", how="left")
    gene_match = []
    name_match = []
    for _, row in table.iterrows():
        back_gene = str(row["back_gene"]) if pd.notna(row["back_gene"]) else ""
        back_name = str(row["back_name"]) if pd.notna(row["back_name"]) else ""
        gene_match.append(bool(back_gene) and back_gene.upper() == str(row["uniprot_gene"]).upper())
        name_match.append(same_name(str(row["protein_name"]), back_name))
    table["gene_match"] = gene_match
    table["name_match"] = name_match
    table["is_ortholog"] = table["gene_match"] | table["name_match"]
    return table


def choose_orthologs(marked, manual):
    """Pick one ortholog per species and reference: the highest-scoring candidate that passed the reciprocal check.

    manual = {(species_code, reference): candidate_id} overrides the automatic choice.
    Adds 'top_hit_is_ortholog' (False means a stronger candidate failed the check: check paralogs by hand).
    Returns (orthologs, missing) where missing lists (species_code, reference) pairs without an ortholog.
    Used in: 02_orthologs.ipynb
    """
    marked = marked.sort_values("score", ascending=False)
    top_hits = marked.groupby(["code", "reference"]).head(1)
    top_is_ortholog = {(row["code"], row["reference"]): row["is_ortholog"] for _, row in top_hits.iterrows()}

    orthologs = marked[marked["is_ortholog"]].groupby(["code", "reference"]).head(1).copy()
    orthologs["chosen_by"] = "reciprocal check"

    for (code, reference), candidate_id in manual.items():
        pick = marked[
            (marked["code"] == code) & (marked["reference"] == reference) & (marked["candidate_id"] == candidate_id)
        ].copy()
        if pick.empty:
            print(f"WARNING: manual pick {code} / {reference} / {candidate_id} is not among the candidates")
            continue
        pick["chosen_by"] = "manual"
        keep = ~((orthologs["code"] == code) & (orthologs["reference"] == reference))
        orthologs = pd.concat([orthologs[keep], pick])

    orthologs["top_hit_is_ortholog"] = [
        top_is_ortholog[(row["code"], row["reference"])] for _, row in orthologs.iterrows()
    ]
    found = set(zip(orthologs["code"], orthologs["reference"]))
    missing = sorted(set(zip(marked["code"], marked["reference"])) - found)
    return orthologs.sort_values(["reference", "code"]).reset_index(drop=True), missing


# ----------------------------------------------------------------------------------------------------------------
# Identity along the reference and MSA
# ----------------------------------------------------------------------------------------------------------------


def residue_states(reference_seq, ortholog_seq, global_aligner):
    """State of every reference residue in a global alignment: 0 identical, 1 different, 2 gap in the ortholog.

    Used in: 02_orthologs.ipynb
    """
    alignment = global_aligner.align(reference_seq, ortholog_seq)[0]
    states = []
    for reference_letter, ortholog_letter in zip(alignment[0], alignment[1]):
        if reference_letter == "-":
            continue
        if ortholog_letter == "-":
            states.append(2)
        elif reference_letter == ortholog_letter:
            states.append(0)
        else:
            states.append(1)
    return np.array(states)


def clean_protein(sequence):
    """Protein sequence ready for alignment: trailing stop removed, internal stops ('*', '.') and
    selenocysteine (U, in NCBI protein.faa) written as X, because BLOSUM62 and MAFFT have no U.

    Used in: 02_orthologs.ipynb
    """
    sequence = sequence.rstrip("*.")
    return sequence.replace("*", "X").replace(".", "X").replace("U", "X")


def run_mafft(in_fasta, out_fasta, threads, log_path):
    """Multiple sequence alignment with MAFFT (--auto picks the strategy from the data size).

    Used in: 02_orthologs.ipynb
    """
    run_command(
        ["mafft", "--auto", "--thread", str(threads), "--quiet", str(in_fasta)], log_path, stdout_path=out_fasta
    )


def reference_columns(aligned_reference, start, end):
    """Alignment columns (1-based) of reference residues start and end, skipping gaps in the reference.

    Used in: 02_orthologs.ipynb
    """
    residue = 0
    start_column = None
    end_column = None
    for column, letter in enumerate(aligned_reference, start=1):
        if letter == "-":
            continue
        residue += 1
        if residue == start:
            start_column = column
        if residue == end:
            end_column = column
            break
    return start_column, end_column
