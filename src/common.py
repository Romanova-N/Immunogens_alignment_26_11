"""Functions shared by more than one notebook.

Each function lists the notebooks that use it in a `Used in:` line.
Functions used by one notebook only belong in `src/nbNN_name.py`.
"""

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from src.paths import resolve_path


def check_tools(tools):
    """Print where each command-line tool is found; raise an error if one is missing.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    missing = []
    for tool in tools:
        location = shutil.which(tool)
        print(f"{tool:12s} {location or 'NOT FOUND'}")
        if location is None:
            missing.append(tool)
    if missing:
        raise RuntimeError(f"Missing tools: {missing}. Activate the project environment (environment.yml).")


def run_command(command, log_path, stdout_path=None):
    """Run a command (list of strings), append its stderr to log_path, optionally write stdout to a file.

    Returns stdout as text when stdout_path is None. Raises an error with the log location if the command fails.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "a") as log:
        log.write("\n$ " + " ".join(str(part) for part in command) + "\n")
        log.flush()
        if stdout_path is None:
            result = subprocess.run(command, stdout=subprocess.PIPE, stderr=log, text=True)
            output = result.stdout
        else:
            with open(stdout_path, "w") as out:
                result = subprocess.run(command, stdout=out, stderr=log, text=True)
            output = None
    if result.returncode != 0:
        raise RuntimeError(f"{command[0]} failed (exit code {result.returncode}); see {log_path}")
    return output


def read_fasta(path):
    """Read a FASTA file into a dict {sequence_id: sequence}; the ID is the header up to the first space.

    Used in: 02_orthologs.ipynb, 03_ranking.ipynb (through nb03_ranking)
    """
    sequences = {}
    name = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            elif name is not None:
                sequences[name].append(line)
    return {name: "".join(parts) for name, parts in sequences.items()}


def write_fasta(sequences, path, line_length=60):
    """Write a dict {header: sequence} to a FASTA file.

    Used in: 02_orthologs.ipynb
    """
    with open(path, "w") as f:
        for header, sequence in sequences.items():
            f.write(f">{header}\n")
            for i in range(0, len(sequence), line_length):
                f.write(sequence[i : i + line_length] + "\n")


def fetch_uniprot(accession):
    """Download one UniProt entry as FASTA; return (header, sequence).

    Used in: 02_orthologs.ipynb
    """
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    lines = response.text.strip().splitlines()
    if not lines or not lines[0].startswith(">"):
        raise ValueError(f"{accession}: UniProt did not return FASTA")
    return lines[0][1:], "".join(lines[1:])


SPECIES_COLUMNS = ["species", "code", "accession", "genome", "annotation", "proteins"]


def read_species_table(path):
    """Read a species table (tab-separated, # = comment) with all columns as text, empty cells as "".

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb, 03_ranking.ipynb
    """
    table = pd.read_csv(path, sep="\t", comment="#", dtype=str).fillna("")
    for column in SPECIES_COLUMNS:
        if column not in table.columns:
            table[column] = ""
        table[column] = table[column].str.strip()
    return table[SPECIES_COLUMNS]


def file_status(path):
    """'found', 'MISSING' or 'none' for an entry of the species table.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb (through check_species_table)
    """
    if path is None:
        return "none"
    return "found" if path.exists() else "MISSING"


def protein_source(row):
    """How step 02 gets this species' proteins: 'proteome', 'annotation' (gffread) or 'miniprot'.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    if row["proteins"] != "":
        return "proteome"
    if row["annotation"] != "":
        return "annotation"
    return "miniprot"


def check_species_table(table):
    """Print, per species, whether its files exist and where its proteins will come from; True if all files exist.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    all_found = True
    for _, row in table.iterrows():
        statuses = {}
        for column in ["genome", "annotation", "proteins"]:
            statuses[column] = file_status(resolve_path(row[column]))
        if statuses["genome"] != "found" or "MISSING" in statuses.values():
            all_found = False
        print(
            f"{row['code']:8s} {row['species']:30s} genome: {statuses['genome']:8s}"
            f" annotation: {statuses['annotation']:8s} proteins: {statuses['proteins']:8s}"
            f" -> proteins from {protein_source(row)}"
        )
    return all_found


def align_to_reference(reference_seq, ortholog_seq, global_aligner):
    """Global alignment of an ortholog to its reference, summarised per reference residue.

    Returns a dict of arrays, each as long as the reference:
    - states: 0 identical, 1 different, 2 gap in the ortholog
    - similar: True if identical or BLOSUM62 score > 0 (BLAST 'positives')
    - inserted_after: number of ortholog residues inserted right after this reference residue. Only insertions
      between aligned residues count; extra residues at the ortholog's ends (other isoform, signal peptide) don't.
    Used in: 02_orthologs.ipynb, 03_ranking.ipynb (through nb03_ranking), plotting.plot_identity
    """
    matrix = global_aligner.substitution_matrix
    alignment = global_aligner.align(reference_seq, ortholog_seq)[0]
    columns = list(zip(alignment[0], alignment[1]))
    paired = [
        i
        for i, (reference_letter, ortholog_letter) in enumerate(columns)
        if reference_letter != "-" and ortholog_letter != "-"
    ]
    first_pair, last_pair = (paired[0], paired[-1]) if paired else (0, -1)

    states = []
    similar = []
    inserted_after = np.zeros(len(reference_seq), dtype=int)
    for i, (reference_letter, ortholog_letter) in enumerate(columns):
        if reference_letter == "-":
            if first_pair < i < last_pair:
                inserted_after[len(states) - 1] += 1
            continue
        if ortholog_letter == "-":
            states.append(2)
            similar.append(False)
            continue
        same = reference_letter == ortholog_letter
        try:
            positive = matrix[reference_letter, ortholog_letter] > 0
        except (KeyError, IndexError):
            positive = False
        states.append(0 if same else 1)
        similar.append(same or positive)
    return {"states": np.array(states), "similar": np.array(similar), "inserted_after": inserted_after}


def region_percent(matches, inserted_after, start, end):
    """% of reference residues start..end (1-based) that match, with insertions inside the region added to the
    denominator: a fully identical 20-aa epitope with a 10-aa insertion in the middle gives 20/30 = 67%.

    matches: boolean array per reference residue (states == 0 for identity, or similar).
    Used in: 03_ranking.ipynb (through nb03_ranking), plotting.plot_identity
    """
    region = matches[start - 1 : end]
    insertions = inserted_after[start - 1 : end - 1].sum()  # only between residues of the region
    return 100 * region.sum() / (len(region) + insertions)


def window_percent(matches, inserted_after, window):
    """% matching residues in a sliding window around every reference residue (shorter at the ends),
    insertions inside the window counted in the denominator, as in region_percent.

    Used in: plotting.plot_identity
    """
    n_residues = len(matches)
    match_sum = np.concatenate([[0], np.cumsum(matches)])
    insert_sum = np.concatenate([[0], np.cumsum(inserted_after)])
    result = np.empty(n_residues)
    for i in range(n_residues):
        low = max(0, i - window // 2)
        high = min(n_residues, i + (window - 1) // 2 + 1)  # exclusive
        insertions = insert_sum[high - 1] - insert_sum[low]
        result[i] = 100 * (match_sum[high] - match_sum[low]) / ((high - low) + insertions)
    return result
