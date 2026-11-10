"""Functions shared by more than one notebook.

Each function lists the notebooks that use it in a `Used in:` line.
Functions used by one notebook only belong in `src/nbNN_name.py`.
"""

import shutil
import subprocess
from pathlib import Path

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

    Used in: 02_orthologs.ipynb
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


SPECIES_COLUMNS = ["species", "code", "accession", "genome", "annotation"]


def read_species_table(path):
    """Read a species table (tab-separated, # = comment) with all columns as text, empty cells as "".

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    table = pd.read_csv(path, sep="\t", comment="#", dtype=str).fillna("")
    for column in SPECIES_COLUMNS:
        if column not in table.columns:
            table[column] = ""
        table[column] = table[column].str.strip()
    return table[SPECIES_COLUMNS]


def check_species_table(table):
    """Print, per species, whether the genome and annotation files exist; return True if all genomes exist.

    Used in: 01_genomes.ipynb, 02_orthologs.ipynb
    """
    all_found = True
    for _, row in table.iterrows():
        genome = resolve_path(row["genome"])
        annotation = resolve_path(row["annotation"])
        genome_ok = genome is not None and genome.exists()
        if annotation is None:
            annotation_text = "none -> miniprot"
        elif annotation.exists():
            annotation_text = "found"
        else:
            annotation_text = "MISSING"
            all_found = False
        print(
            f"{row['code']:8s} {row['species']:30s} genome: {'found' if genome_ok else 'MISSING'}"
            f"   annotation: {annotation_text}"
        )
        all_found = all_found and genome_ok
    return all_found
