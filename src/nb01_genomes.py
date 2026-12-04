"""Functions for 01_genomes.ipynb: NCBI genome inventory and downloads."""

import json
import zipfile
from pathlib import Path

import pandas as pd

from src.common import run_command
from src.paths import ROOT


def make_code(species):
    """Short species code: first letter of the genus + first four letters of the species name.

    "Crocodylus rhombifer" -> "crhom".

    Used in: 01_genomes.ipynb
    """
    genus, epithet = species.lower().split()[:2]
    return genus[0] + epithet[:4]


def ncbi_assemblies(species, log_path):
    """All NCBI assemblies for a species (and its subspecies), one row per assembly.

    Annotated assemblies come first, then by contig N50. Returns an empty table if NCBI has none.

    Used in: 01_genomes.ipynb
    """
    try:
        output = run_command(["datasets", "summary", "genome", "taxon", species, "--as-json-lines"], log_path)
    except RuntimeError:
        print(f"{species}: no assemblies found in NCBI (see {log_path})")
        return pd.DataFrame()

    rows = []
    for line in output.splitlines():
        record = json.loads(line)
        assembly = record.get("assembly_info", {})
        stats = record.get("assembly_stats", {})
        annotation = record.get("annotation_info") or {}
        gene_counts = annotation.get("stats", {}).get("gene_counts", {}) or {}
        rows.append(
            {
                "species": species,
                "organism": record["organism"]["organism_name"],
                "accession": record["accession"],
                "assembly": assembly.get("assembly_name"),
                "level": assembly.get("assembly_level"),
                "released": assembly.get("release_date"),
                "annotation": annotation.get("provider", "none"),
                "protein_coding_genes": gene_counts.get("protein_coding"),
                "contig_N50": stats.get("contig_n50"),
                "scaffold_N50": stats.get("scaffold_n50"),
                "total_length": stats.get("total_sequence_length"),
            }
        )
    table = pd.DataFrame(rows)
    if table.empty:
        return table
    table["has_annotation"] = table["annotation"] != "none"
    table = table.sort_values(["has_annotation", "contig_N50"], ascending=[False, False])
    return table.reset_index(drop=True)


def find_genome_files(folder):
    """Find the genome FASTA, the annotation (GTF preferred, else GFF3) and protein.faa in an unzipped NCBI download.

    Returns (genome_path, annotation_path, proteins_path); the last two are None if NCBI has no annotation.

    Used in: 01_genomes.ipynb
    """
    folder = Path(folder)
    # cds_from_genomic.fna and rna.fna are not the genome
    genomes = [path for path in sorted(folder.rglob("*_genomic.fna")) if not path.name.startswith("cds_from")]
    if not genomes:
        raise FileNotFoundError(f"No genome *_genomic.fna in {folder}")
    gtf = sorted(folder.rglob("*.gtf"))
    gff = sorted(folder.rglob("*.gff"))
    annotation = gtf[0] if gtf else (gff[0] if gff else None)
    proteins = sorted(folder.rglob("protein.faa"))
    return genomes[0], annotation, (proteins[0] if proteins else None)


def download_genome(accession, out_dir, include, log_path):
    """Download an NCBI assembly into out_dir (skipped if already there); return the paths from find_genome_files.

    If NCBI refuses the annotation files, the genome is downloaded alone.

    Used in: 01_genomes.ipynb
    """
    out_dir = Path(out_dir)
    if out_dir.exists() and list(out_dir.rglob("*_genomic.fna")):
        print(f"{accession}: already downloaded")
        return find_genome_files(out_dir)

    out_dir.mkdir(parents=True, exist_ok=True)
    zip_path = out_dir / f"{accession}.zip"
    command = [
        "datasets",
        "download",
        "genome",
        "accession",
        accession,
        "--filename",
        str(zip_path),
        "--no-progressbar",
    ]
    try:
        run_command(command + ["--include", include], log_path)
    except RuntimeError:
        print(f"{accession}: download with '{include}' failed, trying genome only")
        run_command(command + ["--include", "genome"], log_path)

    with zipfile.ZipFile(zip_path) as archive:
        archive.extractall(out_dir)
    zip_path.unlink()
    return find_genome_files(out_dir)


def relative_to_root(path):
    """Path as text relative to the project root (for the species table), or "" for None.

    Used in: 01_genomes.ipynb
    """
    if path is None:
        return ""
    path = Path(path)
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)
