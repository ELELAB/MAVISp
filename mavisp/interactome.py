"""Read protein-level interactome annotations for the database export."""

import pandas as pd
import yaml

COLUMNS = [
    "Target_Uniprot_AC", "Target_protein", "Interactor_UniProt_AC", "Interactor",
    "Mentha_score", "String_score", "PPI_Structure", "PDBminer_complexes_structure",
    "PDBminer_structure",
]


def read_interactions(path, protein, accessions):
    empty_error = "no interactions found. Omit the interactions module folder if there are no interactions."
    try:
        table = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError as exc:
        raise ValueError(empty_error) from exc
    if table.empty:
        raise ValueError(empty_error)
    if set(table.columns) != set(COLUMNS):
        raise ValueError(f"expected columns {', '.join(COLUMNS)}")
    table = table[COLUMNS]
    if not table["Target_protein"].eq(protein).all() or not table["Target_Uniprot_AC"].isin(accessions).all():
        raise ValueError(f"target must match {protein} and its UniProt accession")
    for column in ("Interactor_UniProt_AC", "Interactor"):
        if table[column].str.strip().eq("").any():
            raise ValueError(f"{column} cannot be blank")
    if table["Interactor_UniProt_AC"].duplicated().any():
        raise ValueError("duplicate interactor UniProt accessions")
    for column in ("Mentha_score", "String_score"):
        values = table[column].str.strip()
        scores = pd.to_numeric(values.where(values.ne("")), errors="coerce")
        if (values.ne("") & ~scores.between(0, 1)).any():
            raise ValueError(f"{column} must be blank or a numeric score between 0 and 1")
        table[column] = scores
    return table


def read_source_metadata(path):
    with path.open() as handle:
        metadata = yaml.safe_load(handle)
    if not isinstance(metadata, dict) or not isinstance(metadata.get("sources"), dict):
        raise ValueError("expected a sources mapping")
    for name in ("mentha", "string"):
        if name not in metadata["sources"]:
            continue
        source = metadata["sources"][name]
        if not isinstance(source, dict):
            raise ValueError(f"sources.{name} must be a mapping")
        for field in ("version", "snapshot_date"):
            if field in source and (not isinstance(source[field], str) or not source[field].strip()):
                raise ValueError(f"sources.{name}.{field} must be a non-empty quoted string")
    return metadata


def load_interactomes(data_dir, dataset_tables):
    """Load optional tables for selected proteins before database files are written."""
    accessions = {}
    for table in dataset_tables.values():
        for protein, accession in zip(table.get("system", []), table.get("uniprot_ac", [])):
            accessions.setdefault(protein, set()).add(accession)

    results, errors = {}, []
    for protein, expected in accessions.items():
        folder = data_dir / protein / "interactome" / "interactions"
        if not folder.exists():
            continue
        path = folder / "interactions.csv"
        try:
            if len(expected) != 1:
                raise ValueError("selected modes disagree on the target UniProt accession")
            interactions = read_interactions(path, protein, expected)
            path = folder / "metadata.yaml"
            metadata = read_source_metadata(path) if path.exists() else None
            results[protein] = interactions, metadata
        except (OSError, ValueError, yaml.YAMLError) as exc:
            detail = exc.strerror if isinstance(exc, OSError) else str(exc)
            errors.append(f"{path.relative_to(data_dir)}: {detail}")
    return results, errors
