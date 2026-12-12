"""Read protein-level interactome annotations for the database export."""

import re

import pandas as pd
import yaml

COLUMNS = [
    "Target_Uniprot_AC", "Target_protein", "Interactor_UniProt_AC", "Interactor",
    "Mentha_score", "String_score", "PPI_Structure", "PDBminer_complexes_structure",
    "PDBminer_structure",
]


# UniProtKB accessions and optional isoform identifiers.
UNIPROT_ACCESSION = r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[1-9][0-9]*)?"


def read_interactions(path, protein, accession, base_accession):
    """Read and validate one protein's interaction table."""
    empty_error = "no interactions found. Omit the interactome/interactions folder if there are no interactions."
    try:
        table = pd.read_csv(path, dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError as exc:
        raise ValueError(empty_error) from exc
    if table.empty:
        raise ValueError(empty_error)
    if set(table.columns) != set(COLUMNS):
        raise ValueError(f"expected columns {', '.join(COLUMNS)}")
    table = table[COLUMNS]
    target = table[["Target_protein", "Target_Uniprot_AC"]].drop_duplicates()
    allowed_targets = {(protein, accession)}
    if base_accession != accession:
        base_protein = re.sub(r"-[1-9][0-9]*$", "", protein)
        allowed_targets.update({(base_protein, base_accession), (protein, base_accession)})
    if len(target) != 1 or tuple(target.iloc[0]) not in allowed_targets:
        raise ValueError(f"CSV must describe one target matching {protein} ({accession})"
                         + (f" or its base UniProt entry ({base_accession})"
                            if base_accession != accession else ""))
    warnings = []
    unnamed = table["Interactor"].str.strip().eq("")
    has_structure = pd.concat(
        [table[column].str.strip().ne("") for column in COLUMNS[-3:]], axis=1
    ).any(axis=1)
    skipped = unnamed & has_structure
    if skipped.any():
        warnings.append(
            f"Skipped {int(skipped.sum())} interaction row(s) with PDB structures and no "
            "interactor name. These can include non-human partners."
        )
        table = table.loc[~skipped].copy()
    for column in ("Interactor_UniProt_AC", "Interactor"):
        if table[column].str.strip().eq("").any():
            raise ValueError(f"{column} cannot be blank")
    for column in ("Target_Uniprot_AC", "Interactor_UniProt_AC"):
        invalid = ~table[column].str.fullmatch(UNIPROT_ACCESSION)
        if invalid.any():
            accession = table.loc[invalid, column].iloc[0]
            raise ValueError(f"{column} contains an invalid UniProt accession: {accession!r}")
    interactor_accessions = table["Interactor_UniProt_AC"]
    repeated = sorted(interactor_accessions[interactor_accessions.duplicated()].unique())
    if repeated:
        warnings.append(
            f"Repeated interactor UniProt accessions retained: {', '.join(repeated)}. "
            "Review whether the rows represent distinct interactions or duplicate records."
        )
    for column in ("Mentha_score", "String_score"):
        values = table[column].str.strip()
        scores = pd.to_numeric(values.where(values.ne("")), errors="coerce")
        if (values.ne("") & ~scores.between(0, 1)).any():
            raise ValueError(f"{column} must be blank or a numeric score between 0 and 1")
        table[column] = scores
    return table, warnings


def read_source_metadata(path):
    """Read the optional Mentha and STRING provenance mapping."""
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
    """Return valid tables, errors, and warnings for the selected entries."""
    accessions = {}
    # Use validated mode metadata from the dataset tables as the source of the target accession.
    for mode, table in dataset_tables.items():
        for protein, accession in zip(table.get("system", []), table.get("uniprot_ac", [])):
            if isinstance(accession, str) and accession.strip():
                accessions.setdefault(protein, {})[mode] = accession.strip()

    results = {}
    errors = dict.fromkeys(accessions)
    warnings = {}
    for protein, mode_accessions in accessions.items():
        folder = data_dir / protein / "interactome" / "interactions"
        if not folder.exists():
            continue
        path = folder
        try:
            expected = set(mode_accessions.values())
            if len(expected) != 1:
                details = ", ".join(f"{mode}: {accession}" for mode, accession in mode_accessions.items())
                raise ValueError(f"selected modes disagree on the target UniProt accession ({details})")
            accession, = expected
            base_accession = re.sub(r"-[1-9][0-9]*$", "", accession)
            filenames = sorted({f"{accession}_aggregated.csv", f"{base_accession}_aggregated.csv"})
            candidates = sorted(file.name for file in folder.glob("*_aggregated.csv")
                                if not file.name.startswith("."))
            if len(candidates) != 1 or candidates[0] not in filenames:
                found = ", ".join(candidates) or "none"
                raise ValueError(f"expected one of {' or '.join(filenames)}; found aggregated CSVs: {found}")
            path = folder / candidates[0]
            interactions, messages = read_interactions(path, protein, accession, base_accession)
            if messages:
                warnings[protein] = [f"{path.relative_to(data_dir)}: {message}" for message in messages]
            path = folder / "metadata.yaml"
            metadata = read_source_metadata(path) if path.exists() else None
            if not interactions.empty:
                results[protein] = accession, interactions, metadata
        except (OSError, ValueError, yaml.YAMLError) as exc:
            detail = exc.strerror if isinstance(exc, OSError) else str(exc)
            errors[protein] = f"{path.relative_to(data_dir)}: {detail}"
    return results, errors, warnings


def write_interactomes(out_path, interactomes):
    """Write a browsable protein index and each validated resource."""
    root = out_path / "interactome"
    root.mkdir(exist_ok=True)
    records = []
    for protein, (accession, interactions, metadata) in sorted(interactomes.items()):
        records.append((protein, accession))
        folder = root / protein
        folder.mkdir(exist_ok=True)
        interactions.to_csv(folder / "interactions.csv", index=False)
        metadata_path = folder / "metadata.yaml"
        if metadata is not None:
            with metadata_path.open("w") as handle:
                yaml.safe_dump(metadata, handle, sort_keys=False)
        else:
            metadata_path.unlink(missing_ok=True)
    pd.DataFrame(records, columns=["Protein", "UniProt accession"]).to_csv(
        root / "index.csv", index=False,
    )
