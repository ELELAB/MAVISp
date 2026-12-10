"""Browse protein-level interaction evidence and structure annotations."""

import pandas as pd
import streamlit as st
import yaml

from streamlit_utils import add_affiliation_logo, add_mavisp_logo, get_database_filesystem

st.set_page_config(layout="wide", page_title="MAVISp - Interactome")
add_mavisp_logo("static/logo_small.png", image_width="50%")
add_affiliation_logo()

st.title("Interactome")
database_fs = get_database_filesystem()
index_path = "interactome/index.csv"
if not database_fs.exists(index_path):
    st.info("No interactome entries are available in this database.")
    st.stop()

with database_fs.open(index_path) as handle:
    proteins = pd.read_csv(handle, dtype=str, keep_default_na=False)
if proteins.empty:
    st.info("No interactome entries are available in this database.")
    st.stop()

accessions = proteins.set_index("Protein")["UniProt accession"]
protein = st.selectbox(
    "Select a protein",
    accessions.index,
    format_func=lambda name: f"{name} ({accessions[name]})",
    index=None,
)
if protein is None:
    st.stop()

folder = f"interactome/{protein}"
with database_fs.open(f"{folder}/interactions.csv") as handle:
    interactions = pd.read_csv(handle, keep_default_na=False, na_values={
        "Mentha_score": [""], "String_score": [""],
    })

sources = {}
metadata_path = f"{folder}/metadata.yaml"
if database_fs.exists(metadata_path):
    with database_fs.open(metadata_path) as handle:
        sources = (yaml.safe_load(handle) or {}).get("sources", {})

for key, label in (("mentha", "Mentha"), ("string", "STRING")):
    source = sources.get(key, {})
    details = [
        f"{field.replace('_', ' ')} {source[field]}"
        for field in ("version", "snapshot_date")
        if field in source
    ]
    st.text(f"{label}: {', '.join(details) if details else 'Version not recorded'}")

st.dataframe(interactions.rename(columns={
    "Target_Uniprot_AC": "Target UniProt accession",
    "Target_protein": "Target protein",
    "Interactor_UniProt_AC": "Interactor UniProt accession",
    "Mentha_score": "Mentha score",
    "String_score": "STRING score",
    "PPI_Structure": "Interaction structures",
    "PDBminer_complexes_structure": "PDBminer complex structures",
    "PDBminer_structure": "PDBminer structures",
}), hide_index=True)
