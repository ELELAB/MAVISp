"""Browse protein-level interaction evidence and structure annotations."""

from io import BytesIO

import pandas as pd
import streamlit as st
import yaml

from streamlit_utils import (
    INTERACTOME_COLUMN_LABELS,
    add_affiliation_logo,
    add_mavisp_logo,
    get_database_filesystem,
)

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
requested_protein = st.session_state.pop("requested_interactome_protein", None)
if requested_protein in accessions.index:
    st.session_state["interactome_protein"] = requested_protein

protein = st.selectbox(
    "Select a protein",
    accessions.index,
    format_func=lambda name: f"{name} ({accessions[name]})",
    index=None,
    key="interactome_protein",
)
if protein is None:
    st.stop()

folder = f"interactome/{protein}"
with database_fs.open(f"{folder}/interactions.csv") as handle:
    csv_data = handle.read()
interactions = pd.read_csv(BytesIO(csv_data), keep_default_na=False, na_values={
    "Mentha_score": [""], "String_score": [""],
})

target_accession = interactions["Target_Uniprot_AC"].iloc[0]
if target_accession != accessions[protein]:
    st.info(
        f"This table describes the base UniProt entry {target_accession}. "
        f"The interaction evidence has not been assigned specifically to {protein} ({accessions[protein]})."
    )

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

st.dataframe(interactions.rename(columns=INTERACTOME_COLUMN_LABELS), hide_index=True)
st.download_button(
    "Download interactions CSV",
    data=csv_data,
    file_name=f"{protein}-interactions.csv",
    mime="text/csv",
)
