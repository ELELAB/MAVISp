# Test data for the MAVISp Python package

This directory collects a small dataset to test the MAVISp Python package,
including the TP53 protein for both ensemble and simple mode.

In order to run the example, please follow the instructions in the README.md
file in the main folder of this repository

The CLI and web examples include three interactomes:

- **DDX10** retains two rows for accession `Q5JQF8` and reports a warning.
- **TP53** uses synthetic scores to exercise populated and blank source scores.
- **TP53-2** uses `P04637_aggregated.csv` to demonstrate base-entry data for an
  isoform. Its input also contains an unnamed structural partner that the
  exporter skips with a warning.

DDX10 and TP53-2 have small simple-mode mutation lists for the example.

## Test the interactome locally

The bundled web test database contains interactomes for DDX10, TP53, and
TP53-2. Follow
[Running the app locally - test dataset](../README.md#running-the-app-locally---test-dataset)
and select a protein on the **Interactome** page. TP53-2 demonstrates the note
shown when the table describes the base UniProt entry.

To also test the CLI export, run these commands from the repository root after
installing this checkout in your active Python environment. Use a fresh output directory.

```bash
mavisp -d test_data/mavisp_python_package -p DDX10,TP53,TP53-2 -o interactome_test
export MAVISP_DATABASE_PATH="$PWD"
export MAVISP_DATABASE_NAME=interactome_test
python -m streamlit run Welcome.py
```

### Expected validation behavior

Use one PPI2PDB CSV per protein folder. For TP53-2, either
`P04637_aggregated.csv` or `P04637-2_aggregated.csv` is accepted. The CSV
must describe one target matching the selected system or its base UniProt
entry. The web selector uses the accession in the mode metadata.

Repeated interactor accessions are retained with a warning. A row with PDB
structures and no interactor name is skipped with a warning. If all rows
are skipped, the protein is absent from the exported Interactome page.
A blank interactor name without a PDB structure is a validation error.
