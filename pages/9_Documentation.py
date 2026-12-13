# MAVISp - Streamlit application
# Copyright (C) 2023 Matteo Tiberti, Danish Cancer Society
#               2023 Elena Papaleo, Danish Cancer Society
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

import streamlit as st
import pandas as pd
from streamlit_utils import INTERACTOME_COLUMN_LABELS, add_mavisp_logo, add_affiliation_logo
st.set_page_config(layout="wide",
    page_title="Documentation",
    page_icon="📖")

add_mavisp_logo("static/logo_small.png", image_width='50%')

add_affiliation_logo()

st.title('Documentation')

st.write("""This page contains an introduction to the MAVISp framework and a guide on the
available data and on its interpretation. If you're looking on a guide on how to
use the MAVISp website, please look into the Help section on the left.""")

st.subheader("Introduction to MAVISp")

st.write("""A complete description of the MAVISp framework is available in the
MAVISp manuscript (see Acknowledgements section).

This documentation assumes the reader to be familiar with the main concepts exposed
in the paper, which contains in-depth information on how the framework is structured.

Briefly, MAVISp is a framework designed for the prediction on the effect of mutations
on proteins, using mostly structure-based methods. It has a modular structure, with each
module predicting a different possible consequence of a mutation. For instance, the Stability
module predicts the effect of mutations on protein stability; the Long Range module predicts
long range effects of mutations and so on. Alternatively, modules can annotate features
of the structural model in use or of the protein unders study. Modules use custom or already available
methodologies - see the acknowledgements section or the MAVISp paper to know more.

It should be noted that MAVISp also includes modules that perform preparatory steps
to perform analyses for other modules, for instance identifying and obtaining
protein structures. We will not refer to them in this documentation as they are
typically not user-facing.
         
As detailed in the paper, MAVISp includes data for two separate modes, which effectively
work as independent databases: simple and ensemble mode. MAVISp modules are defined on a
per-mode base, meaning that the definition of each module might be different for in the
two modes.""")

st.subheader("Structure of a MAVISp mode table")

st.write("""The MAVISp mode tables are summary table which include all the proteins that have been
curated for certain release of MAVISp and a given mode. The table for simple mode includes the following columns:""")

data = [
    {
        'Column': 'Protein',
        'Description': 'HUGO Symbol of the corresponding gene. Occasionally, these might be modified to express that the protein has been studied in a particular state',
        'Possible values': 'Free text'
    },
    {
        'Column': 'Uniprot AC',
        'Description': 'UniProt Accession Code of the protein',
        'Possible values': 'UniProt AC, e.g., "P04637"'
    },
    {
        'Column': 'RefSeq ID',
        'Description': 'NCBI RefSeq identifier for the protein sequence, without version number',
        'Possible values': 'Refseq identifiers, e.g., "NP_000537"'
    },
    {
        'Column': 'Review status',
        'Description': 'Review status of the entry. See https://elelab.gitbook.io/mavisp/documentation/mavisp-review-status for more information',
        'Possible values': '0 to 4'
    },
    {
        'Column': 'Curators',
        'Description': 'Name(s) or identifier(s) of the curators responsible for the data',
        'Possible values': 'Free text or list of names and their affiliations'
    },
    {
        'Column': 'GitBook report',
        'Description': 'Link to a GitBook page with detailed report on the protein',
        'Possible values': 'URL link'
    },
    {
        'Column': 'FoldX version for STABILITY module',
        'Description': 'Version of FoldX used to perform FoldX runs for the STABILITY module',
        'Possible values': 'foldx5 or foldx5.1'
    },
    {
        'Column': 'FoldX version for LOCAL_INTERACTIONS module',
        'Description': 'Version of FoldX used to perform FoldX runs for the LOCAL_INTERACTIONS module',
        'Possible values': 'foldx5 or foldx5.1'
    },
    {
        'Column': 'Distance cut-off used for AlloSigMA 2',
        'Description': 'Distance threshold used in AlloSigMA 2 for filtering out mutation and response sites that are too close by',
        'Possible values': 'number, in Å'
    },
    {
        'Column': 'Contact calculation mode for AlloSigMA 2 filtering',
        'Description': 'Mode used to identify contacts between mutation and response sites',
        'Possible values': 'either "CA-CA" (Distance between Cαs) or "atomic_contacts" (minimum distance between residues)'
    },
    {
        'Column': 'Structure source',
        'Description': 'Source of the structural model (experimental or computational).',
        'Possible values': 'can be one of AFDB (AlphaFold Protein Structure Database), '
        'AF3 (AlphaFold3 webserver), AF2 (AlphaFold2 standalone), PDB (Protein Data Bank), '
        'Mod (Model refined or built using homology modelling)'
    },
    {
        'Column': 'Description of structure source',
        'Description': 'Description of the previous column',
        'Possible values': 'Free text'
    },
    {
        'Column': 'Linker design included',
        'Description': 'Indicates whether a long loop has been replaced by homology modelling in the structure',
        'Possible values': 'True or False'
    },
    {
        'Column': 'PDB ID',
        'Description': 'PDB identifier of the structure used (when applicable)',
        'Possible values': 'e.g., "1TUP"'
    },
    {
        'Column': 'Cofactors in starting structure',
        'Description': 'List of cofactors found in starting structure',
        'Possible values': 'cofactor names, e.g. Zn2+'
    }
]

st.dataframe(pd.DataFrame(data))

st.write("""The table for ensemble mode includes the following columns:""")

data = [
    {
        'Column': 'Protein',
        'Description': 'HUGO Symbol of the corresponding gene. Occasionally, these might be modified to express that the protein has been studied in a particular state',
        'Possible values': 'Free text'
    },
    {
        'Column': 'Uniprot AC',
        'Description': 'UniProt Accession Code of the protein',
        'Possible values': 'UniProt AC, e.g., "P04637"'
    },
    {
        'Column': 'RefSeq ID',
        'Description': 'NCBI RefSeq identifier for the protein sequence, without version number',
        'Possible values': 'Refseq identifiers, e.g., "NP_000537"'
    },
    {
        'Column': 'FoldX version for STABILITY module',
        'Description': 'Version of FoldX used to perform FoldX runs for the STABILITY module',
        'Possible values': 'foldx5 or foldx5.1'
    },
    {
        'Column': 'FoldX version for LOCAL_INTERACTIONS module',
        'Description': 'Version of FoldX used to perform FoldX runs for the LOCAL_INTERACTIONS module',
        'Possible values': 'foldx5 or foldx5.1'
    },
    {
        'Column': 'Ensemble sources',
        'Description': 'The type of data source for the ensembles, one per ensemble',
        'Possible values': 'Free text; e.g., "md"'
    },
    {
        'Column': 'Ensemble sizes (FoldX)',
        'Description': 'Number of models used for MutateX in the stability module, one per ensemble',
        'Possible values': 'Integer number, e.g., 25'
    },
    {
        'Column': 'Ensemble sizes (Rosetta)',
        'Description': 'Number of models used for RosettaDDGPrediction in the stability module, one per ensemble',
        'Possible values': 'Integer number, e.g., 3'
    },
    {
        'Column': 'Repository for ensemble data',
        'Description': 'Link to the repository containing the ensemble data',
        'Possible values': 'URL link'
    },
    {
        'Column': 'Sampling methods for functional dynamics',
        'Description': 'Computational methods or algorithms used to perform the sampling used in the functional dynamics module',
        'Possible values': 'Free text, e.g. "md"'
    },
    {
        'Column': 'Regions of interest for functional dynamics',
        'Description': 'Regions or interfaces within the protein system analyzed for functional dynamics',
        'Possible values': 'Free text, e.g., "interface A-B", "DNA-binding domain", "allosteric loop"'
    },
    {
        'Column': 'Simulation length (ns)',
        'Description': 'Length of molecular dynamics simulation or sampling, in nanoseconds, one per ensemble',
        'Possible values': 'Positive number, e.g., 100, 500'
    },
    {
        'Column': 'Simulation force field',
        'Description': 'Force field used in molecular dynamics simulations, one per ensemble',
        'Possible values': 'e.g., "CHARMM36m", "AMBER99SB", "OPLS-AA"'
    },
    {
        'Column': 'Review status',
        'Description': 'Review status of the entry. See https://elelab.gitbook.io/mavisp/documentation/mavisp-review-status for more information',
        'Possible values': '0 to 4'
    },
    {
        'Column': 'Curators',
        'Description': 'Name(s) or identifier(s) of the curators responsible for the data',
        'Possible values': 'Free text or list of names and their affiliations'
    },
    {
        'Column': 'GitBook report',
        'Description': 'Link to a GitBook page with detailed report on the protein',
        'Possible values': 'URL link'
    },
    {
        'Column': 'Structure source',
        'Description': 'Source of the structural model (experimental or computational)',
        'Possible values': 'can be one of AFDB (AlphaFold Protein Structure Database), AF3 (AlphaFold3 webserver), AF2 (AlphaFold2 standalone), PDB (Protein Data Bank), Mod (Model refined or built using homology modelling)'
    },
    {
        'Column': 'Description of structure source',
        'Description': 'Description of the previous column',
        'Possible values': 'Free text'
    },
    {
        'Column': 'Linker design included',
        'Description': 'Indicates whether a long loop has been replaced by homology modelling in the structure',
        'Possible values': 'True or False'
    },
    {
        'Column': 'PDB ID',
        'Description': 'PDB identifier of the structure used (when applicable)',
        'Possible values': 'e.g., "1TUP"'
    },
    {
        'Column': 'Cofactors in starting structures',
        'Description': 'List of cofactors found in starting structures of each ensemble, and therefore '
                        'in the ensemble structures. These are described as [ensemble name]:[list of cofactors],'
                        'for each ensemble.',
        'Possible values': 'ensemble name and associated cofactor names,, e.g. md: Zn2+'
    }
]

st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.subheader("Structure of a typical MAVISp dataset")

st.write("""The dataset for a protein is organized as a table, where each row is a protein mutation, and each
column contains data that has been generated for that specific mutation or for the wild-type
residue in that position, depending on the context. The dataset also contains classification
columns that summarize the final classification outcome for a specific module. Most columns
are defined by the modules that are available for any given entry (see below), while some of them
are shared by every entry.""")

st.write("Energy values (kcal/mol) are exported with up to 5 decimal places. "
         "Classifications are computed before this export rounding.")

st.write("The dataset excludes substitutions of the initiating methionine (Met1) "
         "because variants at the start codon can alter translation initiation. "
         "[See issue #533](https://github.com/ELELAB/MAVISp/issues/533).")

data = [
    {
        'Column': 'Mutation',
        'Description': 'Protein-level amino acid substitution for this row, expressed as [reference residue type][residue number][mutant residue type]. '
        'The numbering refers to the numbering of the protein sequence corresponding to the RefSeq identifier for this entry.',
        'Possible values': 'Strings in the aforamentioned format'
    },
    {
        'Column': 'HGVSp',
        'Description': 'Protein-level amino acid substitution for this row, expressed in the HGVSp format',
        'Possible values': 'Strings in the HGVSp format'
    },
    {
        'Column': 'HGVSg',
        'Description': 'Genome-level substitution(s) corresponding to the protein mutation. This is typically available'
        'for a selected subset of mutations that were available from our data sources',
        'Possible values': 'Strings in the HGVSg format'
    },
    {
        'Column': 'References',
        'Description': "Reference to publication in which this mutation was investigated by us. If the mutation has not"
        "been subject to an in-depth investigation and it's just part of the MAVISp database, only a reference to the main"
        "MAVISp paper will be present. This column doesn't include references to datasets that were used as a data source"
        "for MAVISp; for those, please check the metadata of specific genes and modules in the Datasets and metadata page.",
        'Possible values': "Strings in the HGVSg format"
    }
]

st.dataframe(pd.DataFrame(data))

st.write("""Furthermore, as previously introduced, MAVISp operates on either a single protein structure (simple mode) or an
ensemble of structures (ensemble mode). In ensemble mode, we occasionally include more than
one ensemble (for instance, from molecular dynamics simulations or NMR experiments) in the
dataset; for this reason, some of the columns will have a `[tag]` that defines which ensemble
the column refers to. For instance, the `Stability classification, (Rosetta, FoldX) [md]` column
refers to a MD ensemble. If this is the case, some columns might be repeated, once
per supported ensemble.

Finally, it should be noted that not all data will be available for all the rows. This can depend
on the trimming we perform on the structural models we have available (e.g. because the stability
module would not be reliable if ran on disordered regions) or other factors.

We will now follow with a short description of each module, what data it delivers
to the final MAVISp dataset and how to interpret their results.""")

st.subheader("SAS")

st.write("""The SAS (Solvent-Accessible Surface) module is designed to annotate
each residue (and therefore each mutation) with a solvent-accessible surface
area value calculated on the protein structure. This corresponds to the
relative side-chain solvent-accessible surface area in the wild-type protein
structure for simple mode, and the average over the ensemble of the same value
over the ensemble for ensemble mode. The SAS is calculated using the
NACCESS program and expressed in percentage.

Since the value is calculated by normalizing the absolute SAS by the SAS of the
residue in a Ala-X-Ala tripeptide, the SAS value might in some cases exceed 100%.
The SAS value is written in the \"Relative Side Chain Solvent Accessibility
in wild-type\" column.

It should be noted that the very same SAS values are used in other modules as
well - see below for more details""")

st.subheader("Stability")

st.write("""The Stability module predicts changes of folding free energy upon mutation, i.e. how the stability
of the protein changes respect to the reference protein sequence (the wild-type). In this module,
we use both FoldX and Rosetta or RaSP to calculate changes of free energy of folding associated
with the mutation and build a consensus from their results. Additionally, Foldetta, a mean of
FoldX and Rosetta changes of folding free energy, as well as a mean of FoldX and RaSP changes 
of folding free energy, are calculated and used for stability classification. 
For Foldetta, see Gerasimavicius, L., Livesey, B. J., & Marsh, J. A. (2023).
Correspondence between functional scores from deep mutational scans and predicted effects
on protein stability. Protein science, 32(7), e4688. https://doi.org/10.1002/pro.4688,
Further, ThermoMPNN was used to predict changes of folding free energy in simple and ensemble mode
including a stability classification according to a ThermoMPNN-specific classification scheme (see below). 
For ThermoMPNN, see H. Dieckhaus,M. Brocidiacono,N.Z. Randolph, & B. Kuhlman,  
Transfer learning to leverage larger datasets for improved prediction of protein stability changes, 
Proc. Natl. Acad. Sci. U.S.A. 121 (6) e2314853121, https://doi.org/10.1073/pnas.2314853121 (2024).

We are still in the process of benchmarking Foldetta, its support should be considered
provisional at time being. A publication including benchmarking of the Foldetta method
is under preparation.

Notice that, while the MAVISp tables always include "FoldX5" in the header for stability
for FoldX calculations, these might actually have been performed used either FoldX 5
or FoldX 5.1. We currently include runs performed with either and annotate them under the
same header in the MAVISp tables. What version has actually been used for each entry is
specified in the main protein lists under the "FoldX version for STABILITY module" column.
For a comparison between results obtained using FoldX 5 and 5.1 in the MAVISp dataset please see
[our preprint](https://www.biorxiv.org/content/10.64898/2026.03.31.715598v1) on the matter.


For stability predictions in the ensemble mode, additional columns may be reported describing the 
proportion of conformations in which a mutation is predicted to be damaging. 
This is currently supported for RaSP and FoldX.

In the simple-mode column names below, `<structure source>` is replaced by the source
used for the calculation, such as AFDB, AF2, AF3, PDB, Mod, or AlphaFill.

A MAVISp dataset will typically have one or more columns named:""")

data = [ ("Stability (FoldX5, <structure source>, kcal/mol)",
          "change of folding free energy upon mutation calculated using FoldX",
          "value (kcal/mol)"),
         ("Stability (Rosetta Cartddg2020, <structure source>, kcal/mol)",
         "change of folding free energy upon mutation calculated using Rosetta",
         "value (kcal/mol)"),
         ("Stability (RaSP, <structure source>, kcal/mol)",
         "change of folding free energy upon mutation calculated using RaSP",
         "value (kcal/mol)"),
         ("Stability (Foldetta from FoldX and Rosetta, <structure source>, kcal/mol)",
         "mean of change of folding free energies calculated by FoldX and Rosetta",
         "value (kcal/mol)"),
         ("Stability (Foldetta from FoldX and RaSP, <structure source>, kcal/mol)",
         "mean of change of folding free energies calculated by FoldX and RaSP",
         "value (kcal/mol)"),
         ("Stability (ThermoMPNN, <structure source>, kcal/mol)",
         "change of folding free energy upon mutation calculated using ThermoMPNN",
         "value (kcal/mol)"),
         ("Stability classification, <structure source>, (Rosetta, FoldX)",
         "Consensus classification using Rosetta and FoldX data",
         "see below"),
         ("Stability classification, <structure source>, (RaSP, FoldX)",
         "Consensus classification using RaSP and FoldX data",
         "see below"),
         ("Stability classification, <structure source>, (Foldetta from FoldX and Rosetta)",
         "Stability classification using the mean of FoldX and Rosetta",
         "see below"),
         ("Stability classification, <structure source>, (Foldetta from FoldX and RaSP)",
         "Stability classification using the mean of FoldX and RaSP",
         "see below"), 
         ("Stability classification, <structure source>, (ThermoMPNN)",
         "Stability classification using ThermoMPNN",
         "see below"),
         ("FoldX5 proportion of damaging conformations",
         "Proportion of conformations predicted to be damaging by FoldX across the ensemble",
         "values (0–1)"),
         ("RaSP proportion of damaging conformations",
         "Proportion of conformations predicted to be damaging by RaSP across the ensemble",
         "values (0–1)")]


st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""The row name includes the method with which the calculation has been performed, the
source of the structural model used for it and the unit the free energy changes are expressed in.

The `Stability` columns contain free energy changes values in kcal/mol associated to the
specific mutations, with positive values indicating that the mutation destabilizies the protein
structure and negative values indicating that the mutation makes the protein more stable.
The final classification is derived from these values. 

We support different types of classification, depending on the involved predictors:

**Consensus between Rosetta or RaSP and FoldX**

For this classification, the classification column is always generated by considering two methods at the time,
either FoldX and Rosetta, or FoldX and RaSP. This means that the classification will only be available if
the respective datasets are also available.

The classification procedure works as follows. First, Rosetta/RaSP and FoldX are considered
independently, and an implicit classification, unavailable to the final user, is performed
for each, according to the following table:""")

data = [ ( 'DDG >= 3',                       'Destabilizing'),
         ( 'DDG <= -3',                      'Stabilizing'),
         ( '-2 < DDG < 2',                   'Neutral'),
         ( '-3 < DDG <= -2 or 2 <= DDG < 3', 'Uncertain') ]
st.dataframe(pd.DataFrame(data, columns=['Change in free energy (DDG), kcal/mol', 'Preliminary classification']))

st.write("""Each mutation is therefore classified for both methods. If the methods agree (i.e. if they
classify the mutation in the same way), their consensus is the final classification for the mutation; if they do
not agree, the final classificaiton will be Uncertain. 

**Foldetta**

For Foldetta and the mean of FoldX and RaSP, no consensus method is used, the mean change of folding free energy
is classified according to the table in the previous section.

**ThermoMPNN**

For ThermoMPPN, classification is performed as follows:""")

data = [ ( 'DDG >= 2',                       'Destabilizing'),
         ( 'DDG <= -2',                      'Stabilizing'),
         ( '-1 < DDG < 1',                   'Neutral'),
         ( '-2 < DDG <= -1 or 1 <= DDG < 1', 'Uncertain') ]
st.dataframe(pd.DataFrame(data, columns=['Change in free energy (DDG), kcal/mol', 'Classification']))

st.write("""The final classification values for any method are therefore the following:""")

data = [ ( 'Destabilizing', 'The mutation is destabilizing for the protein structure'),
         ( 'Stabilizing'  , 'The mutation is stabilizing for the protein structure'),
         ( 'Neutral'      , 'The mutation has no significant effect on stability'),
         ( 'Uncertain'    , 'The mutation has a borderline effect on stability, or the two methods are not in agreement'),
         ( 'N.A'          , 'No data available to perform the classification') ]
st.dataframe(pd.DataFrame(data, columns=['Value', 'Meaning']))

st.write("""In addition, for RaSP and FoldX5 stability calculations performed in the ensemble mode, we support the calculation of proportion of """)

st.subheader("Interactome")

st.write("""The Interactome page shows protein-level interaction tables shared by simple and ensemble mode,
with one row per interaction partner. It combines evidence from Mentha and STRING with structural
annotations from PDBminer. The page shows the source version or snapshot date when recorded.""")

data = [
    ("Target_Uniprot_AC", "UniProt accession of the selected protein."),
    ("Target_protein", "Name or gene symbol of the selected protein."),
    ("Interactor_UniProt_AC", "UniProt accession of the interaction partner."),
    ("Interactor", "Name or gene symbol of the interaction partner."),
    ("Mentha_score", "Mentha interaction score from 0 to 1. Empty if not reported."),
    ("String_score", "STRING interaction score from 0 to 1. Empty if not reported."),
    ("PPI_Structure", "Structure identifiers or model references associated with the interaction, when available."),
    ("PDBminer_complexes_structure", "PDB identifiers from the PDBminer complex analysis, when available."),
    ("PDBminer_structure", "PDB identifiers for protein complexes listed by PDBminer, when available."),
]
st.dataframe(pd.DataFrame(
    [(INTERACTOME_COLUMN_LABELS[field], field, description) for field, description in data],
    columns=["Displayed column", "CSV header", "Description"],
), hide_index=True)

st.subheader("Local interactions")

st.write("""This module calculates the change of free energy of binding upon mutation
between our protein of interest and one target protein (heterodimer) or the same protein (homodimer),
starting from a protein complex structure. These are calculated either using FoldX and Rosetta;
a consensus approach is used to build up a final classification. Currently, results
for the Local interactions module are only available for a small fraction of the
dataset.

The module generates multiple columns, and several of them might be present
depending on the system and on other factors. Typical columns look like:""")

data = [ ("Local Int. (Binding with MAP1LC3B_AFmulti, heterodimer, FoldX5, kcal/mol)",
          "change of binding free energy upon mutation calculated using FoldX, average",
          "value (kcal/mol)"),
("Local Int. (Binding with MAP1LC3B_AFmulti, heterodimer, FoldX5, kcal/mol, st. dev.)",
          "change of binding free energy upon mutation calculated using FoldX, standard deviation",
          "value (kcal/mol)"),
("Local Int. (Binding with MAP1LC3B_AFmulti, heterodimer, Rosetta Talaris 2014, kcal/mol)",
          "change of binding free energy upon mutation calculated using Rosetta, average",
          "value (kcal/mol)"),
("Local Int. (Binding with MAP1LC3B_AFmulti, heterodimer, Rosetta Talaris 2014, kcal/mol, st. dev.)",
          "change of binding free energy upon mutation calculated using Rosetta, standard deviation",
          "value (kcal/mol)"),
("Local Int. classification (MAP1LC3B_AFmulti)",
          "classification of changes in binding free energy",
          "see below")]
          
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""The column names will have information on the protein that forms a complex with our
protein of interest and on the origin of such complex structure, whether they are
in a hetero- or homodimer, the method used to perform the calculation and the unit in which
the changes in binding free energy are expressed. Positive value indicate a less strong
binding upon mutation, while negative values indicate a stronger binding.

Notice that, while the MAVISp tables always include "FoldX5" in the header for local interactions
for FoldX calculations, these might actually have been performed used either FoldX 5
or FoldX 5.1. We currently include runs performed with either and annotate them under the
same header in the MAVISp tables. What version has actually been used for each entry is
specified in the main protein lists under the "FoldX version for LOCAL_INTERACTIONS module" column.

Similarly as for the `Stability` module, MAVISp uses a consensus approach between FoldX
and Rosetta to calculate the final classification. Additionally, the module also consider
the relative solvent accessible surface area for the side chain of the wild-type residue
(see SAS module) in the considered structure or ensemble to classify cases for
which free energy information is not available.

Notice that both FoldX and Rosetta values can have averages and standard deviation values.
These have a different meaning in simple and ensemble mode:

  - in simple mode, when appropriate, the standard deviation is calculated among the DDG
  values obtained by single runs that were performed by the tool under consideration on 
  a single structure
  - in ensemble mode, the standard deviation is calculated between the average DDG values
  each calculated on a different conformation

As for the Stability module, first, Rosetta and FoldX are considered
independently, and a implicit classification is performed for each, according to the following
table:""")

data = [ ( 'average DDG > 1',        'Destabilizing'),
         ( 'average DDG < -1',       'Stabilizing'),
         ( '-1 <= average DDG <= 1', 'Neutral') ]
st.dataframe(pd.DataFrame(data, columns=['Change in free energy (DDG), kcal/mol', 'Preliminary classification']))

st.write("""Each mutation is therefore classified for both methods. If the methods agree (i.e. if they
classify the mutation in the same way), their consensus is the final classification for the mutation;
if they do not agree, the final classificaiton will be Uncertain.

If a mutation does not have an associated free energy value, the SAS is used to classify it:
if SAS > 25%, the mutation is classified as Uncertain, otherwise it is not classified.

Therefore, the final possible classification values are:""")

data = [ ( 'Destabilizing', 'The mutation destabilizes the binding between the two proteins'),
         ( 'Stabilizing'  , 'The mutation stabilizes the binding between the two proteins'),
         ( 'Neutral'      , 'The mutation has no significant effect on the binding between the two proteins'),
         ( 'Uncertain'    , 'the two methods are not in agreement, or free energy values are not available and SAS >= 25%'),
         ( 'N.A'          , 'free energy values are not available and SAS < 25%',) ]
st.dataframe(pd.DataFrame(data, columns=['Value', 'Meaning']))

st.write("""Notice that we typically calculate changes of free energy exclusively for
residues located at the binding interface, meaning that most residues will likely not feature an
associated free energy value. If such residues are solvent-exposed, they will still
be classified as Uncertain, even though they are not located on the
binding interface for the specific interactor of interest, according to the previously
outlined classification rules.""")

st.subheader("Local interactions with DNA")

st.write("""This module has similar purpose as `Local interactions`, just considering
interactions between our protein of interest and DNA. It uses FoldX only to calculate
the change of binding free energy upon mutation for our set of mutations of interest,
so the classification is performed using FoldX energy values only, together with
SAS as described for `Local interactions`.

Columns generated by the `Local interactions with DNA` module look like:""")

data = [ ("Local Int. With DNA (modeller_2KK0_1KQQ, heterodimer, FoldX5, kcal/mol)",
          "change of binding free energy upon mutation between protein and DNA",
          "value (kcal/mol)"),
         ("Local Int. classification With DNA",
          "classification of the mutation according to binding with DNA",
          "see below") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""they follow a similar structure as those for `Local interactions`.
The classification column che have the following values:""")

data = [ ( 'Destabilizing', 'The mutation destabilizes the binding between our protein and DNA'),
         ( 'Stabilizing'  , 'The mutation stabilizes the binding between our protein and DNA'),
         ( 'Neutral'      , 'The mutation has no significant effect on the binding between our protein and DNA'),
         ( 'Uncertain'    , 'free energy values are not available and SAS >= 25%'),
         ( 'N.A.'          , 'free energy values are not available and SAS < 25%',) ]
st.dataframe(pd.DataFrame(data, columns=['Value', 'Meaning']))

st.subheader("Cancermuts table")

st.write("""MAVISp includes data from a table which is the output of Cancermuts.
Cancermuts is our Python package for gathering and annotating known cancer-associated
mutations from cancer genomics and mutations database, as well as to annotate the
mutations with a wealth of information. A pipeline running cancermuts is part of our
standard data collection strategy. From the Cancermuts output, we collect the following
information:""")

data = [ ( 'HGVSg'                           , 'Genomic mutation(s) cause of the protein mutation'),
         ( 'gnomAD genome allele frequency'  , 'gnomAD allele frequency on genomes dataset'),
         ( 'gnomAD exome allele frequency'   , 'gnomAD allelel frequency on exome dataset'),
         ( 'REVEL score'                     , 'REVEL score(s) associated with the genomic mutation(s)'),
         ( 'Mutation sources'                , 'which database or dataset the mutations were gathered from',) ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description']))

st.subheader("Splicing")

st.write("""The `Splicing` module annotates MAVISp protein variants with splice-effect
predictions generated by SpliceAI Lookup and Pangolin. Predictor rows are matched to
MAVISp variants using both the protein mutation and the exact genomic HGVS annotation.

The module expects `spliceai_output.csv` and/or `pangolin_output.csv` in the `splicing`
module folder. It also requires a Cancermuts metatable containing the genomic annotations
associated with the protein variants. Predictor outputs should be restricted to the
RefSeq transcript corresponding to the curated protein isoform before being processed
by MAVISp.

When a protein mutation is associated with multiple genomic annotations, scores are
reported in the same order as the genomic annotations, using `NA` for annotations for
which no matching prediction is available.

The module reports the following columns:""")

data = [
    ("Pangolin Splice Loss Δ score",
     "Pangolin delta score for predicted splice loss",
     "value"),
    ("Pangolin Splice Gain Δ score",
     "Pangolin delta score for predicted splice gain",
     "value"),
    ("SpliceAI Acceptor Loss Δ score",
     "SpliceAI delta score for predicted acceptor loss",
     "value"),
    ("SpliceAI Acceptor Gain Δ score",
     "SpliceAI delta score for predicted acceptor gain",
     "value"),
    ("SpliceAI Donor Loss Δ score",
     "SpliceAI delta score for predicted donor loss",
     "value"),
    ("SpliceAI Donor Gain Δ score",
     "SpliceAI delta score for predicted donor gain",
     "value")
]

st.dataframe(pd.DataFrame(
    data,
    columns=["Column", "Description", "Possible values"]
))

st.subheader("PTMs")

st.subheader("Phosphorylation")

st.write("""The `Phosphorylation` module tries to predict the effect of mutations on
phosphorylatable residues. The module predicts the
effect of the mutation on three different aspects: regulation, function and stability,
as detailed in the MAVISp paper. The final columns produced by this module are:""")

data = [ ( "Phosphorylation",
           "whether this position was found to be phosphorylatable or not in the protein",
           "P for phosphorylatable residues, nothing otherwise"),
         ( "is site part of phospho-SLiM",
            "whether this residue is included in a short linear motif that is known to be phosphorylatable",
            "True if it is, False if it's not"),
         ( "Phosphorylation site residue SASA (%)",
           "SAS for wild-type, unmodified residue in the selected structure or structural ensemble",
           "value (%)"),
         ( "Change in stability with phosphorylation (FoldX5, kcal/mol)",
           "Change in folding free energy upon phosphorylation",
           "value (kcal/mol)"),
         ( "Change in binding with mutation (FoldX5, kcal/mol)",
           "Change in binding free energy upon mutation",
           "value (kcal/mol)"),
         ( "Change in binding with phosphorylation (FoldX5, kcal/mol)",
           "Change in binding free energy upon phosphorylation",
           "value (kcal/mol)"),
         ( "Phosphorylation effect in regulation",
           "Final classification of the effect of phosphorylation in terms of regulation",
           "see below"),
         ( "Phosphorylation effect in stability",
           "Final classification of the effect of phosphorylation in terms of stability",
           "see below"),
         ( "Phosphorylation effect in function",
           "Final classification of the effect of phosphorylation in terms of function",
           "see below") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""The phosphorylation regulation classification predicts on whether the mutation
will have consequences on the functional regulation of the protein.

The phosphorylation stability classification predicts whether the presence of the mutation is
likely to have an effect on stability, by removing the possibility of a residue
to be phosphorylated. This is important because phosphorylation itself can have
an effect on stability.

The phosphorylation function classification predicts whether the presence of the mutation is
likely to have consequences on function. In this context, we consider binding with
other protein as the function that we test.

The three types of classification are performed by using a custom logic for each.
The classifications themselves and a flowchart on how they are derived is available
in the supplementary material of the MAVISp paper.""")

st.subheader("""Long range""")

st.write("""This module predicts the capability of mutations to affect other residues
long range, through allosteric mechanisms. This module is based on the output of
the AlloSigMA 2 web server. The module processes the output of the web server to
understand whether the mutations are likely to have a long range effect.

Briefly, AlloSigMA 2 provides with an allosteric free energy value which is a measure
of how much a mutation at a certain position is likely to have a long-range effect on
any other residue of the protein (allosteric signaling map). AlloSigMA 2 considers two
possible classes of mutations: smaller to larger residues (UP mutations) or larger to
smaller residue (DOWN mutations). In MAVISp, we use residue a size cut-off to classify our
mutations in UP, DOWN or neither; for UP and DOWN mutations, we then identify if
other residues in the protein are affected by the mutation by using AlloSigMA 2.
Of these, we only consider residues that are likely to have a functional meaning,
by filtering them for their belonging to a pocket in the protein surface, identified
using fPocket. Alternatively, we also occasionally consider residues that are in
functional sites or active sites.

The dataset columns generated by this module are:""")

data = [ ( "AlloSigMA 2 mutation type",
           "Mutation type for AlloSigMA 2",
           "DOWN, UP or empty"),
         ( "AlloSigMA 2 predicted consequence - pockets and interfaces",
           "Classification for long range effects",
           "see below"),
         ( "AlloSigMA 2 mean deltag at affected residues (kcal/mol) - pockets and interfaces",
           "Mean value of allosteric free energy over filtered response sites",
           "value, or empty if no mean was calculated") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""The classification column can have the following values:""")

data = [ ( 'destabilizing'  , 'The mutation has destabilizing long-range effects on the protein structure'),
         ( 'stabilizing'    , 'The mutation has stabilizing long-range effects on the protein structure'),
         ( 'mixed_effects'  , 'The mutation has both stabilizing an destabilizing long-range effects on the protein structure'),
         ( 'neutral'        , 'The mutation has neither stabilizing nor destabilizing long-range effects on the protein structure'),
         ( 'uncertain'      , 'The mutation results in a too small change of side-chain volume to be considered either UP or DOWN'),
         ( 'N.A.'           , 'The mutation site could not be predicted (for instance, because it is located in an unstructured region)') ]
st.dataframe(pd.DataFrame(data, columns=['Value', 'Meaning']))

st.subheader("""Long range: AlloSigMA2-PSN""")

st.write("""This module is available only for ensemble mode.

The module aims to validate the simple mode Long Range module predictions, performed on a single 
structure using AlloSigMA 2, by analysing an ensemble of structures using a Protein Structure Network
(PSN)-based method.

The module takes as input the predictions of the Long Range module, specifically the mutations 
predicted to affect pocket residues, that satisfy the thresholds described in the previous section. 

Briefly, these predictions are then validated by identifying potential 
communication paths between mutations and their respective response pocket sites using
[PyInteraph2](https://doi.org/10.1021/acs.jcim.3c00574).

PyInteraph2 derives an inter-residue network from the contacts between pairs of residues
in an ensemble of structures. Such network can then be analyzed to identify potential
pathways through which long-range happens.

As input for constructing the network, an ensemble structure is used (e.g., trajectory of an MD simulation). 
Subsequently, the path_analysis tool of PyInteraph2 is used to identify
shortest paths of communication between the mutation and pocket sites. 
We retain only paths that are 4 residues in length or more. 
If such a path is identified, it is considered a validation of the AlloSigMA 2 predicted allosteric 
effect of a mutation on the pocket residue(s).

The module aims to leverage these two methods to validate the predictions and apply a consensus 
approach to build the final classification of a mutation's long-range effects.

The dataset columns generated by this module are:""")

data = [ ( "AlloSigMA2-PSN classification",
           "Classification of long range AlloSigMA2-PSN effects",
           "see below") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""The classification column can have the following values:""")

data = [ ( 'damaging'       , 'The mutation effect on pocket site(s) was identified by both methods'),
         ( 'neutral'        , 'The mutation was not predicted to have any effect on pocket site(s)'),
         ( 'uncertain'      , 'The the two methods are not in agreement, or the mutation results in a too small change of side-chain volume to be considered either UP or DOWN in AlloSigMA 2') ]
st.dataframe(pd.DataFrame(data, columns=['Value', 'Meaning']))

st.subheader("AlphaFold Metadata")

st.write("""This module is designed to add some information about the used
AlphaFold model (if any) to the databae. It generates two columns: one
containing the AlphaFold2 pLDDT score for each residue (\"AlphaFold2 model pLDDT
score\"), and another one including its secondary structure definition as
calculated by DSSP ("AlphaFold2 model secondary structure"), and therefore
expressed using the secondary structure dictionary used by the DSSP software.""")

st.subheader("ClinVar")

st.write("""This module adds to the table data regarding available ClinVar
classification of our mutations, when available. It should be noted that any
protein mutation can be associated with more than one ClinVar ID, because ClinVar
IDs typically refer to their genomic mutation, and multiple genomic mutations can
have the same protein consequence. The ClinVar module produces the following
columns:""")

data = [ ( "ClinVar Variation ID",
           "one or more ClinVar ID associated to the protein mutation",
           "comma-separated list of IDs"),
         ( "ClinVar Interpretation",
           "Clinvar interpretation associated with the variant IDs - one per ID",
           "comma-separated list of interpretations"),
         ( "ClinVar Review Status",
           "Review status associated with the variant",
           "comma-separated number, which is the number of stars associated with the variant") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.subheader("DeMaSk, GEMME, EVE, AlphaMissense and popEVE modules")

st.write("""Each of this modules is named after a different predictor of
pathogenicity for mutations, and it adds the results of the predictions of the
respective method to the MAVISp dataset. For some of them, we also report
their own variant classification, when available. Each of these module will
have its own columns:

  - DeMaSk module:""")

data = [ ( "DeMaSk delta fitness", "Delta fitness value from DeMaSk", "value"),
         ( "DeMaSk Shannon entropy", "Shannon entropy value for DeMaSk", "value"),
         ( "DeMaSk log2 variant frequency" , "log2 of DeMaSk variant frequency", "value") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""  - GEMME module:""")

data = [ ( "GEMME Score", "score from GEMME", "value") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""  - EVE module:""")

data = [ ( "EVE score", "score from EVE", "value"),
         ( "EVE classification (25% Uncertain)", "Classification performed by EVE at 25% uncertainty", "Benign, Uncertain or Pathogenic") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""  - AlphaMissense module:""")

data = [ ( "AlphaMissense pathogenicity score", "pathogenicity score from AlphaMissense", "value"),
         ( "AlphaMissense classification", "Classification of mutation by AlphaMissense", "benign, pathogenic or ambiguous") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""  - popEVE module:

The popEVE score is only reported for variants passing the gap frequency filter.
Variants at positions with a gap frequency of 0.5 or above are filtered out.
This filtering is done to avoid reporting less reliable predictions for
positions that are poorly represented in the multiple sequence alignment.

The popEVE status column indicates whether the score is available, not available
in the input data, or filtered out due to the gap frequency filter.""")

data = [ ( "popEVE score", "score from popEVE", "value"),
        ("popEVE status", "availability status of popEVE score", "available, not available, filtered out")]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.subheader('EFoldMine module')

st.write("""This module uses results from the EFoldMine software to annotate early
folding regions in the protein. EFoldMine expresses the likelihood of any residue
to be part of an early folding region as a score. MAVISp identifies continuous
stretches of residues that are above a pre-determined threshold of a minimum
length of 3 residues to assign whether each residue is part of a early folding
region. This module produces the following columns:""")

data = [ ( "'EFoldMine score", "Score from EFoldMine", "value"),
         ( "EFoldMine - part of early folding region",
           "Whether the residue was predicted to be part of an early folding region",
           "`True` if it is, `False` otherwise") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.subheader("De novo Phosphosites module")

st.write("""this module was designed to identify whether each mutation has the
potential of adding a new phosphorylation site to the protein. It works differently
in simple or ensemble mode.

In simple mode, It uses the Netphos method to predict phosphorylation sites in both
the wild-type and each mutant, and compares the results to identify novel phosphorylation
sites. Information about solvent accessibility is also included in the prediction.
It generates the following columns:""")

data = [ ( "Phosphorylation - gain of function",
           "New phosphorylation sites that are predicted to be available upon mutation",
           "see below"),
         ( "Phosphorylation - loss of function",
           "Phosphorylation sites that are predicted for the wild-type but not predicted to exist upon mutation",
           "see below"),
         ("Mutation predicted to add new phosphorylation site",
          "Whether a mutation is predicted to add a new phosphorylation site",
          "`True` if it is, `False` if it isn't") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""The gain and loss of function columns express whether the mutation has
caused a new phosphosite to be predicted, or if the mutation has caused
a phosphosite to not be predicted anymore respect to the wild-type, respectively.
If no value is present in such column, than the mutation had no effect in this
regard; if the mutation had an effect, the column will contain the phosphorylation
site(s) together with the kinase that would phosphorylate the site.
If a mutation is classified as gain of function, it will also be filtered by its
solvent accessible surface - only those mutations with SAS > 25% will be kept""")

st.write("""In ensemble mode, the De novo Phosphosites module reports NetPhos
predictions directly for variants predicted to introduce a potential novel
phosphorylation site. The module also reports the predicted change in folding and,
when available, binding free energy upon phosphorylation of the newly introduced
site. This means that free energies changes are calculated as the difference between
the free energy of the phosphorylated mutant and of the unphosphorylated mutant. Solvent
accessibility of the corresponding mutant variant from the MD simulation is also
reported by the module and used for warnings and for the binding classification
when binding free energy is unavailable.

The ensemble-mode module generates the following columns for each ensemble:""")

data = [ ( "NetPhos score",
           "Best NetPhos score for the potential novel phosphorylation site introduced by the variant",
           "value in range [0;1]"),
         ( "NetPhos predicted kinase",
           "Kinase predicted by NetPhos for the potential novel phosphorylation site",
           "kinase name"),
         ( "Potential novel phosphosite found",
           "Whether NetPhos predicted that the variant introduces a potential novel phosphorylation site",
           "`True` if it does, `False` if it does not"),
         ( "Mutant residue SASA (%)",
           "Solvent accessibility of the corresponding mutant variant from the MD simulation",
           "value (%)"),
         ( "Change in folding free energy with phosphorylation (kcal/mol)",
           "Change in folding free energy predicted for phosphorylation of the introduced site",
           "value (kcal/mol)"),
         ( "Change in folding free energy with phosphorylation (kcal/mol, st. dev.)",
           "Standard deviation of the change in folding free energy predicted for phosphorylation of the introduced site, when available",
           "value (kcal/mol)"),
         ( "Classification of change in folding free energy with phosphorylation",
           "Classification of the folding free-energy effect of phosphorylation",
           "`Destabilizing`, `Stabilizing`, `Neutral`, `Uncertain`, or N.A."),
         ( "Change in binding free energy with phosphorylation (kcal/mol)",
           "Change in binding free energy predicted for phosphorylation of the introduced site",
           "value (kcal/mol)"),
         ( "Change in binding free energy with phosphorylation (kcal/mol, st. dev.)",
           "Standard deviation of the change in binding free energy predicted for phosphorylation of the introduced site, when available",
           "value (kcal/mol)"),
         ( "Classification of change in binding free energy with phosphorylation",
           "Classification of the binding free-energy effect of phosphorylation",
           "`Destabilizing`, `Stabilizing`, `Neutral`, `Uncertain`, or N.A.") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.write("""The free-energy columns are only populated for variants present in a
custom file containing predictions performed with NetPhos. The folding free-energy
classification uses the same thresholds as the Stability module. The binding
free-energy classification uses the same thresholds as the Local interactions
module: values greater than 1 kcal/mol are classified as Destabilizing,
values lower than -1 kcal/mol are classified as Stabilizing, and values between -1
and 1 kcal/mol are classified as Neutral. If binding free energy is unavailable
for a NetPhos variant, an exposed residue (SAS >= 25%) is classified as Uncertain,
whereas a buried residue is not classified.""")

st.subheader("Functional Sites module")

st.write("""This module annotates functional aspects of the protein using manually curated data.
It includes both mutation-level annotations (neutral/damaging) and wild-type residue-level flags
(True/False) derived from curated residue lists. The module produces the following columns:""")

data = [
    ( "Functional sites (cofactor)",
      "Consequence that the mutation can have on the binding of a cofactor (manual annotation, per-mutation).",
      "`neutral` or `damaging`" ),
    ( "Functional sites (active site)",
      "Consequence that the mutation can have on the active site of the protein (manual annotation, per-mutation).",
      "`neutral` or `damaging`" ),
    ( "Active site",
      "Whether the wild-type residue at this position is part of a catalytic/active site residue list (manual annotation, per-site).",
      "`True` or `False`" ),
    ( "Cofactor binding site",
      "Whether the wild-type residue at this position is part of a cofactor-binding residue list (manual annotation, per-site).",
      "`True` or `False`" )]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.subheader("Transmembrane Regions module")

st.write("""This module annotates mutations by whether their mutation site
falls within a potential transmembrane region. The information about
which regions are considered transmembrane is obtained from the UniProt entry
of the protein under study.""")

data = [
    ("In potential transmembrane region",
     "Whether the wild-type residue lies within any annotated transmembrane range.",
     "`True` or `False`"),
]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))


st.subheader("Disulfide Bridges module")

st.write("""This module annotates whether mutations are predicted to have an effect
on disulfide bridges in the protein. It evaluates the impact of the variants that
alter a wild-type cysteine or introduce a cysteine upon mutation, on the disruption
and formation of disulfide bridges.

To check the effect of mutations on native disulfide bridges, we first identify existing
disulfide bridges from the protein structure, by finding pairs of cysteines that satisfy
a set of geometrical criteria. Variants that substitute any of the cysteines partecipating
in the identified native disulfide bonds are classified as damaging; all other mutations
are classified as neutral.

To check if the substitution to Cysteine leads to the formation of new disulfides, we
investigate whether the variant can induce new disulfide bonds in structures of mutants
that are generated by FoldX. We check for the presence of disulfide bridges in these
mutated structures by means of geometrical criteria. Variants that cause a new disulfide
bridge to be identified are classified as damaging; all other others as neutral.

The module produces the following columns:""")

data = [ ( "Loss of disulfide bridge",
           "Whether the mutation is predicted to cause the loss of a disulfide bridge (damaging) or not (neutral)",
           "`neutral` or `damaging`"),
         ( "Predicted de-novo disulfide bridge",
           "Whether the mutation is predicted to cause the formation of a novel disulfide bridge (damaging) or not (neutral)",
           "`neutral` or `damaging`") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.subheader("Functional Dynamics module")

st.write("""this module is only available for ensemble mode. It doesn't correspond
to any single specific analysis or method - it is used to annotate known effects
of any mutation to protein dynamics, when this is supposed to affect function.
The columns produced by this module are simply called "Functional dynamics (evidence)",
where "evidence" is the type of evidence that column expresses. This column contains
whatever classification makes sense for the type of evidence. One or more columns
with a similar format can be specified for the same protein.""")

st.subheader('Pfam module')

st.write("""This module uses results retrieved from Pfam, reporting the identified
         domains for the given protein and the respective residue ranges for each domain.
         This module produces the following columns:""")

data = [ ( "Pfam domain classification",
           "Pfam domains associated with the given residue in the protein",
           "single string reporting the Pfam domain description and accession code") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

st.subheader('TED module')

st.write("""This module uses results retrieved from The Encyclopedia of Domains (TED), reporting the identified
         domain annotation for the given protein and the respective residue ranges for each domain.
         This module produces the following columns:""")

data = [ ( "TED-CATH domain classification",
           "TED domains and their associated CATH-assigned labels for the given residue in the protein",
           "single string reporting the CATH-label code") ]
st.dataframe(pd.DataFrame(data, columns=['Column', 'Description', 'Possible values']))

