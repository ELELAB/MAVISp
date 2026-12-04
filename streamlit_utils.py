# MAVISp - various utilities for MAVISp web server
# Copyright (C) 2022 Matteo Tiberti, Danish Cancer Society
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
import base64
import os
import pandas as pd
import yaml
from fsspec.implementations.dirfs import DirFileSystem
from fsspec.implementations.zip   import ZipFileSystem
from pathlib import Path

from dot_plot import plot as do_dotplots
from dot_plot import process_input as process_input_for_dotplot
from dot_plot import generate_summary
from dot_plot import filter_vep_summary as filter_vep_summary_v1

from dot_plot_v2 import plot as do_dotplots_v2
from dot_plot_v2 import process_input as process_input_for_dotplot_v2
from dot_plot_v2 import get_damaging_mutations
from dot_plot_v2 import filter_vep_summary as filter_vep_summary_v2
from dot_plot_v2 import get_clinvar_columns

from lolliplot import process_input as process_input_for_lolliplot
from lolliplot import plot as do_lolliplot

OLD_CLINVAR_COLUMNS = ("ClinVar Interpretation", "ClinVar Review Status")
NEW_CLINVAR_CLASS_TYPE = "germline"
POPEVE_COLUMNS = ("popEVE score", "popEVE status")

@st.cache_data
def get_base64_of_bin_file(png_file):
    with open(png_file, "rb") as f:
        data = f.read()
    return base64.b64encode(data).decode()

def build_markup_for_logo(
    png_file,
    background_position="center top",
    margin_top="0%",
    margin_bottom="10%",
    image_width="60%",
    image_height="",
):
    binary_string = get_base64_of_bin_file(png_file)
    return """
            <style>

                [data-testid="stSidebarNav"] {
                    background-image: url("data:image/png;base64,%s");
                    background-repeat: no-repeat;
                    background-position: %s;
                    margin-top: %s;
                    margin-bottom: %s;
                    background-size: %s %s;
                }
            [data-testid="stSidebarNav"]::before {
                content: "  ";
                margin-left: 20px;
                margin-top: 50px;
                margin-bottom: 50px;
                font-size: 30px;
                position: relative;
                top: 100px;
            }
        </style>
            """ % (
        binary_string,
        background_position,
        margin_top,
        margin_bottom,
        image_width,
        image_height,
    )

def add_mavisp_logo(png_file, *args, **kwargs):
    logo_markup = build_markup_for_logo(png_file, *args, **kwargs)
    st.markdown(
        logo_markup,
        unsafe_allow_html=True,
    )

@st.cache_data
def get_database_dir(dir_var_name='MAVISP_DATABASE_PATH', default_dir_name='.'):
    dir_name = os.getenv(dir_var_name)

    if dir_name is None:
        dir_name = default_dir_name

    return dir_name

@st.cache_data
def get_database_name(db_var_name='MAVISP_DATABASE_NAME', default_db_name='database'):
    db_name = os.getenv(db_var_name)

    if db_name is None:
        db_name = default_db_name

    return db_name

@st.cache_data
def find_database_files(dir):

    dfs = []

    current_db_name = str(Path(dir) / Path(get_database_name()))

    files = map(str, list(Path(dir).glob('*.zip')))

    for f in files:
        zfs = ZipFileSystem(f)
        try:
            with zfs.open('dataset_info.csv') as fh:
                df = pd.read_csv(fh)
                df ['File name'] = f
        except KeyError:
            continue

        print(f, current_db_name)
        if f == current_db_name:
            df['Date of run'] = f"{df.loc[0, 'Date of run']} (current)"

        dfs.append(df)

    if len(dfs) > 0:
        return pd.concat(dfs)
    else:
        return None

@st.cache_data
def get_database_filesystem(dir_var_name='MAVISP_DATABASE_PATH',
                            db_var_name='MAVISP_DATABASE_NAME',
                            default_dir_name='.',
                            default_db_name='database'):
    
    dir_name = os.getenv(dir_var_name)
    db_name = os.getenv(db_var_name)

    if dir_name is None:
        dir_name = default_dir_name

    if db_name is None:
        db_name = default_db_name

    db_path = Path(dir_name) / Path(db_name)

    if not db_path.exists():
        raise FileNotFoundError(f"provided database path {db_path} does not exist")

    if db_path.is_file() and db_path.suffix == ".zip":
        fs = ZipFileSystem(db_path)
    elif db_path.is_dir():
        fs = DirFileSystem(db_path)
    else:
        raise TypeError(f"database must be either a directory or a zip file with .zip extensions. Current database is: {db_path}")

    return fs

def add_affiliation_logo():
    columns = st.sidebar.columns(2)

    with columns[0]:
        st.write("""<div style="width:100%;text-align:center;"><a href="https://www.cancer.dk" style="float:center"><img src="app/static/dcs_logo.png" width="60px"></img></a></div>""", unsafe_allow_html=True)

    with columns[1]:
        st.write("""<div style="width:100%;text-align:center;"><a href="https://www.dtu.dk" style="float:center"><img src="app/static/dtu_logo.png" width="60px"></img></a></div>""", unsafe_allow_html=True)

@st.cache_data
def load_dataset(_data_fs, protein, mode):
    with _data_fs.open(os.path.join(mode, 'dataset_tables', f'{protein}-{mode}.csv')) as fh:
        return pd.read_csv(fh)


@st.cache_data
def load_main_table(_data_fs, mode):
    with _data_fs.open(os.path.join(mode, 'index.csv')) as fh:
        return pd.read_csv(fh).sort_values('Protein')

@st.cache_data
def load_clinvar_dict(tsv_file):
    clinvar_dict = pd.read_csv(tsv_file,
                                sep='\t',
                                header=None,
                                names=['clinvar', 'internal_category'])
    return clinvar_dict.set_index('clinvar')['internal_category'].to_dict()

@st.cache_data
def plot_dotplot(df, demask_co, revel_co, gemme_co, popeve_co=-4.617, fig_width=14, fig_height=4, n_muts=50, do_revel=False, do_demask=True):

    df = df.copy()

    clinvar_dict = load_clinvar_dict('mavisp/data/clinvar_interpretation_internal_dictionary.txt')

    # Old-style CSVs have aggregated ClinVar columns and should use dot_plot.py
    if all(col in df.columns for col in OLD_CLINVAR_COLUMNS):
        # dot_plot.py does not support popEVE columns, so ignore them on this path
        df = df.drop(columns=[col for col in POPEVE_COLUMNS if col in df.columns])

        plot_df, processed_df, full_df, clinvar_mapped_df = process_input_for_dotplot(df,
                                                                d_cutoff=demask_co,
                                                                r_cutoff=revel_co,
                                                                g_cutoff=gemme_co,
                                                                residues=None,
                                                                mutations=None,
                                                                clinvar_dict=clinvar_dict,
                                                                plot_Revel=True,
                                                                plot_Demask=True,
                                                                plot_Source=None,
                                                                plot_Clinvar=None,
                                                                color_Clinvar=True)

        if not do_revel:
            plot_df = plot_df.drop(columns=['REVEL'])

        if not do_demask and 'DeMaSk predicted consequence' in plot_df.columns:
            plot_df = plot_df.drop(columns=['DeMaSk predicted consequence'])

        my_plots = do_dotplots(plot_df, clinvar_mapped_df, fig_width, fig_height, n_muts, False, True)
    else:
        # New-style CSVs split ClinVar fields and should use dot_plot_v2.py.
        clinvar_cols = get_clinvar_columns(df, NEW_CLINVAR_CLASS_TYPE)

        plot_df, processed_df, full_df, clinvar_mapped_df = process_input_for_dotplot_v2(df,
                                                                d_cutoff=demask_co,
                                                                r_cutoff=revel_co,
                                                                p_cutoff=popeve_co,
                                                                g_cutoff=gemme_co,
                                                                residues=None,
                                                                mutations=None,
                                                                clinvar_dict=clinvar_dict,
                                                                plot_Revel=True,
                                                                plot_popEVE=True,
                                                                plot_Demask=True,
                                                                plot_Source=None,
                                                                plot_Clinvar=None,
                                                                color_Clinvar=True,
                                                                clinvar_cols=clinvar_cols)

        if not do_revel:
            plot_df = plot_df.drop(columns=['REVEL'])

        if not do_demask and 'DeMaSk predicted consequence' in plot_df.columns:
            plot_df = plot_df.drop(columns=['DeMaSk predicted consequence'])

        my_plots = do_dotplots_v2(plot_df, clinvar_mapped_df, fig_width, fig_height, n_muts, False, NEW_CLINVAR_CLASS_TYPE, True)

    return my_plots

@st.cache_data
def process_df_for_lolliplot(df):
    df = df.copy()

    clinvar_dict = load_clinvar_dict('mavisp/data/clinvar_interpretation_internal_dictionary.txt')

    # Old-style CSVs have aggregated ClinVar columns and should use dot_plot.py.
    if all(col in df.columns for col in OLD_CLINVAR_COLUMNS):
        # dot_plot.py does not support popEVE columns, so ignore them on this path.
        df = df.drop(columns=[col for col in POPEVE_COLUMNS if col in df.columns])

        plotting_df, processed_df, full_df, clinvar_mapped_df = process_input_for_dotplot(df,
                                                                r_cutoff=0.5,
                                                                d_cutoff=0.25,
                                                                g_cutoff=3.0,
                                                                residues=None,
                                                                mutations=None,
                                                                clinvar_dict=clinvar_dict,
                                                                plot_Revel=False,
                                                                plot_Demask=True,
                                                                plot_Source=None,
                                                                plot_Clinvar=None,
                                                                color_Clinvar=False)

        text, summary_df = generate_summary(full_df, d_cutoff=0.25, r_cutoff=0.5)

        filtered_summary_df = filter_vep_summary_v1(summary_df, processed_df, 'alphamissense', True
)
    else:
        # New-style CSVs split ClinVar fields and should use dot_plot_v2.py.
        clinvar_cols = get_clinvar_columns(df, NEW_CLINVAR_CLASS_TYPE)

        plotting_df, processed_df, full_df, clinvar_mapped_df = process_input_for_dotplot_v2(df,
                                                                r_cutoff=0.5,
                                                                p_cutoff=-4.617,
                                                                d_cutoff=0.25,
                                                                g_cutoff=3.0,
                                                                residues=None,
                                                                mutations=None,
                                                                clinvar_dict=clinvar_dict,
                                                                plot_Revel=False,
                                                                plot_popEVE=True,
                                                                plot_Demask=True,
                                                                plot_Source=None,
                                                                plot_Clinvar=None,
                                                                color_Clinvar=False,
                                                                clinvar_cols=clinvar_cols)

        summary_df = get_damaging_mutations(full_df)

        filtered_summary_df = filter_vep_summary_v2(summary_df, processed_df, 'alphamissense', True)

    return process_input_for_lolliplot(filtered_summary_df)

@st.cache_data
def plot_lolliplots(df, muts_per_plot=50):
    return do_lolliplot(df, muts_per_plot)

@st.cache_data
def get_compact_dataset(this_dataset_table):
    default_cols = ['Mutation', 'HGVSp', 'HGVSg', 'Mutation sources']
    selected_cols = [ c for c in this_dataset_table.columns if (
        "classification" in c.lower()
        or "phosphorylation effect" in c.lower()
        or "ptm effect" in c.lower() ) ]
    return this_dataset_table[default_cols + selected_cols + ['References']]

def replace_boolean_col(df, col, dictionary={True : 'Yes', False : 'No'}):
    df[col] = df[col].astype(str)

    for k,v in dictionary.items():
        k, v = str(k), str(v)
        df[col] = df[col].replace(to_replace=k, value=v)
    return df


def show_interactome(database_fs, protein):
    """Show the same protein-level interactome in either variant mode."""
    path = f"interactome/{protein}/interactions.csv"
    if not database_fs.exists(path):
        return
    with database_fs.open(path) as handle:
        interactions = pd.read_csv(handle)
    metadata_path = f"interactome/{protein}/metadata.yaml"
    sources = {}
    if database_fs.exists(metadata_path):
        with database_fs.open(metadata_path) as handle:
            sources = yaml.safe_load(handle)["sources"]
    with st.expander("Interactome"):
        for key, label in (("mentha", "Mentha"), ("string", "STRING")):
            source = sources.get(key, {})
            details = [f"{field.replace('_', ' ')} {source[field]}"
                       for field in ("version", "snapshot_date") if field in source]
            st.text(f"{label}: {', '.join(details) if details else 'Version not recorded'}")
        st.dataframe(interactions, hide_index=True)
