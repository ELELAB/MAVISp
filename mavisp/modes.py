# MAVISp - classes for handling different MAVISp modules
# Copyright (C) 2022 Matteo Tiberti, Danish Cancer Society
#           (C) 2023 Jérémy Vinhas, Danish Cancer Society
#           (C) 2024 Pablo Sánchez-Izquierdo, Danish Cancer Society
#           (C) 2024 Eleni Kiahaki, Danish Cancer Society
#           (C) 2026 Matteo Arnaudi, Danish Cancer Society & Technical University of Denmark (DTU)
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

from mavisp.modules import *
import re
import yaml

class MAVISpMode:

    name = None
    supported_modules = None
    supported_metadata = None

    _pdb_accession = r"[1-9][A-Z0-9]{3}"
    _pdb_id_rules = {
        "PDB": (_pdb_accession, "an uppercase four-character PDB ID such as 3PTB"),
        "Mod": (rf"{_pdb_accession}|AFDB|AF2|AF3", "an uppercase template PDB ID, AFDB, AF2, or AF3"),
        "AlphaFill": (r"AFDB|AF2|AF3", "AFDB, AF2, or AF3"),
    }

    def _parse_pdb_id(self, metadata, structure_source, criticals):
        pdb_id = metadata.get("pdb_id")
        if structure_source in self._pdb_id_rules:
            pattern, expected = self._pdb_id_rules[structure_source]
            if isinstance(pdb_id, str) and re.fullmatch(pattern, pdb_id):
                return pdb_id
        elif structure_source in ("AFDB", "AF2", "AF3"):
            if pdb_id is None or (isinstance(pdb_id, str) and pdb_id.casefold() in {"", "none"}):
                return None
            expected = "an empty or omitted value"
        else:
            return None

        criticals.append(MAVISpCriticalError(
            f"Invalid pdb_id {pdb_id!r} for structure_source {structure_source!r}. "
            f"Expected {expected}."
        ))
        return None

    def _parse_metadata_file(self, data_dir, system, mode):
        log.info("parsing metadata file")

        metadata_path = os.path.join(data_dir, system, self.name, 'metadata.yaml')

        with open(metadata_path) as fh:
            return yaml.safe_load(fh)

class MAVISpSimpleMode(MAVISpMode):

    name = 'simple_mode'
    supported_modules = [ CancermutsTable,
                          Pfam,
                          TED,
                          Phosphorylation,
                          DenovoPhospho,
                          LongRange,
                          SimpleStability,
                          LocalInteractions,
                          SAS,
                          LocalInteractionsDNA,
                          LocalInteractionsHomodimer,
                          FunctionalSites,
                          TransmembraneRegions,
                          DisulfideBridges,
                          ClinVar,
                          AlphaFoldMetadata,
                          DeMaSk,
                          GEMME,
                          EVE,
                          AlphaMissense,
                          popEVE,
                          EFoldMine,
                          Splicing,
                          ExperimentalData ]
    module_order = ['cancermuts', 'pfam', 'ted', 'stability', 'efoldmine', 'local_interactions',
    'local_interactions_DNA', 'local_interactions_homodimers', 'sas', 'phosphorylation',
    'denovo_phospho', 'long_range', 'functional_sites', 'transmembrane_regions', 'disulfide_bridges', 'clinvar', 'alphafold',
    'demask', 'gemme', 'eve', 'alphamissense', 'popeve', 'splicing', 'experimental_data']
    supported_metadata = ['uniprot_ac', 'refseq_id', 'ensembl_transcript_id', 'review_status', 'curators', 'gitbook_entry',
                          'stability_foldx_version',  'local_int_foldx_version', 'allosigma_distance_cutoff',
                          'allosigma_distance_mode', 'structure_source', 'structure_description', 'linker_design',
                          'pdb_id', 'cofactors_in_structure']
    index_cols = ['system', 'uniprot_ac', 'refseq_id', 'ensembl_transcript_id', 'review_status', 'curators', 'gitbook_entry',
                  'stability_foldx_version',  'local_int_foldx_version', 'allosigma_distance_cutoff',
                  'allosigma_distance_mode', 'structure_source', 'structure_description', 'linker_design',
                  'pdb_id', 'cofactors_in_structure']
    index_col_labels = {'system': "Protein",
                        'uniprot_ac': 'Uniprot AC',
                        'refseq_id': "RefSeq ID",
                        'ensembl_transcript_id': 'Ensembl transcript ID',
                        'review_status': 'Review status',
                        'curators': 'Curators',
                        'gitbook_entry': 'GitBook report',
                        'allosigma_distance_cutoff': 'Distance cut-off used for AlloSigma2',
                        'allosigma_distance_mode' : 'Contact calculation mode for AlloSigma2 filtering',
                        'structure_source': 'Structure source',
                        'structure_description': 'Description of structure source',
                        'linker_design': 'Linker design included',
                        'pdb_id': 'PDB ID',
                        'cofactors_in_structure' : 'Cofactors in starting structure',
                        'stability_foldx_version' : 'FoldX version for STABILITY module',
                        'local_int_foldx_version' : 'FoldX version for LOCAL_INTERACTIONS module'}
    
    structure_sources = {
        "AFDB": "AlphaFold database",
        "AF3": "AlphaFold3 webserver",
        "AF2": "AlphaFold2 standalone",
        "PDB": "Experimental PDB structure",
        "Mod": "Homology model (PDB template, reconstruction)",
        "AlphaFill": "AlphaFold model with cofactors added using AlphaFill"}

    allosigma_modes = { "CA-CA", "atomic_contacts"}

    supported_cofactors = {"Zn2+", "Mg2+", "ADP", "ATP", "GDP", "GTP", "NADH", "NAD+", "FADH", "FAD+", "Ca2+", "Mn2+", "Fe2+", "Fe3+"}

    supported_foldx_versions = {'foldx5', 'foldx5.1', None}

    def parse_metadata(self, data_dir, system):
        out_metadata = {k: None for k in self.supported_metadata}
        mavisp_criticals = []
        mavisp_warnings = []
        structure_source = None
        metadata = self._parse_metadata_file(data_dir, system, self.name)

        if 'ensembl_transcript_id' not in metadata:
            mavisp_warnings.append(MAVISpWarningError(f"No ensembl_transcript_id field in metadata.yaml for {system}. This may be an older entry."))
            out_metadata['ensembl_transcript_id'] = ''
        else:
            transcript_id = metadata['ensembl_transcript_id']
            if transcript_id is None or transcript_id == '':
                mavisp_criticals.append(MAVISpCriticalError(f"ensembl_transcript_id is present but empty in metadata.yaml for {system}."))
            out_metadata['ensembl_transcript_id'] = transcript_id

        try:
            curators = ', '.join(
                [f"{curator} ({', '.join(metadata['curators'][curator]['affiliation'])})" for curator in metadata['curators'].keys()]
            )
        except KeyError:
            log.debug("There is no curators field in metadata file")
            curators = None
            mavisp_criticals.append(MAVISpCriticalError("curators field not found in metadata file"))
        out_metadata['curators'] = curators

        for k in ['uniprot_ac', 'refseq_id', 'review_status']:
            try:
                out_metadata[k] = str(metadata[k])
            except KeyError:
                log.debug(f"There is no {k} field in metadata file")
                out_metadata[k] = None
                mavisp_criticals.append(MAVISpCriticalError(f"{k} was not found in the metadata file"))

        if 'allosigma_distance_cutoff' in metadata.keys():
            out_metadata['allosigma_distance_cutoff'] = ', '.join(map(str, metadata['allosigma_distance_cutoff']))
        else:
            out_metadata['allosigma_distance_cutoff'] = ''

        for k in ['stability_foldx_version', 'local_int_foldx_version']:
            if k in metadata.keys():
                if not metadata[k] in self.supported_foldx_versions:
                    supported_foldx_str = ', '.join([x for x in self.supported_foldx_versions if x is not None])
                    mavisp_criticals.append(MAVISpCriticalError(f"in metadata, {k} must be one of: {supported_foldx_str}, null, empty string"))
                if metadata[k] is None:
                    out_metadata[k] = ''
                else:
                    out_metadata[k] = metadata[k]
            else:
                out_metadata[k] = ''

        if 'allosigma_distance_mode' in metadata.keys():

            if not 'allosigma_distance_cutoff' in metadata.keys():
                mavisp_criticals.append(MAVISpCriticalError(f"in metadata, allosigma_distance_cutoff must be used when allosigma_distance_mode is used"))
            elif not len(metadata['allosigma_distance_cutoff']) == len(metadata['allosigma_distance_mode']):
                mavisp_criticals.append(MAVISpCriticalError(f"in metadata, allosigma_distance_mode must be have the same number of entries as allosigma_distance_cutoff"))

            if not set(metadata['allosigma_distance_mode']).issubset(self.allosigma_modes):
                mavisp_criticals.append(MAVISpCriticalError(f"only these modes are allowed for allosigma_distance_mode: {', '.join(list(self.allosigma_modes))}"))

            out_metadata['allosigma_distance_mode'] = ', '.join(map(str, metadata['allosigma_distance_mode']))
        else:
            out_metadata['allosigma_distance_mode'] = ''

        if 'gitbook_entry' in metadata.keys():
            out_metadata['gitbook_entry'] = metadata['gitbook_entry']
        else:
            out_metadata['gitbook_entry'] = ''

        try:
            structure_source = metadata["structure_source"]
        except KeyError as e:
            log.debug(f"Missing optional field in metadata: {e}")
        else:
            if structure_source in self.structure_sources:
                out_metadata["structure_source"] = structure_source
                out_metadata["structure_description"] = self.structure_sources[structure_source]
            else:
                mavisp_criticals.append(MAVISpCriticalError(f"Invalid structure_source '{structure_source}' in metadata file. "
                        f"Expected one of: {', '.join(self.structure_sources.keys())}"))

        try:
            linker_design = metadata["linker_design"]
        except KeyError as e:
            log.debug(f"Missing optional field in metadata: {e}")
        else:
            if isinstance(linker_design, bool):
                out_metadata["linker_design"] = linker_design
            else:
                mavisp_criticals.append(MAVISpCriticalError(f"Invalid value for linker_design: {linker_design}. Must be True or False."))

        out_metadata["pdb_id"] = self._parse_pdb_id(metadata, structure_source, mavisp_criticals)

        if 'cofactors_in_structure' in metadata.keys():
            cofactors = metadata['cofactors_in_structure']
            if cofactors is None:
                cofactors = []
            if not isinstance(cofactors, list):
                cofactors = [ cofactors ]
            if not set(cofactors).issubset(self.supported_cofactors):
                mavisp_criticals.append(MAVISpCriticalError(f"only these cofactors are allowed for cofactors_in_structure: {', '.join(list(self.supported_cofactors))}"))
            else:
                out_metadata['cofactors_in_structure'] = ', '.join(list(cofactors))
        else:
            out_metadata['cofactors_in_structure'] = ''

        return out_metadata, mavisp_criticals, mavisp_warnings

class MAVISpEnsembleMode(MAVISpMode):

    supported_modules = [ CancermutsTable,
                          Pfam,
                          TED,
                          EnsemblePhosphorylation,
                          EnsembleAllosigmaPSNLongRange,
                          EnsembleStability,
                          EnsembleLocalInteractions,
                          EnsembleSAS,
                          EnsembleDenovoPhospho,
                          EnsembleLocalInteractionsDNA,
                          EnsembleLocalInteractionsHomodimer,
                          EnsembleFunctionalDynamics,
                          FunctionalSites,
                          TransmembraneRegions,
                          DisulfideBridges,
                          ClinVar,
                          AlphaFoldMetadata,
                          DeMaSk,
                          GEMME,
                          EVE,
                          AlphaMissense,
                          popEVE,
                          EFoldMine,
                          Splicing,
                          ExperimentalData ]
    module_order = ['cancermuts', 'pfam', 'ted', 'stability', 'efoldmine', 'local_interactions', 'local_interactions_DNA',
    'local_interactions_homodimers', 'sas', 'phosphorylation', 'denovo_phospho', 'long_range',
    'functional_dynamics', 'functional_sites', 'transmembrane_regions', 'disulfide_bridges', 'clinvar', 'alphafold', 'demask',
    'gemme', 'eve', 'alphamissense', 'popeve', 'splicing', 'experimental_data']
    name = 'ensemble_mode'
    supported_metadata = ['uniprot_ac', 'refseq_id', 'ensembl_transcript_id', 'ensemble_sources', 'stability_foldx_version',
    'local_int_foldx_version', 'ensemble_size_foldx', 'ensemble_size_rosetta', 'sampling_functional_dynamics',
    'interfaces_functional_dynamics', 'review_status', 'curators', 'gitbook_entry', 'ensemble_files',
    'structure_source', 'structure_description', 'linker_design', 'pdb_id', 'cofactors_in_structure']
    index_cols = ['system', 'uniprot_ac', 'refseq_id', 'ensembl_transcript_id', 'ensemble_sources', 'stability_foldx_version',
    'local_int_foldx_version', 'ensemble_size_foldx', 'ensemble_size_rosetta',  'sampling_functional_dynamics',
    'interfaces_functional_dynamics', 'simulation_length', 'simulation_force_field', 'review_status',
    'curators', 'gitbook_entry', 'ensemble_files', 'structure_source', 'structure_description',
    'linker_design', 'pdb_id', 'cofactors_in_structure']
    index_col_labels = {'system' : "Protein",
                        'uniprot_ac' : 'Uniprot AC',
                        'refseq_id' : "RefSeq ID",
                        'ensembl_transcript_id': 'Ensembl transcript ID',
                        'ensemble_sources' : "Ensemble sources",
                        'ensemble_size_foldx' : 'Ensemble sizes (FoldX)',
                        'ensemble_size_rosetta' : 'Ensemble sizes (Rosetta)',
                        'ensemble_files' : 'Repository for ensemble data',
                        'sampling_functional_dynamics' : "Sampling methods for functional dynamics",
                        'interfaces_functional_dynamics' : "Regions of interest for functional dynamics",
                        'simulation_length' : 'Simulation length (ns)',
                        'simulation_force_field' : 'Simulation force field',
                        'review_status' : 'Review status',
                        'curators' : 'Curators',
                        'gitbook_entry' : 'GitBook report',
                        'structure_source': 'Structure source',
                        'structure_description': 'Description of structure source',
                        'linker_design': 'Linker design included',
                        'pdb_id' : 'PDB ID',
                        'cofactors_in_structure': 'Cofactors in starting structures',
                        'stability_foldx_version' : 'FoldX version for STABILITY module',
                        'local_int_foldx_version' : 'FoldX version for LOCAL_INTERACTIONS module'}

    structure_sources = {
        "AFDB": "AlphaFold database",
        "AF3": "AlphaFold3 webserver",
        "AF2": "AlphaFold2 standalone",
        "PDB": "Experimental PDB structure",
        "Mod": "Homology model (PDB template, reconstruction)",
        "AlphaFill": "AlphaFold model with cofactors added using AlphaFill"}

    supported_cofactors = {"Zn2+", "Mg2+", "ADP", "ATP", "GDP", "GTP", "NADH", "NAD+", "FADH", "FAD+", "Ca2+", "Mn2+", "Fe2+", "Fe3+"}

    supported_foldx_versions = {'foldx5', 'foldx5.1', None}

    ensemble_names = {"md", "cabsflex", "bioemu", "nmr", "metad"}

    def parse_metadata(self, data_dir, system):

        out_metadata = {k : None for k in self.supported_metadata}
        mavisp_criticals = []
        mavisp_warnings = []
        structure_source = None
        metadata = self._parse_metadata_file(data_dir, system, self.name)

        if 'ensembl_transcript_id' not in metadata:
            mavisp_warnings.append(MAVISpWarningError(f"No ensembl_transcript_id field in metadata.yaml for {system}. This may be an older entry."))
            out_metadata['ensembl_transcript_id'] = ''
        else:
            transcript_id = metadata['ensembl_transcript_id']
            if transcript_id is None or transcript_id == '':
                mavisp_criticals.append(MAVISpCriticalError(f"ensembl_transcript_id is present but empty in metadata.yaml for {system}."))
            out_metadata['ensembl_transcript_id'] = transcript_id

        try:
            curators = ', '.join(
                [ f"{curator} ({', '.join(metadata['curators'][curator]['affiliation'])})" for curator in metadata['curators'].keys() ]
            )
        except KeyError:
            log.debug("There is no curators field in metadata file")
            curators = None
            mavisp_criticals.append(MAVISpCriticalError("curators field not found in metadata file"))
        out_metadata['curators'] = curators

        for k in ['uniprot_ac', 'refseq_id', 'review_status']:
            try:
                out_metadata[k] = str(metadata[k])
            except KeyError:
                log.debug(f"There is no {k} field in metadata file")
                out_metadata[k] = None
                mavisp_criticals.append(MAVISpCriticalError(f"{k} was not found in the metadata file"))

        for k in ['ensemble_sources', 'ensemble_size_foldx', 'ensemble_size_rosetta', 'simulation_length',
        'simulation_force_field']:
            try:
                if isinstance(metadata[k], list):
                    out_metadata[k] = ", ".join([str(value) for value in metadata[k]])
                else:
                    out_metadata[k] = None
                    mavisp_criticals.append(MAVISpCriticalError(f"{k} was not a list of values in the metadata file"))
            except KeyError:
                out_metadata[k] = None
                mavisp_criticals.append(MAVISpCriticalError(f"{k} was not found in the metadata file"))
        try:
            if not len(set( len(metadata[m]) for m in ["ensemble_size_foldx", "ensemble_size_rosetta", "ensemble_sources"])) == 1:
                mavisp_criticals.append(MAVISpCriticalError(f"the ensemble metadata must all have the same length"))

        except (KeyError, TypeError): #TypeError is raised when the Key is present in metadata, but the value is None
            pass

        for k in ['sampling_functional_dynamics', 'interfaces_functional_dynamics']:
            try:
                out_metadata[k] = str(metadata[k])
            except KeyError:
                out_metadata[k] = ""

        for k in ['stability_foldx_version', 'local_int_foldx_version']:
            if k in metadata.keys():
                if not metadata[k] in self.supported_foldx_versions:
                    supported_foldx_str = ', '.join([x for x in self.supported_foldx_versions if x is not None])
                    mavisp_criticals.append(MAVISpCriticalError(f"in metadata, {k} must be one of: {supported_foldx_str}, null, empty string"))
                if metadata[k] is None:
                    out_metadata[k] = ''
                else:
                    out_metadata[k] = metadata[k]
                out_metadata[k] = metadata[k]
            else:
                out_metadata[k] = ''

        try:
            curators = ', '.join(
                [ f"{curator} ({', '.join(metadata['curators'][curator]['affiliation'])})" for curator in metadata['curators'].keys() ]
            )
        except KeyError:
            log.debug("There is no curators field in metadata file")
            curators = None
            mavisp_criticals.append(MAVISpCriticalError("curators field not found in metadata file"))

        for k in ['ensemble_files', 'gitbook_entry']:
            if k not in metadata.keys():
                metadata[k] = ''
            out_metadata[k] = metadata[k]

        try:
            structure_source = metadata["structure_source"]
        except KeyError as e:
            log.debug(f"Missing optional field in metadata: {e}")
        else:
            if structure_source in self.structure_sources:
                out_metadata["structure_source"] = structure_source
                out_metadata["structure_description"] = self.structure_sources[structure_source]
            else:
                mavisp_criticals.append(MAVISpCriticalError(f"Invalid structure_source '{structure_source}' in metadata file. "
                        f"Expected one of: {', '.join(self.structure_sources.keys())}"))

        try:
            linker_design = metadata["linker_design"]
        except KeyError as e:
            log.debug(f"Missing optional field in metadata: {e}")
        else:
            if isinstance(linker_design, bool):
                out_metadata["linker_design"] = linker_design
            else:
                mavisp_criticals.append(MAVISpCriticalError(f"Invalid value for linker_design: {linker_design}. Must be True or False."))

        out_metadata["pdb_id"] = self._parse_pdb_id(metadata, structure_source, mavisp_criticals)
        
        if 'cofactors_in_structure' in metadata.keys():
            cofactors = metadata['cofactors_in_structure']
            out_string = []
            if cofactors is None:
                cofactors = {}
            if not isinstance(cofactors, dict):
                mavisp_criticals.append(MAVISpCriticalError(f"cofactors_in_structure must be a dictionary, with ensemble names as keys and either a single cofactor or a list of cofactors as value"))
            else:
                for k in cofactors:
                    if cofactors[k] is None:
                        cofactors[k] = []
                    if not isinstance(cofactors[k], list):
                        cofactors[k] = [ cofactors[k] ]
                    if k not in self.ensemble_names:
                        mavisp_criticals.append(MAVISpCriticalError(f"only these ensembles are allowed for cofactors_in_structure: {', '.join(list(self.ensemble_names))}"))
                    elif not set(cofactors[k]).issubset(self.supported_cofactors):
                        mavisp_criticals.append(MAVISpCriticalError(f"only these cofactors are allowed for cofactors_in_structure: {', '.join(list(self.supported_cofactors))}"))
                    else:
                        out_string.append(f"{k}: {', '.join(list(cofactors[k]))}")
                out_metadata['cofactors_in_structure'] = '; '.join(out_string)
        else:
            out_metadata['cofactors_in_structure'] = ''

        return out_metadata, mavisp_criticals, mavisp_warnings


