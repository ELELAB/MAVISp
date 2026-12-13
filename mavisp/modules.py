# MAVISp - classes for handling different MAVISp modules
# Copyright (C) 2022 Matteo Tiberti, Danish Cancer Society
#           (C) 2023 Jérémy Vinhas, Danish Cancer Society
#           (C) 2024 Pablo Sánchez-Izquierdo, Danish Cancer Society
#           (C) 2024 Eleni Kiahaki, Danish Cancer Society
#           (C) 2024 Karolina Krzesińska, Danish Cancer Society & DTU
#           (C) 2026 Eszter Toldi, Technical University of Denmark (DTU)
#           (C) 2026 Laura Jense, Technical University of Denmark (DTU)
#           (C) 2026 Matteo Arnaudi, Danish Cancer Society & Technical University of Denmark (DTU)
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

import os
from importlib.resources import as_file, files
import pandas as pd
from mavisp.methods import *
from mavisp.utils import list_visible_entries, three_to_one, three_to_one_hgvsp
from collections import defaultdict
import logging as log
import re
import numbers
import yaml

class MavispModule(object):
    # Entry metadata fields that must be set if and only if this module's data is present
    required_metadata = ()

    def __init__(self, data_dir=None, module_dir=None, stop_at='critical', *, entry_metadata=None):

        self.data_dir = data_dir
        self.data = None
        self.metadata = None
        self.entry_metadata = {} if entry_metadata is None else entry_metadata

        if module_dir is not None:
            self.module_dir = module_dir

    def ingest(self, stop_at='critical'):
        pass

    def process(self):
        pass

    @property
    def data_dir(self):
        return self._data_dir

    @data_dir.setter
    def data_dir(self, val):
        if val is None:
            self._data_dir = val
            return
        if os.path.exists(val) and os.path.isdir(val):
            self._data_dir = val
        else:
            raise MAVISpMultipleError(critical=[MAVISpCriticalError("the input directory pathway doesn't exist or is not a directory")],
                                      warning=[])
    @data_dir.getter
    def data_dir(self):
        return self._data_dir

    def get_dataset_view(self):
        return self.data

    def get_metadata_view(self):
        return self.metadata

class MavispMultiEnsembleModule(MavispModule):
    def __init_subclass__(cls, module_class, **kwargs):
        super().__init_subclass__(**kwargs)

        cls.base_module = module_class

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        self.ensembles = {}

        ensembles = list_visible_entries(os.path.join(self.data_dir, self.module_dir))

        for ensemble in ensembles:
            base_module_dir = os.path.join(self.module_dir, ensemble)

            self.ensembles[ensemble] = self.base_module(
                self.data_dir, module_dir=base_module_dir, entry_metadata=self.entry_metadata,
            )

    def ingest(self, mutations):

        self.data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

        warnings = []

        if len(self.ensembles) == 0:
            message = "module contained no ensembles"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(message)])

        for name, obj in self.ensembles.items():
            try:
                obj.ingest(mutations)
            except MAVISpMultipleError as e:
                ensemble_warnings = [MAVISpWarningError(f"[{name}] {exc.args[0]}") for exc in e.warning]
                warnings += ensemble_warnings
                if len(e.critical) != 0:
                    raise MAVISpMultipleError(warning=warnings,
                                              critical=e.critical)

            new_colnames = {c : f"{c} [{name}]" for c in obj.data.columns }
            obj.data = obj.data.rename(columns=new_colnames)

            self.data = self.data.join(obj.data)

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                    critical=list())

class MultiMethodMavispModule(MavispModule):
    def __init__(self, data_dir=None, module_dir=None, *, entry_metadata=None):

        super().__init__(data_dir, module_dir, entry_metadata=entry_metadata)

    def _check_method_directory(self, method_path, warnings):
        if not list_visible_entries(method_path):
            relative_path = os.path.relpath(method_path, self.data_dir)
            error = MAVISpCriticalError(f"Method directory is empty: {relative_path}")
            raise MAVISpMultipleError(warning=warnings, critical=[error])

    def ingest(self, mutations):

        self.data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

        warnings = []

        method_dirs = list_visible_entries(os.path.join(self.data_dir, self.module_dir))
        method_dirs = [ d for d in method_dirs if os.path.isdir(os.path.join(self.data_dir, self.module_dir, d)) ]

        if not set(method_dirs).issubset(set(self.methods.keys())):
            this_error = f"One or more {self.name} methods are not supported"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        for method_dir in method_dirs:
            method_path = os.path.join(self.data_dir, self.module_dir, method_dir)
            self._check_method_directory(method_path, warnings)
            data, this_warnings = self.methods[method_dir].parse(method_path)
            self.data = self.data.join(data)
            warnings += this_warnings

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class Stability(MultiMethodMavispModule):

    module_dir = "stability"
    name = "stability"
    methods = {'foldx5'                      : MutateXStability(version="FoldX5"),
               'rosetta_cartddg2020_ref2015' : RosettaDDGPredictionStability(version='Rosetta Cartddg2020'),
               'rosetta_ref2015'             : RosettaDDGPredictionStability(version='Rosetta Cartddg'),
               'rasp'                        : RaSP(version='RaSP'),
               'thermompnn': ThermoMPNN(version='ThermoMPNN')}

    def _uses_construct_numbering(self):
        # A designed linker can change the numbering of a modelled construct.
        source = self.entry_metadata.get("structure_source")
        linker = self.entry_metadata.get("linker_design")
        return source == "Mod" and isinstance(linker, (bool, np.bool_)) and bool(linker)

    @staticmethod
    def _declared_residues(residue_range, dataset_path):
        positions = set()
        for interval in residue_range.split('_'):
            match = re.fullmatch(r'([0-9]+)-([0-9]+)', interval)
            if match:
                start, end = map(int, match.groups())
                if start > 0 and end >= start:
                    positions.update(range(start, end + 1))
                    continue
            raise MAVISpMultipleError(warning=[], critical=[MAVISpCriticalError(
                f"Invalid stability residue range {interval!r} in {dataset_path}"
            )])
        return positions

    @staticmethod
    def _format_residue_ranges(positions):
        ranges = []
        for position in sorted(positions):
            if ranges and position == ranges[-1][1] + 1:
                ranges[-1][1] = position
            else:
                ranges.append([position, position])
        return ', '.join(str(start) if start == end else f'{start}-{end}'
                         for start, end in ranges)

    @classmethod
    def _validate_residue_range(cls, method, method_path, data, declared, warnings):
        # Rosetta can also report position-only labels, such as G469.
        suffix = r'[A-Za-z]?' if method.startswith('rosetta_') else r'[A-Za-z]'
        observed = set()
        for mutation in data.index:
            match = re.fullmatch(r'[A-Za-z]([0-9]+)' + suffix, str(mutation).strip())
            if match is None:
                raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError(
                    f"Invalid stability mutation label {mutation!r} in {method_path}"
                )])
            observed.add(int(match[1]))

        unexpected = observed - declared
        if unexpected:
            raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError(
                f"Stability residue range mismatch in {method_path} ({method}): "
                f"out-of-range residues: {cls._format_residue_ranges(unexpected)}"
            )])


    @staticmethod
    def _warn_missing_stability_mean(warnings, source_values, mutations, other_method):
        requested = source_values.reindex(pd.Index(mutations).unique())
        missing_inputs = requested.isna()
        incomplete = requested.index[missing_inputs.any(axis=1)]
        if len(incomplete):
            foldx_missing, other_missing = missing_inputs.sum()
            examples_by_site = {}
            for mutation in incomplete:
                examples_by_site.setdefault(mutation[:-1], mutation)
                if len(examples_by_site) == 5:
                    break
            examples = ", ".join(examples_by_site.values())
            warnings.append(MAVISpWarningError(
                f"Mean (FoldX, {other_method}) is unavailable for {len(incomplete)} of "
                f"{len(requested)} requested mutations: {other_method} missing for "
                f"{other_missing}, FoldX missing for {foldx_missing} (e.g. {examples})."
            ))

    def ingest(self, mutations):

        self.data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

        warnings = []

        tmp = list_visible_entries(os.path.join(self.data_dir, self.module_dir))

        if len(tmp) != 1:
            this_error = "Stability folder has to contain only 1 dataset"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        dataset_path = os.path.join(self.data_dir, self.module_dir, tmp[0])
        residue_range = tmp[0].partition("_")[2]
        declared = (self._declared_residues(residue_range, os.path.relpath(dataset_path, self.data_dir))
                    if not self._uses_construct_numbering() else None)

        # tmp is equal to the list of methods
        tmp = list_visible_entries(dataset_path)

        # all_methods is a list of all the methods (Rosetta,FoldX,RaSP) in the folder, it is defined for every method (nmr, cabsflex...), so it is reset to an empty list and we can check if there are no duplicated methods (FoldX,Rosetta).
        all_methods = []
        models = list_visible_entries(dataset_path)

        model_data_stds = None
        model_data_list = []
        model_data_stds_list = []
        column_meta = {}
    # check that:
        # all methods are supported
        # there are no duplicated methods (possible since they are in different model dirs)
        for model in models:
            method_dirs = list_visible_entries(os.path.join(dataset_path, model))
            if not set(method_dirs).issubset(set(self.methods.keys())):
                this_error = f"One or more {self.name} methods are not supported"
                raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])
            all_methods.extend(method_dirs)

            if len(all_methods) != len(set(all_methods)):
                            this_error = f"Only using one single instance of any given method is supported"
                            raise MAVISpMultipleError(warning=warnings,
                                                    critical=[MAVISpCriticalError(this_error)])

        for model in models:
            method_dirs = list_visible_entries(os.path.join(dataset_path, model))

            for method_dir in method_dirs:
                method_path = os.path.join(dataset_path, model, method_dir)
                self._check_method_directory(method_path, warnings)
                model_averages, model_stds, model_data_conf, this_warnings = self.methods[method_dir].parse(method_path)
                warnings += this_warnings
                if declared is not None:
                    self._validate_residue_range(
                        method_dir, os.path.relpath(method_path, self.data_dir), model_averages, declared, warnings
                    )
                model_averages.columns = [ f"Stability ({self.methods[method_dir].version}, {self.methods[method_dir].unit})" ]
                avg_col_name = model_averages.columns[0]
                column_meta[avg_col_name] = { "version": self.methods[method_dir].version, "structure": model, "unit": self.methods[method_dir].unit, "std": False, }
                model_data_list.append(model_averages)
                model_data = pd.concat(model_data_list, axis=1)

                if model_stds is not None:
                    model_stds.columns = [ f"Stability ({self.methods[method_dir].version}, {self.methods[method_dir].unit}, st. dev.)" ]
                    std_col_name = model_stds.columns[0]
                    column_meta[std_col_name] = { "version": self.methods[method_dir].version, "structure": model, "unit": self.methods[method_dir].unit, "std": True,}
                    model_data_stds_list.append(model_stds)
                    model_data_stds = pd.concat(model_data_stds_list, axis=1)

                if model_data_conf is not None:
                    model_data_conf = model_data_conf.reindex(model_averages.index)
                    model_data_list.append(model_data_conf)
                    model_data = pd.concat(model_data_list, axis=1)

        keys = [ k for k in model_data.columns if k.startswith('Stability') and not 'st. dev.' in k and 'damaging proportion' not in k]

        if any(['FoldX' in k for k in keys]):
            foldx_col = [k for k in keys if 'FoldX' in k and 'st. dev.' not in k]
            assert foldx_col is not None
            foldx_header = foldx_col[0]
        else:
            foldx_header = None

        if any(['Rosetta' in k for k in keys]):
            rosetta_col = [k for k in keys if 'Rosetta' in k and 'st. dev.' not in k]
            assert rosetta_col is not None
            rosetta_header = rosetta_col[0]
        else:
            rosetta_header = None

        if any(['RaSP' in k for k in keys]):
            rasp_col = [k for k in keys if 'RaSP' in k and 'st. dev.' not in k]
            assert rasp_col is not None
            rasp_header = rasp_col[0]
        else:
            rasp_header = None

        if any(['ThermoMPNN' in k for k in keys]):
            thermompnn_col = [k for k in keys if 'ThermoMPNN' in k and 'st. dev.' not in k]
            assert thermompnn_col is not None
            thermompnn_header = thermompnn_col[0]
        else:
            thermompnn_header = None

        # Add mean of FoldX and Rosetta (Foldetta)
        foldetta_mean = None
        if foldx_header in model_data.columns and rosetta_header in model_data.columns:
            both_valid = model_data[[foldx_header, rosetta_header]].notna().all(axis=1)
            fx_meta = column_meta[foldx_header]
            r_meta = column_meta[rosetta_header]
            # Check for structure and unit mismatches
            if fx_meta["unit"] != r_meta["unit"]:
                raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError( f"Mismatch between units used by FoldX and Rosetta: {fx_meta} vs {r_meta}")])
            unit = fx_meta["unit"]
            foldetta_mean = f'Stability (Foldetta from FoldX and Rosetta, {unit})'
            model_data[foldetta_mean] = model_data[[foldx_header, rosetta_header]].mean(axis=1)
            model_data.loc[~both_valid, foldetta_mean] = pd.NA
            self._warn_missing_stability_mean(
                warnings, model_data[[foldx_header, rosetta_header]], mutations, "Rosetta"
            )
            # Add classification column for Foldetta
        else:
            warnings.append(MAVISpWarningError("Foldetta Mean could not be calculated because FoldX or Rosetta column is missing."))

        # Add mean of FoldX and RaSP
        foldxrasp_mean = None
        if foldx_header in model_data.columns and rasp_header in model_data.columns:
            both_valid = model_data[[foldx_header, rasp_header]].notna().all(axis=1)
            fx_meta = column_meta[foldx_header]
            r_meta = column_meta[rasp_header]
            # Check for structure and unit mismatches
            if fx_meta["unit"] != r_meta["unit"]:
                raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError( f"Mismatch between units used by FoldX and RaSP: {fx_meta} vs {r_meta}")])
            unit = fx_meta["unit"]
            foldxrasp_mean = f'Stability (Foldetta from FoldX and RaSP, {unit})'
            model_data[foldxrasp_mean] = model_data[[foldx_header, rasp_header]].mean(axis=1)
            model_data.loc[~both_valid, foldxrasp_mean] = pd.NA
            self._warn_missing_stability_mean(
                warnings, model_data[[foldx_header, rasp_header]], mutations, "RaSP"
            )
            # Add classification column for FoldX-RaSP mean
        else:
            warnings.append(MAVISpWarningError("Mean of FoldX and RaSP could not be calculated because FoldX or RaSP column is missing."))

        # check if we have both FoldX and Rosetta/RaSP col and add consensus stability classification
        if rosetta_header is not None and foldx_header is not None:
            model_data[f'Stability classification, (Rosetta, FoldX)'] = model_data.apply(self._generate_stability_classification, foldx_header=foldx_header, rosetta_header=rosetta_header, axis=1)
        else:
            warnings.append(MAVISpWarningError(f"Stability classification (Rosetta, FoldX) can only be calculated if exactly one Rosetta and one MutateX datasets are available"))

        if rasp_header is not None and foldx_header is not None:
            model_data[f'Stability classification, (RaSP, FoldX)'] = model_data.apply(self._generate_stability_classification, foldx_header=foldx_header, rosetta_header=rasp_header, axis=1)
        else:
            warnings.append(MAVISpWarningError(f"Stability classification (RaSP, FoldX) can only be calculated if exactly one RaSP and one MutateX datasets are available"))

        if thermompnn_header is not None:
            model_data[f'Stability classification (ThermoMPNN)'] = model_data.apply(self._generate_thermompnn_stability_classification, column=thermompnn_header, axis=1)
        else:
            warnings.append(MAVISpWarningError("Stability classification (ThermoMPNN) could not be calculated because ThermoMPNN column is missing."))

        if foldetta_mean is not None:
            model_data[f"Stability classification (Foldetta from FoldX and Rosetta)"] = model_data.apply(self._generate_single_stability_classification, column=foldetta_mean, axis=1)

        if foldxrasp_mean is not None:
            model_data[f"Stability classification (Foldetta from FoldX and RaSP)"] = model_data.apply(self._generate_single_stability_classification, column=foldxrasp_mean, axis=1)

        self.data = self.data.join(model_data)
        if model_data_stds is not None:
            self.data = self.data.join(model_data_stds)

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

    def _generate_stability_classification(self, row, foldx_header, rosetta_header):

        stab_co = 3.0
        neut_co = 2.0

        if pd.isna(row[foldx_header]) or pd.isna(row[rosetta_header]):
            return pd.NA
        if row[foldx_header] >= stab_co and row[rosetta_header] >= stab_co:
            return 'Destabilizing'
        if row[foldx_header] <= (- stab_co) and row[rosetta_header] <= (- stab_co):
            return 'Stabilizing'
        if (- neut_co) < row[foldx_header] < neut_co and (- neut_co) < row[rosetta_header] < neut_co:
            return 'Neutral'
        return 'Uncertain'

    def _generate_single_stability_classification(self, row, column):

        stab_co = 3.0
        neut_co = 2.0

        if pd.isna(row[column]):
            return pd.NA
        elif row[column] >= stab_co:
            return 'Destabilizing'
        elif row[column] <= (-stab_co):
            return 'Stabilizing'
        elif (-neut_co) < row[column] < neut_co:
            return 'Neutral'
        return 'Uncertain'

    def _generate_thermompnn_stability_classification(self, row, column):

        stab_co = 2.0
        neut_co = 1.0

        if pd.isna(row[column]):
            return pd.NA
        elif row[column] >= stab_co:
            return 'Destabilizing'
        elif row[column] <= (-stab_co):
            return 'Stabilizing'
        elif (-neut_co) <= row[column] <= neut_co:
            return 'Neutral'
        return 'Uncertain'

class SimpleStability(Stability):
    # Keep these folder-name rules aligned with STRUCTURE_MODEL_RULES in
    # MAVISp_automatization's Snakefile.
    _pdb_id = r"[1-9][A-Z0-9]{3}"
    _model_patterns = {
        "AFDB": r"v[3-6]",
        "AF2": r"AF2",
        "AF3": r"AF3",
        "PDB": _pdb_id,
        "Mod": rf"{_pdb_id}|AFDB|AF2|AF3",
        "AlphaFill": r"v4|v6|AF3|AF2",
    }

    def _validate_folder_names(self, dataset_path):
        source, _, residue_range = os.path.basename(dataset_path).partition("_")
        def fail(path, detail):
            relative = os.path.relpath(path, self.data_dir)
            raise MAVISpMultipleError(warning=[], critical=[MAVISpCriticalError(
                f"Invalid simple-mode stability layout at {relative}. {detail}"
            )])

        if not os.path.isdir(dataset_path):
            fail(dataset_path, "Expected a dataset directory.")
        if source not in self._model_patterns:
            fail(dataset_path, f"Expected a structure source from {', '.join(self._model_patterns)}.")
        if not re.fullmatch(r"[1-9][0-9]*-[1-9][0-9]*(?:_[1-9][0-9]*-[1-9][0-9]*)*", residue_range):
            fail(dataset_path, "Expected a source followed by residue ranges, for example AFDB_10-20_30-40.")

        source_path = os.path.join(dataset_path, source)
        if list_visible_entries(dataset_path) != [source] or not os.path.isdir(source_path):
            fail(dataset_path, f"Expected exactly one inner directory named {source!r}.")

        models = list_visible_entries(source_path)
        if not models:
            fail(source_path, "Expected at least one model directory.")
        pattern = rf"model_(?:{self._model_patterns[source]})"
        for model in models:
            model_path = os.path.join(source_path, model)
            if not os.path.isdir(model_path) or re.fullmatch(pattern, model) is None:
                fail(model_path, f"Expected a model directory matching {pattern!r} for {source}.")

    def ingest(self, mutations):

        self.data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

        warnings = []

        this_error = "Stability folder has to contain only 1 dataset"
        tmp = list_visible_entries(os.path.join(self.data_dir, self.module_dir))
        if len(tmp) != 1:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])
        self._validate_folder_names(os.path.join(self.data_dir, self.module_dir, tmp[0]))

        dataset_path = os.path.join(self.data_dir, self.module_dir, tmp[0])
        residue_range = tmp[0].partition("_")[2]
        declared = (self._declared_residues(residue_range, os.path.relpath(dataset_path, self.data_dir))
                    if not self._uses_construct_numbering() else None)

        # tmp is equal to the list of methods
        tmp = list_visible_entries(dataset_path)

        # We loop over the methods
        for method in tmp:
            # all_methods is a list of all the methods (Rosetta,FoldX,RaSP) in the folder, it is defined for every method (nmr, cabsflex...), so it is reset to an empty list and we can check if there are no duplicated methods (FoldX,Rosetta).
            all_methods = []
            models = list_visible_entries(os.path.join(dataset_path, method))
            model_data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')
            model_data_list = []
            column_meta = {}
        # check that:
            # all methods are supported
            # there are no duplicated methods (possible since they are in different model dirs)
            for model in models:
                method_dirs = list_visible_entries(os.path.join(dataset_path, method, model))
                if not set(method_dirs).issubset(set(self.methods.keys())):
                    unsupported = set(method_dirs).difference(self.methods)
                    if unsupported:
                        this_error = f"Unsupported {self.name} methods: {', '.join(sorted(unsupported))}"
                        raise MAVISpMultipleError(warning=warnings,
                                                  critical=[MAVISpCriticalError(this_error)])
                all_methods.extend(method_dirs)

                if len(all_methods) != len(set(all_methods)):
                                this_error = f"Only using one single instance of any given method is supported"
                                raise MAVISpMultipleError(warning=warnings,
                                                        critical=[MAVISpCriticalError(this_error)])
            for model in models:
                method_dirs = list_visible_entries(os.path.join(dataset_path, method, model))
                for method_dir in method_dirs:
                    parser = self.methods[method_dir]
                    method_path = os.path.join(dataset_path, method, model, method_dir)
                    self._check_method_directory(method_path, warnings)
                    if isinstance(parser, (MutateXStability, RaSP)):
                        result = parser.parse(method_path, warn_missing_conformations=False)
                    else:
                        result = parser.parse(method_path)
                    model_data, model_stds, _, this_warnings = result
                    warnings += this_warnings
                    if declared is not None:
                        self._validate_residue_range(
                            method_dir, os.path.relpath(method_path, self.data_dir), model_data, declared, warnings
                        )

                    model_data.columns = [ f"Stability ({self.methods[method_dir].version}, {method}, {self.methods[method_dir].unit})" ]
                    main_col_name = model_data.columns[0]
                    column_meta[main_col_name] = { "version": self.methods[method_dir].version, "structure": method, "unit": self.methods[method_dir].unit, "std": False, }
                    model_data_list.append(model_data)

                    if model_stds is not None:
                        model_stds.columns = [ f"Stability ({self.methods[method_dir].version}, {method}, {self.methods[method_dir].unit}, st. dev.)" ]
                        std_col_name = model_stds.columns[0]
                        column_meta[std_col_name] = { "version": self.methods[method_dir].version, "structure": method, "unit": self.methods[method_dir].unit, "std": True, }
                        model_data_list.append(model_stds)

            model_data = pd.concat(model_data_list, axis=1)

            keys = [ k for k in model_data.columns if k.startswith('Stability') and not 'st. dev.' in k]

            if any(['FoldX' in k for k in keys]):
                foldx_col = [k for k in keys if 'FoldX' in k]
                assert foldx_col is not None
                foldx_header = foldx_col[0]
            else:
                foldx_header = None

            if any(['Rosetta' in k for k in keys]):
                rosetta_col = [k for k in keys if 'Rosetta' in k]
                assert rosetta_col is not None
                rosetta_header = rosetta_col[0]
            else:
                rosetta_header = None

            if any(['RaSP' in k for k in keys]):
                rasp_col = [k for k in keys if 'RaSP' in k]
                assert rasp_col is not None
                rasp_header = rasp_col[0]
            else:
                rasp_header = None

            if any(['ThermoMPNN' in k for k in keys]):
                thermompnn_col = [k for k in keys if 'ThermoMPNN' in k]
                assert thermompnn_col is not None
                thermompnn_header = thermompnn_col[0]
            else:
                thermompnn_header = None

            # Add mean of FoldX and Rosetta (Foldetta)
            foldetta_mean = None
            if foldx_header in model_data.columns and rosetta_header in model_data.columns:
                both_valid = model_data[[foldx_header, rosetta_header]].notna().all(axis=1)
                fx_meta = column_meta[foldx_header]
                r_meta = column_meta[rosetta_header]
                # Check for structure and unit mismatches
                if fx_meta["structure"] != r_meta["structure"]:
                    raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError( f"Mismatch between structure used by FoldX and Rosetta: {fx_meta} vs {r_meta}")])
                if fx_meta["unit"] != r_meta["unit"]:
                    raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError( f"Mismatch between units used by FoldX and Rosetta: {fx_meta} vs {r_meta}")])
                structure = fx_meta["structure"]
                unit = fx_meta["unit"]
                foldetta_mean = f'Stability (Foldetta from FoldX and Rosetta, {structure}, {unit})'
                model_data[foldetta_mean] = model_data[[foldx_header, rosetta_header]].mean(axis=1)
                model_data.loc[~both_valid, foldetta_mean] = pd.NA
                self._warn_missing_stability_mean(
                    warnings, model_data[[foldx_header, rosetta_header]], mutations, "Rosetta"
                )
                # Add classification column for Foldetta
            else:
                warnings.append(MAVISpWarningError("Foldetta Mean could not be calculated because FoldX or Rosetta column is missing."))

            # Add mean of FoldX and RaSP
            foldxrasp_mean = None
            if foldx_header in model_data.columns and rasp_header in model_data.columns:
                both_valid = model_data[[foldx_header, rasp_header]].notna().all(axis=1)
                fx_meta = column_meta[foldx_header]
                r_meta = column_meta[rasp_header]
                # Check for structure and unit mismatches
                if fx_meta["structure"] != r_meta["structure"]:
                    raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError( f"Mismatch between structures used by FoldX and RaSP: {fx_meta} vs {r_meta}")])
                if fx_meta["unit"] != r_meta["unit"]:
                    raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError( f"Mismatch between units used by FoldX and RaSP: {fx_meta} vs {r_meta}")])
                structure = fx_meta["structure"]
                unit = fx_meta["unit"]
                foldxrasp_mean = f'Stability (Foldetta from FoldX and RaSP, {structure}, {unit})'
                model_data[foldxrasp_mean] = model_data[[foldx_header, rasp_header]].mean(axis=1)
                model_data.loc[~both_valid, foldxrasp_mean] = pd.NA
                self._warn_missing_stability_mean(
                    warnings, model_data[[foldx_header, rasp_header]], mutations, "RaSP"
                )
                # Add classification column for FoldX-RaSP mean
            else:
                warnings.append(MAVISpWarningError("Mean of FoldX and RaSP could not be calculated because FoldX or RaSP column is missing."))

            # check if we have both FoldX and Rosetta/RaSP col
            if rosetta_header is not None and foldx_header is not None:
                model_data[f'Stability classification, {method}, (Rosetta, FoldX)'] = model_data.apply(self._generate_stability_classification, foldx_header=foldx_header, rosetta_header=rosetta_header, axis=1)
            else:
                warnings.append(MAVISpWarningError(f"Stability classification (Rosetta, FoldX) for {method} method can only be calculated if exactly one Rosetta and one MutateX datasets are available"))

            if rasp_header is not None and foldx_header is not None:
                model_data[f'Stability classification, {method}, (RaSP, FoldX)'] = model_data.apply(self._generate_stability_classification, foldx_header=foldx_header, rosetta_header=rasp_header, axis=1)
            else:
                warnings.append(MAVISpWarningError(f"Stability classification (RaSP, FoldX) for {method} method can only be calculated if exactly one RaSP and one MutateX datasets are available"))

            if thermompnn_header is not None:
                model_data[f'Stability classification, {method}, (ThermoMPNN)'] = model_data.apply(self._generate_thermompnn_stability_classification, column=thermompnn_header, axis=1)
            else:
                warnings.append(MAVISpWarningError(f"Stability classification (ThermoMPNN) for {method} could not be calculated because ThermoMPNN column is missing."))

            if foldetta_mean is not None:
                model_data[f"Stability classification, {method}, (Foldetta from FoldX and Rosetta)"] = model_data.apply(self._generate_single_stability_classification, column=foldetta_mean, axis=1)

            if foldxrasp_mean is not None:
                model_data[f"Stability classification, {method}, (Foldetta from FoldX and RaSP)"] = model_data.apply(self._generate_single_stability_classification, column=foldxrasp_mean, axis=1)

            self.data = self.data.join(model_data)

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])


class EnsembleStability(MavispMultiEnsembleModule, module_class=Stability):
    module_dir = "stability"
    name = "stability"

class LocalInteractions(MultiMethodMavispModule):
    module_dir = "local_interactions"
    name = "local_interactions"
    methods = {'foldx5'                      : MutateXBinding(version="FoldX5",
                                                              complex_status='heterodimer'),
               'rosetta_flexddg_talaris2014' : RosettaDDGPredictionBinding(version='Rosetta Talaris 2014',
                                                                           complex_status='heterodimer')}
    sas_filename = 'sasa.rsa'

    def _parse_sas(self, fname, warnings):

        try:
            rsa = pd.read_fwf(fname,
                skiprows=4, skipfooter=4, header=None, widths=[4,4,1,4,9,6,7,6,7,6,7,6,7,6],
                names = ['entry', 'rest', 'chain', 'resn', 'all_abs', 'sas_all_rel', 'sas_sc_abs',
                'sas_sc_rel', 'sas_mc_abs', 'sas_mc_rel', 'sas_np_abs', 'sas_np_rel', 'sas_ap_abs',
                'sas_ap_rel'],
                usecols = ['resn', 'sas_sc_rel']).fillna(pd.NA)
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the sasa.rsa file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        rsa['resn'] = rsa['resn'].astype("string")

        return rsa.set_index('resn')

    def ingest(self, mutations):

        warnings = []

        try:
            super().ingest(mutations)
        except MAVISpMultipleError as e:
            if len(e.critical) > 0:
                raise
            warnings += e.warning

        module_dir_files = os.listdir(os.path.join(self.data_dir, self.module_dir))

        rsa = self._parse_sas(os.path.join(self.data_dir, self.module_dir, self.sas_filename), warnings)

        self.data['res_num'] = self.data.index.str[1:-1]

        self.data = self.data.join(rsa, on='res_num')

        common_interactors = set.intersection(*[ set(m.interactors) for k, m in self.methods.items() ])
        if np.any([ len(m.interactors) != len(common_interactors) for k, m in self.methods.items()]):
            warnings.append(MAVISpWarningError("All supported methods must be available to generate the classification for a specific interactor"))

        for ci in sorted(common_interactors):
            self.data[f'Local Int. classification ({ci})'] = self.data.apply(self._generate_local_interactions_classification, axis=1, ci=ci)

        self.data = self.data.drop(columns=['res_num', 'sas_sc_rel'])

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

    def _generate_local_interactions_classification(self, row, ci, stab_co=1.0):

        colnames = [ f"{m.type} (Binding with {ci}, {m.complex_status}, {m.version}, {m.unit})" for k, m in self.methods.items() ]

        if np.any( [ pd.isna(row[h]) for h in colnames ] ):
            if row['sas_sc_rel'] >= 25.0:
                return 'Uncertain'
            return pd.NA
        if np.all( [ row[h] > stab_co for h in colnames ] ):
            return 'Destabilizing'
        if np.all( [ row[h] < (-stab_co) for h in colnames ] ):
            return 'Stabilizing'
        if np.all( [ (- stab_co) <= row[h] <= stab_co for h in colnames ] ):
            return 'Neutral'
        return 'Uncertain'

class TaccLocalInteractions(LocalInteractions):

    sas_filename = 'acc_REL.csv'

    def _parse_sas(self, sas_file, warnings):

        try:
            rsa = pd.read_csv(sas_file)
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the acc_REL.csv file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        rsa = rsa.drop(columns=['acc_std'])

        rsa = rsa.rename(columns={'residue'     : 'resn',
                                  'acc_average' : 'sas_sc_rel'})

        rsa['resn'] = rsa['resn'].astype(str)

        return rsa.set_index('resn')

class EnsembleLocalInteractions(MavispMultiEnsembleModule, module_class=TaccLocalInteractions):
    module_dir = "local_interactions"
    name = "local_interactions"

class LocalInteractionsDNA(MultiMethodMavispModule):
    module_dir = "local_interactions_DNA"
    name = "local_interactions_DNA"
    methods = {'foldx5' : MutateXDNABinding(version="FoldX5")}
    sas_filename = 'sasa.rsa'

    def _parse_sas(self, fname, warnings):

        try:
            rsa = pd.read_fwf(fname,
                skiprows=4, skipfooter=4, header=None, widths=[4,4,1,4,9,6,7,6,7,6,7,6,7,6],
                names = ['entry', 'rest', 'chain', 'resn', 'all_abs', 'sas_all_rel', 'sas_sc_abs',
                'sas_sc_rel', 'sas_mc_abs', 'sas_mc_rel', 'sas_np_abs', 'sas_np_rel', 'sas_ap_abs',
                'sas_ap_rel'],
                usecols = ['resn', 'sas_sc_rel']).fillna(pd.NA)
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the sasa.rsa file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        rsa['resn'] = rsa['resn'].astype(str)

        return rsa.set_index('resn')

    def ingest(self, mutations):

        warnings = []

        try:
            super().ingest(mutations)
        except MAVISpMultipleError as e:
            if len(e.critical) > 0:
                raise
            warnings += e.warning

        rsa = self._parse_sas(os.path.join(self.data_dir, self.module_dir, self.sas_filename), warnings)

        module_dir_files = os.listdir(os.path.join(self.data_dir, self.module_dir))

        self.data['res_num'] = self.data.index.str[1:-1]

        self.data = self.data.join(rsa, on='res_num')

        common_interactors = set.intersection(*[ set(m.interactors) for k, m in self.methods.items() ])

        for ci in sorted(common_interactors):
            self.data[f'Local Int. With DNA classification ({ci})'] = self.data.apply(self._generate_local_interactions_DNA_classification, axis=1, ci=ci)

        self.data = self.data.drop(columns=['res_num', 'sas_sc_rel'])

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

    def _generate_local_interactions_DNA_classification(self, row, ci, stab_co=1.0):

        colnames = [ f"{m.type} ({ci}, {m.complex_status}, {m.version}, {m.unit})" for k, m in self.methods.items() ]

        if np.any( [ pd.isna(row[h]) for h in colnames ] ):
            if row['sas_sc_rel'] >= 25.0:
                return 'Uncertain'
            return pd.NA
        if np.all( [ row[h] > stab_co for h in colnames ] ):
            return 'Destabilizing'
        if np.all( [ row[h] < (-stab_co) for h in colnames ] ):
            return 'Stabilizing'
        if np.all( [ (- stab_co) <= row[h] <= stab_co for h in colnames ] ):
            return 'Neutral'
        return 'Uncertain'

class TaccLocalInteractionsDNA(LocalInteractionsDNA):

    sas_filename = 'acc_REL.csv'

    def _parse_sas(self, sas_file, warnings):

        try:
            rsa = pd.read_csv(sas_file)
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the acc_REL.csv file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        rsa = rsa.drop(columns=['acc_std'])

        rsa = rsa.rename(columns={'residue'     : 'resn',
                                  'acc_average' : 'sas_sc_rel'})

        rsa['resn'] = rsa['resn'].astype(str)

        return rsa.set_index('resn')

class EnsembleLocalInteractionsDNA(MavispMultiEnsembleModule, module_class=TaccLocalInteractionsDNA):
    module_dir = "local_interactions_DNA"
    name = "local_interactions_DNA"

class LocalInteractionsHomodimer(LocalInteractions):
    module_dir = "local_interactions_homodimers"
    name = "local_interactions_homodimers"
    methods = {'foldx5'                      : MutateXBinding(version="FoldX5",
                                                              complex_status='homodimer'),
               'rosetta_flexddg_talaris2014' : RosettaDDGPredictionBinding(version='Rosetta Talaris 2014',
                                                                           complex_status='homodimer')}

class TaccLocalInteractionsHomodimer(TaccLocalInteractions):
    module_dir = "local_interactions_homodimers"
    name = "local_interactions_homodimers"
    methods = {'foldx5'                      : MutateXBinding(version="FoldX5",
                                                              complex_status='homodimer'),
               'rosetta_flexddg_talaris2014' : RosettaDDGPredictionBinding(version='Rosetta Talaris 2014',
                                                                           complex_status='homodimer')}

class EnsembleLocalInteractionsHomodimer(MavispMultiEnsembleModule, module_class=TaccLocalInteractionsHomodimer):
    module_dir = "local_interactions_homodimers"
    name = "local_interactions_homodimers"

class LongRange(MultiMethodMavispModule):

    module_dir = "long_range"
    name = "long_range"
    methods = {'allosigma2' : AlloSigma(version=2)}
    required_metadata = ('allosigma_distance_cutoff', 'allosigma_distance_mode')

class SAS(MavispModule):

    module_dir = "sas"
    name = "sas"

    def ingest(self, mutations):
        warnings = []

        sas_file = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(sas_file) != 1:
            this_error = f"multiple or no files found in {sas_file}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        sas_file = sas_file[0]

        log.info(f"parsing sas file {sas_file}")

        try:
            rsa = pd.read_fwf(os.path.join(self.data_dir, self.module_dir, sas_file),
                skiprows=4, skipfooter=4, header=None, widths=[4,4,1,4,9,6,7,6,7,6,7,6,7,6],
                names = ['entry', 'rest', 'chain', 'resn', 'all_abs', 'sas_all_rel', 'sas_sc_abs',
                'sas_sc_rel', 'sas_mc_abs', 'sas_mc_rel', 'sas_np_abs', 'sas_np_rel', 'sas_ap_abs',
                'sas_ap_rel'],
                usecols = ['resn', 'sas_sc_rel'],
                )
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the sasa.rsa file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        mut_resn = [ mut[1:-1] for mut in mutations ]
        df = pd.DataFrame({'mutation' : mutations, 'position_mutation' : mut_resn})

        rsa["resn"]= rsa["resn"].astype(str)
        rsa = rsa.set_index("resn")

        result = pd.merge(df, rsa, left_on="position_mutation", right_on="resn", how="left")
        result = result[['mutation', 'sas_sc_rel']]
        self.data = result.rename(columns={'mutation' : 'mutation',
                                           'sas_sc_rel' : 'Relative Side Chain Solvent Accessibility in wild-type'})
        self.data = self.data.set_index('mutation')

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class TaccSAS(MavispModule):

    module_dir = "sas"
    name = "sas"

    def ingest(self, mutations):
        warnings = []

        sas_file = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(sas_file) != 1:
            this_error = f"multiple or no files found in {sas_file}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        sas_file = sas_file[0]

        log.info(f"parsing sas file {sas_file}")

        try:
            rsa = pd.read_csv(os.path.join(self.data_dir, self.module_dir, sas_file))
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the sasa.rsa file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        mut_resn = [ mut[1:-1] for mut in mutations ]
        df = pd.DataFrame({'mutation' : mutations, 'position_mutation' : mut_resn})

        rsa["residue"]= rsa["residue"].astype(str)
        rsa = rsa.set_index("residue")

        result = pd.merge(df, rsa, left_on="position_mutation", right_on="residue", how="left")
        result = result[['mutation', 'acc_average', 'acc_std']]
        self.data = result.rename(columns={'mutation' : 'mutation',
                                           'acc_average' : 'Relative Side Chain Solvent Accessibility in wild-type (average)',
                                           'acc_std'     : 'Relative Side Chain Solvent Accessibility in wild-type (standard deviation)'})

        self.data = self.data.set_index('mutation')

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class EnsembleSAS(MavispMultiEnsembleModule, module_class=TaccSAS):
    module_dir = "sas"
    name = "sas"

class EFoldMine(MavispModule):

    module_dir = "efoldmine"
    name = "efoldmine"

    def ingest(self, mutations):
        warnings = []
        efoldmine_file = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(efoldmine_file) != 1:
            this_error = f"multiple or no files found in {efoldmine_file}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        efoldmine_file = efoldmine_file[0]

        log.info(f"parsing efoldmine file {efoldmine_file}")

        try:
            ef_res = pd.read_csv(os.path.join(self.data_dir, self.module_dir, efoldmine_file))
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the efoldmine file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        # Filter required columns:
        efoldmine_parsed = ef_res[['residue_index', 'earlyFolding']]
        if 'residue_index' not in ef_res.columns or 'earlyFolding' not in ef_res.columns:
            this_error = "Required columns 'residue_index' or 'earlyFolding' are missing from the file."
            raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError(this_error)])

        # Inspect early folding scores:
        try:
            pd.to_numeric(efoldmine_parsed['earlyFolding'], errors='raise')
        except ValueError:
            this_error = "Invalid or missing early folding scores in the file."
            raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError(this_error)])

        # Precompute early folding regions:
        efoldmine_scores = efoldmine_parsed['earlyFolding'].tolist()
        seq_length = len(efoldmine_scores)
        window_size = 3
        thres = 0.169

        # Initialize early_foding_regions list:
        early_folding_regions = [False] * seq_length

        # Find the residues in early folding regions:
        for i in range(seq_length - window_size + 1):
            window = efoldmine_scores[i:i + window_size]
            if all(score > thres for score in window):
                early_folding_regions[i:i + window_size] = [True] * window_size

        efoldmine_parsed['is_early_folding'] = early_folding_regions

        # Compare with mutations:
        result = []
        
        efoldmine_parsed = efoldmine_parsed.copy()
        efoldmine_parsed['mavisp_residue_index'] = efoldmine_parsed['residue_index'] + 1
        residue_counts = efoldmine_parsed['mavisp_residue_index'].value_counts().to_dict()
        efoldmine_by_residue = {row.mavisp_residue_index: row for row in efoldmine_parsed.itertuples(index=False)}
        
        for mut in mutations:
            mut_resn = int(mut[1:-1])
            row_count = residue_counts.get(mut_resn, 0)
            if row_count != 1:
                this_error = f"Expected exactly one row for residue index {mut_resn}, but found {row_count} rows."
                raise MAVISpMultipleError(warning=warnings, critical=[MAVISpCriticalError(this_error)])
            row = efoldmine_by_residue[mut_resn]
            is_early_folding = row.is_early_folding
            efoldmine_score = row.earlyFolding
            result.append((is_early_folding, efoldmine_score))

        # Create DataFrame:
        df = pd.DataFrame(result, columns=['efoldmine_is_early_folding', 'efoldmine_score'], index=mutations)
        self.data = df.rename(columns={'efoldmine_is_early_folding' : 'EFoldMine - part of early folding region',
                                       'efoldmine_score'            : 'EFoldMine score'})

class DenovoPhospho(MavispModule):
    module_dir = "denovo_phospho"
    name = "denovo_phospho"
    expected_files = ['aggregated_filtered_output.csv', 'sasa.rsa']
    sasa_fname = expected_files[1]

    def _parse_sas(self, fname):

        return pd.read_fwf(fname,
            skiprows=4, skipfooter=4, header=None, widths=[4,4,1,4,9,6,7,6,7,6,7,6,7,6],
            names = ['entry', 'rest', 'chain', 'resn', 'all_abs', 'sas_all_rel', 'sas_sc_abs',
            'sas_sc_rel', 'sas_mc_abs', 'sas_mc_rel', 'sas_np_abs', 'sas_np_rel', 'sas_ap_abs',
            'sas_ap_rel'],
            usecols = ['resn', 'sas_sc_rel'],
            index_col = 'resn')

    def ingest(self, mutations):
        warnings = []
        mf_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if not set(self.expected_files).issubset(set(mf_files)):
            this_error = f"the input files for Muts On Phospho must be named {', '.join(self.expected_files)}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # Load and process aggregated data
        try:
            aggregated_df = pd.read_csv(os.path.join(self.data_dir, self.module_dir, 'aggregated_filtered_output.csv'))
        except Exception as e:
            this_error = f"Failed to load 'aggregated_filtered_output.csv': {e}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # Parse SAS data
        try:
            sas_data = self._parse_sas(os.path.join(self.data_dir, self.module_dir, self.sasa_fname))
        except Exception as e:
            this_error = f"Failed to parse solvent accessibility data ('{self.sasa_fname}'): {e}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        try:
            # Data type alignment and merge
            sas_data = sas_data.reset_index()
            aggregated_df = pd.merge(aggregated_df, sas_data, left_on='resnum', right_on='resn', how='left')
            aggregated_df['restype_resnum_kinase'] = aggregated_df['restype'].astype(str) + aggregated_df['resnum'].astype(str) + '_' + aggregated_df['kinase'].astype(str)
        except Exception as e:
            this_error = f"Error during data preparation: {e}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        gain_of_function = defaultdict(list)
        loss_of_function = defaultdict(list)

        # Main analysis loop
        try:
            available_mutations = list(set(mutations).intersection(set(aggregated_df.columns)))

            for mutation in available_mutations:
                for index, row in aggregated_df.iterrows():
                    restype_resnum_kinase = row['restype_resnum_kinase']
                    if pd.isna(row['WT']) and not pd.isna(row[mutation]) and row['sas_sc_rel'] > 25.0:
                        gain_of_function[mutation].append(restype_resnum_kinase)
                    elif not pd.isna(row['WT']) and pd.isna(row[mutation]):
                        loss_of_function[mutation].append(restype_resnum_kinase)

        except Exception as e:
            this_error = f"Error during mutation analysis: {e}"
            raise MAVISpMultipleError(warning=warnings,
                              critical=[MAVISpCriticalError(this_error)])

        # Convert the dictionaries into DataFrames
        try:
            gain_of_function_df = pd.DataFrame(
                [(k, ','.join(v)) for k, v in gain_of_function.items()],
                columns=['mutation', 'Phosphorylation - gain of function']).set_index('mutation')
            loss_of_function_df = pd.DataFrame(
                [(k, ','.join(v)) for k, v in loss_of_function.items()],
                columns=['mutation', 'Phosphorylation - loss of function']).set_index('mutation')
            final_table = pd.DataFrame({'mutation': mutations}).set_index('mutation')
            final_table = final_table.join(loss_of_function_df, how='left').join(gain_of_function_df, how='left')
            # Add 'PTM effect by mutation' based on gain or loss of function
            final_table['Mutation predicted to add new phosphorylation site'] = final_table['Phosphorylation - gain of function'].apply(lambda x: False if pd.isna(x) else True)
            self.data = final_table
        except Exception as e:
            this_error = f"Error compiling results: {e}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings, critical=[])

class TaccDenovoPhospho(MavispModule):

    expected_files = ['acc_summary.csv',
                      'variant_site_best_netphos.csv']
    sasa_fname = 'acc_summary.csv'

    def _parse_sas(self, fname):

        sas_data = pd.read_csv(fname, usecols=['residue', 'acc_average', 'acc_std'])
        sas_data = sas_data.rename(columns={'residue': 'resn','acc_average': 'sas_sc_rel'})
        sas_data = sas_data.set_index('resn')
        return sas_data

    def _parse_netphos_best_site(self, fname, warnings):

        try:
            netphos = pd.read_csv(fname)
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the variant_site_best_netphos.csv file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        required_columns = ['variant', 'best_score', 'best_kinase']
        if not set(required_columns).issubset(netphos.columns):
            this_error = f"variant_site_best_netphos.csv must contain the columns {', '.join(required_columns)}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        netphos = netphos[required_columns].drop_duplicates(subset='variant')
        return netphos.set_index('variant').rename(columns={'best_score'  : 'NetPhos score',
                                                            'best_kinase' : 'NetPhos predicted kinase'})

    def _parse_energy_file(self, fname, column_name, warnings, netphos_variants):

        try:
            ddg = pd.read_csv(fname)
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the {os.path.basename(fname)} file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        matrix_columns = ['WT residue type', 'Residue #']
        if not set(matrix_columns).issubset(ddg.columns):
            this_error = f"{os.path.basename(fname)} must contain the columns {', '.join(matrix_columns)}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        ptm_columns = [c for c in ddg.columns if c not in ['WT residue type', 'chain ID', 'Residue #']]
        ptm_by_residue = {'S' : 's', 'T' : 'p', 'Y' : 'y'}
        records = []
        for variant in netphos_variants:
            if len(variant) < 3 or variant[1:-1] == '':
                this_error = f"NetPhos variant {variant} cannot be mapped to {os.path.basename(fname)}"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])

            ref = variant[0]
            resn = variant[1:-1]
            alt = variant[-1]
            row = ddg[(ddg['Residue #'].astype(str) == resn) & (ddg['WT residue type'] == alt)]
            if row.empty:
                this_error = f"{os.path.basename(fname)} has no entry for NetPhos residue {alt}{resn} from variant {variant} ({ref} to {alt})"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])

            if alt not in ptm_by_residue:
                this_error = f"NetPhos variant {variant} introduces {alt}, but only S, T, and Y phosphorylation energies are supported"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])

            ptm_col = ptm_by_residue[alt]
            if ptm_col not in ptm_columns:
                this_error = f"{os.path.basename(fname)} has no {ptm_col} column for NetPhos residue {alt}{resn} from variant {variant}"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])

            value = row.iloc[0][ptm_col]

            records.append((variant, value))

        return pd.DataFrame(records, columns=['mutation', column_name]).set_index('mutation')

    def _get_mutation_sas(self, mutations):

        sas_data = self._parse_sas(os.path.join(self.data_dir, self.module_dir, self.sasa_fname))
        sas_data.index = sas_data.index.astype(str)

        result = pd.DataFrame({'mutation' : mutations,
                               'resn'     : [mut[1:-1] for mut in mutations]}).set_index('mutation')
        result = result.join(sas_data, on='resn').drop(columns=['resn'])

        return result

    def _generate_free_energy_classification(self, row, column):

        return Stability._generate_single_stability_classification(self, row, column)

    def _generate_binding_free_energy_classification(self, row, column, sas_col='sas_sc_rel', stab_co=1.0):

        if pd.isna(row[column]):
            if row[sas_col] >= 25.0:
                return 'Uncertain'
            return pd.NA
        if row[column] > stab_co:
            return 'Destabilizing'
        if row[column] < (-stab_co):
            return 'Stabilizing'
        return 'Neutral'

    def ingest(self, mutations):

        warnings = []

        mf_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if not set(self.expected_files).issubset(set(mf_files)):
            this_error = f"the input files for Muts On Phospho must be named {', '.join(self.expected_files)}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        netphos = self._parse_netphos_best_site(os.path.join(self.data_dir, self.module_dir, 'variant_site_best_netphos.csv'), warnings)
        if netphos.empty:
            this_error = "variant_site_best_netphos.csv did not contain any NetPhos variants"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        netphos_mutations = [mutation for mutation in mutations if mutation in netphos.index]
        mutation_sas = self._get_mutation_sas(netphos_mutations)
        low_accessibility = (mutation_sas['sas_sc_rel'] + mutation_sas['acc_std']) < 25.0
        if low_accessibility.any():
            low_accessibility_mutations = ', '.join(mutation_sas.index[low_accessibility])
            warnings.append(MAVISpWarningError(f"Some mutations have average accessibility plus standard deviation below 25%: {low_accessibility_mutations}"))

        final_data = pd.DataFrame({'mutation': mutations}).set_index('mutation')
        final_data = final_data.join(netphos, how='left')
        final_data = final_data.join(mutation_sas, how='left')
        final_data = final_data.rename(columns={'sas_sc_rel' : 'Mutant residue SASA (%)'})
        final_data['Potential novel phosphosite found'] = final_data.index.isin(netphos.index)

        stability_fname = os.path.join(self.data_dir, self.module_dir, 'energies_stability.csv')
        stability_std_fname = os.path.join(self.data_dir, self.module_dir, 'energies_stability_std.csv')
        if os.path.exists(stability_std_fname) and not os.path.exists(stability_fname):
            this_error = "energies_stability_std.csv found but energies_stability.csv is missing"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])
        if os.path.exists(stability_fname):
            stability_col = 'Change in folding free energy with phosphorylation (kcal/mol)'
            stability_ddg = self._parse_energy_file(stability_fname,
                                                    stability_col,
                                                    warnings,
                                                    netphos_variants=netphos.index)
            stability_ddg = stability_ddg[stability_ddg.index.isin(netphos.index)]
            final_data = final_data.join(stability_ddg, how='left')
            final_data['Classification of change in folding free energy with phosphorylation'] = final_data.apply(self._generate_free_energy_classification,
                                                                                                        column=stability_col,
                                                                                                        axis=1)
            if os.path.exists(stability_std_fname):
                stability_std_col = 'Change in folding free energy with phosphorylation (kcal/mol, st. dev.)'
                stability_ddg_std = self._parse_energy_file(stability_std_fname,
                                                            stability_std_col,
                                                            warnings,
                                                            netphos_variants=netphos.index)
                stability_ddg_std = stability_ddg_std[stability_ddg_std.index.isin(netphos.index)]
                final_data = final_data.join(stability_ddg_std, how='left')
        else:
            warnings.append(MAVISpWarningError("energies_stability.csv not found - change in free energy values will not be reported"))

        binding_fname = os.path.join(self.data_dir, self.module_dir, 'energies_binding.csv')
        binding_std_fname = os.path.join(self.data_dir, self.module_dir, 'energies_binding_std.csv')
        if os.path.exists(binding_std_fname) and not os.path.exists(binding_fname):
            this_error = "energies_binding_std.csv found but energies_binding.csv is missing"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])
        if os.path.exists(binding_fname):
            binding_col = 'Change in binding free energy with phosphorylation (kcal/mol)'
            binding_ddg = self._parse_energy_file(binding_fname,
                                                  binding_col,
                                                  warnings,
                                                  netphos_variants=netphos.index)
            binding_ddg = binding_ddg[binding_ddg.index.isin(netphos.index)]
            final_data = final_data.join(binding_ddg, how='left')
            final_data['Classification of change in binding free energy with phosphorylation'] = final_data.apply(self._generate_binding_free_energy_classification,
                                                                                                                  column=binding_col,
                                                                                                                  sas_col='Mutant residue SASA (%)',
                                                                                                                  axis=1)
            if os.path.exists(binding_std_fname):
                binding_std_col = 'Change in binding free energy with phosphorylation (kcal/mol, st. dev.)'
                binding_ddg_std = self._parse_energy_file(binding_std_fname,
                                                          binding_std_col,
                                                          warnings,
                                                          netphos_variants=netphos.index)
                binding_ddg_std = binding_ddg_std[binding_ddg_std.index.isin(netphos.index)]
                final_data = final_data.join(binding_ddg_std, how='left')
        else:
            warnings.append(MAVISpWarningError("energies_binding.csv not found - change in free energy values will not be reported"))

        self.data = final_data.drop(columns=['acc_std'], errors='ignore')

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings, critical=[])

class EnsembleDenovoPhospho(MavispMultiEnsembleModule, module_class=TaccDenovoPhospho):
    module_dir = "denovo_phospho"
    name = "denovo_phospho"

class Phosphorylation(MavispModule):

    module_dir = "phosphorylation"
    name = "phosphorylation"
    expected_files = ['sasa.rsa',
                      'metatable.csv']

    sasa_fname = expected_files[0]

    allowed_ptms = ['s', 'p', 'y']
    allowed_ptm_muts = {'S' : 's',
                        'T' : 'p',
                        'Y' : 'y'}
    protein_chain = 'A'
    slim_pattern = re.compile(r'.* \((CLV|DEG|DOC|LIG|MOD|TRG)_[A-Za-z0-9_-]+\), [0-9]+-[0-9]+, (ggetELM|ELM)')

    def _assign_regulation_class(self, row):
        ref = row.name[0]
        alt = row.name[-1]
        r_a = set([ref, alt]) # set of WT and mutation residue types
        S_T = set(['S', 'T']) # set of S and T residue types
        allowed_wt_res = self.allowed_ptm_muts.keys()

        # if site is not a known phosphorylation site
        if row['phosphorylation_site'] != 'P':
            # if wt residue is S,T,Y or mutation is NOT S->T or T->S
            # return uncertain, otherwise neutral
            if ref in allowed_wt_res and not r_a == S_T:
                return 'uncertain'
            else:
                return 'neutral'

        # if site is a known phosphorylation site,
        else:
            # if S to T or T to S, return neutral
            if r_a == S_T:
                return 'neutral'

            # otherwise, cases:
                # any mutation sas < 25% or
                # any T/S to Y or
                # any Y to T/S
                # then return uncertain
            elif row['sas_sc_rel'] < 25.0 or\
            (ref in S_T and alt == 'Y') or\
            (ref == 'Y' and (alt in S_T)):
                return 'uncertain'

            # otherwise, if mutation sas >= 25% return damaging
            elif row['sas_sc_rel'] >= 25.0:
                return 'damaging'

        return '???'

    def _assign_ddg_class(self, row, ddg_col_name, stab_co=3.0, neut_co=2.0):

        if pd.isna(row[ddg_col_name]):
            return pd.NA

        if row[ddg_col_name] > stab_co:
            return 'Destabilizing'
        elif row[ddg_col_name] < (- stab_co):
            return 'Stabilizing'
        elif (- neut_co) <= row[ddg_col_name] <= neut_co:
            return 'Neutral'
        else:
            return 'Uncertain'

    def _assign_stability_class(self, row, mut_col_name, ptm_col_name):

        # if WT residue is not phosphorylatable, mutation is neutral
        if not row.name[0] in self.allowed_ptm_muts.keys():
            return 'neutral'

        # otherwise if site is not a known phosphorylation site, return NA
        elif row['phosphorylation_site'] != 'P':
            return pd.NA

        # otherwise if either classification is NA, return NA
        elif pd.isna(row[ptm_col_name]) or pd.isna(row[mut_col_name]):
            return pd.NA

        # otherwise if phosphorylation OR mut are classified as Uncertain, return Uncertain
        elif row[ptm_col_name] == 'Uncertain' or row[mut_col_name] == 'Uncertain':
            return 'uncertain'

        # otherwise, if phosphorylation and mut they are classified the same, return Neutral.
        # if they are not classified the same, return damaging
        elif row[mut_col_name] == row[ptm_col_name]:
            return 'neutral'
        else:
            return 'damaging'

        return '???'

    def _validate_elms(self, row):
        if pd.isna(row['linear_motif']):
            return True

        motifs = row['linear_motif'].split('|')
        for motif in motifs:
            if self.slim_pattern.match(motif) is None:
                return False

        return True

    def _mut_in_phospho_slim(self, row, phospho_slims):

        if pd.isna(row['linear_motif']):
            return False

        pslim_identifier = phospho_slims['ELM_Identifier'].tolist()

        slims = row['linear_motif'].split('|')
        descriptions = [ d.split(',')[0] for d in slims ]
        for desc in descriptions:
            if any(ident in desc for ident in pslim_identifier):
                return True
        return False

    def _assign_function_class(self, row, mut_col_name, ptm_col_name):

        # if WT residue is not phosphorylatable, mutation is neutral
        if not row.name[0] in self.allowed_ptm_muts.keys():
            return 'neutral'

        # otherwise if site is not a known phosphorylation site, return NA
        elif row['phosphorylation_site'] != 'P':
            return pd.NA

        # otherwise if either classification is NA, if it is phospho-motif
        # and solvent exposed, return potentially_damaging
        elif pd.isna(row[ptm_col_name]) or pd.isna(row[mut_col_name]):
            if row['site_in_slim'] and row['sas_sc_rel'] >= 25.0:
                return 'potentially_damaging'
            else:
                return 'uncertain'

        # otherwise if phosphorylation OR mut are classified as Uncertain, return Uncertain
        elif row[ptm_col_name] == 'Uncertain' or row[mut_col_name] == 'Uncertain':
            return 'uncertain'

        # otherwise, if phosphorylation and mut they are classified the same, return Neutral.
        # if they are not classified the same, return damaging
        elif row[mut_col_name] == row[ptm_col_name]:
            return 'neutral'
        else:
            return 'damaging'

        return '???'

    def _parse_sas(self, fname):

        try:
            return pd.read_fwf(fname,
                skiprows=4, skipfooter=4, header=None, widths=[4,4,1,4,9,6,7,6,7,6,7,6,7,6],
                names = ['entry', 'rest', 'chain', 'resn', 'all_abs', 'sas_all_rel', 'sas_sc_abs',
                'sas_sc_rel', 'sas_mc_abs', 'sas_mc_rel', 'sas_np_abs', 'sas_np_rel', 'sas_ap_abs',
                'sas_ap_rel'],
                usecols = ['resn', 'sas_sc_rel'],
                index_col = 'resn').fillna(pd.NA)

        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the sasa.rsa file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

    def _check_ptm_ddg(self, ptm_muts, cancer_muts, source, warnings):

        # nothing to check if there are no phosphorylation mutations
        if ptm_muts.shape[0] == 0:
            return ptm_muts

        if not set(ptm_muts['alt']).issubset(set(self.allowed_ptms)):
            warnings.append(MAVISpWarningError(f"in {source}, some of the mutations were not to {', '.join(self.allowed_ptms)}. These will be filtered out."))
            ptm_muts = ptm_muts[ptm_muts.apply(lambda r: r['alt'] in self.allowed_ptms, axis=1)]

        if not set(ptm_muts.number.unique()).issubset(set(cancer_muts.number.unique())):
            this_error = f"in {source}, some cancer mutations had no corresponding PTM mutation"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if not (ptm_muts.apply(lambda r: self.allowed_ptm_muts[r['ref']] == r['alt'], axis=1)).all():
            this_error = f"in {source}, the wild type residue and the wild type residue upon PTM didn't correspond"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        return ptm_muts

    def ingest(self, mutations):

        warnings = []

        ptm_files = os.listdir(os.path.join(self.data_dir, self.module_dir))

        if not set(self.expected_files).issubset(ptm_files):
            this_error = f"required file(s) not found"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])
        stability_energies_available = True
        try:
            ddg_stability = pd.read_csv(os.path.join(self.data_dir, self.module_dir, 'summary_stability.txt'),
                sep=r"\s+",
                header=None,
                names=['mutation', 'ddg_avg', 'ddg_std', 'ddg_min', 'ddg_max', 'idx'])
        except FileNotFoundError:
            warnings.append(MAVISpWarningError("no stability data found - changes in stability with phosphorylation will not be calculated"))
            stability_energies_available = False
            ddg_stability = pd.DataFrame(columns=['mutation', 'ddg_avg', 'ddg_std', 'ddg_min', 'ddg_max', 'idx'])
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the summary.txt file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        binding_dir = os.path.join(self.data_dir, self.module_dir, 'binding')
        ddg_bindings = {}

        if os.path.isdir(binding_dir):
            for interactor in sorted(os.listdir(binding_dir)):
                fname = os.path.join(binding_dir, interactor, 'summary_binding.txt')
                try:
                    ddg_bindings[interactor] = pd.read_csv(fname,
                        sep=r"\s+",
                        header=None,
                        names=['mutation', 'ddg_avg', 'ddg_std', 'ddg_min', 'ddg_max', 'idx'])
                except FileNotFoundError:
                    warnings.append(MAVISpWarningError(f"summary_binding.txt not found for interactor {interactor}"))
                except Exception as e:
                    this_error = f"Exception {type(e).__name__} occurred when parsing the summary_binding.txt file for interactor {interactor}. Arguments:{e.args}"
                    raise MAVISpMultipleError(warning=warnings,
                                              critical=[MAVISpCriticalError(this_error)])

        if len(ddg_bindings) == 0:
            warnings.append(MAVISpWarningError("no binding data found - changes in free energy will not be used to classify function"))

        binding_energies_available = len(ddg_bindings) > 0

        try:
            rsa_monomer = self._parse_sas(os.path.join(self.data_dir, self.module_dir, self.sasa_fname))
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the {self.sasa_fname} file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        try:
            cancermuts = pd.read_csv(os.path.join(self.data_dir, self.module_dir, 'metatable.csv'), low_memory=False)
        except:
            this_error = f"Exception {type(e).__name__} occurred when parsing the cancermuts.csv file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        # check if all the required columns are present
        required_columns = ['aa_position', 'ref_aa', 'alt_aa', 'linear_motif']
        if not set(required_columns).issubset(cancermuts.columns):
            this_error = f"input Cancermuts table doesn't have all the required columns"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # load phospho-SLiM data file
        with as_file(files(__package__).joinpath('data/phosphoSLiMs_15062023.csv')) as fname:
            phospho_slims = pd.read_csv(fname)

        # create final table
        final_table = pd.DataFrame({'mutation' : mutations})
        final_table['position'] = final_table['mutation'].str[1:-1].astype(int)
        final_table = final_table.set_index('mutation')

        # join cancermuts info
        cancermuts['mutation']  = cancermuts['ref_aa'].astype(str)\
                                + cancermuts['aa_position'].astype(str)\
                                + cancermuts['alt_aa'].astype(str)

        # remove rows with no mutation defined
        cancermuts = cancermuts[~ pd.isna(cancermuts['mutation'])]
        cancermuts = cancermuts.set_index('mutation')

        # validate found ELMs (i.e. they must have a ELM ID)
        are_elms_valid = cancermuts.apply(self._validate_elms, axis=1).all()
        if not are_elms_valid:
            warnings.append(MAVISpWarningError(f"one or more ELM entry does not contain ELM ID; PTM function will be set to NA"))


        # define whether each site is in a phospho-SLiM
        cancermuts['site_in_slim'] = cancermuts.apply(self._mut_in_phospho_slim, phospho_slims=phospho_slims, axis=1)

        # join cancermuts table to final table
        final_table = final_table.join(cancermuts)

        # join RSA data
        final_table = final_table.join(rsa_monomer, on='position')

        # generate final classification for regulation (does not need stability)
        final_table['regulation'] = final_table.apply(self._assign_regulation_class, axis=1)

        # process DDG information
        if stability_energies_available:
            ddg_stability['ref'] = ddg_stability['mutation'].str[0]
            ddg_stability['alt'] = ddg_stability['mutation'].str[-1]
            ddg_stability['number'] = ddg_stability['mutation'].str[2:-1].astype(int)
            ddg_stability['mutation'] = ddg_stability['ref'].astype(str) + ddg_stability['number'].astype(str) + ddg_stability['alt'].astype(str)

            is_ptm_stability = ddg_stability.apply(lambda r: r['alt'].islower(), axis=1)
            stability_ptm_muts    = ddg_stability[  is_ptm_stability]
            stability_cancer_muts = ddg_stability[~ is_ptm_stability]

            # check phosphorylation mutations in stability data
            stability_ptm_muts = self._check_ptm_ddg(stability_ptm_muts, stability_cancer_muts, "stability DDG summary", warnings)

            # further process DDG dataframes and join them to final table
            stability_ptm_muts = stability_ptm_muts.set_index('number')
            stability_ptm_muts = stability_ptm_muts[['ddg_avg']].rename(columns={'ddg_avg' : 'stability_ddg_ptm'})
            final_table = final_table.join(stability_ptm_muts, on='position')

            stability_cancer_muts = stability_cancer_muts[['mutation', 'ddg_avg']].rename(columns={'ddg_avg' : 'stability_ddg_mut'}).set_index('mutation')
            final_table = final_table.join(stability_cancer_muts, on='mutation')

            # calculate class for DDG values, stability and binding
            final_table['cancer_mut_stab_class'] = final_table.apply(self._assign_ddg_class, ddg_col_name='stability_ddg_mut', axis=1)
            final_table['ptm_stab_class']        = final_table.apply(self._assign_ddg_class, ddg_col_name='stability_ddg_ptm', axis=1)

            final_table['stability'] = final_table.apply(self._assign_stability_class,
                                                        mut_col_name='cancer_mut_stab_class',
                                                        ptm_col_name='ptm_stab_class',
                                                        axis=1)   
                                                      
        # binding and function: one set of columns per interactor
        cols = ['phosphorylation_site', 'site_in_slim', 'sas_sc_rel',
                'stability_ddg_ptm', 'regulation', 'stability', 'acc_rel']

        new_names = {'phosphorylation_site' : "Phosphorylation",
                     'site_in_slim'         : "is site part of phospho-SLiM",
                     'sas_sc_rel'           : "Phosphorylation site residue SASA (%)",
                     'stability_ddg_ptm'    : "Change in stability with phosphorylation (FoldX5, kcal/mol)",
                     'regulation'           : "Phosphorylation effect in regulation",
                     'stability'            : "Phosphorylation effect in stability"}

        if binding_energies_available:
            interactors = list(ddg_bindings.items())
        else:
            empty_binding = pd.DataFrame(columns=['mutation', 'ddg_avg', 'ddg_std', 'ddg_min', 'ddg_max', 'idx'])
            interactors = [(None, empty_binding)]

        for interactor, ddg_binding in interactors:

            if interactor is None:
                suffix = ''
            else:
                suffix = f'_{interactor}'

            mut_col       = f'binding_ddg_mut{suffix}'
            ptm_col       = f'binding_ddg_ptm{suffix}'
            mut_class_col = f'cancer_mut_bind_class{suffix}'
            ptm_class_col = f'ptm_bind_class{suffix}'
            function_col  = f'function{suffix}'

            ddg_binding['ref'] = ddg_binding['mutation'].str[0]
            ddg_binding['alt'] = ddg_binding['mutation'].str[-1]
            ddg_binding['number'] = ddg_binding['mutation'].str[2:-1].astype(int)
            ddg_binding['mutation'] = ddg_binding['ref'].astype(str) + ddg_binding['number'].astype(str) + ddg_binding['alt'].astype(str)

            is_ptm_binding = ddg_binding.apply(lambda r: r['alt'].islower(), axis=1)
            binding_ptm_muts    = ddg_binding[  is_ptm_binding]
            binding_cancer_muts = ddg_binding[~ is_ptm_binding]
            
            # check phosphorylation mutations in this binding file
            if interactor is not None:
                binding_ptm_muts = self._check_ptm_ddg(binding_ptm_muts, binding_cancer_muts, f"binding DDG summary for interactor {interactor}", warnings)

            binding_ptm_muts = binding_ptm_muts.set_index('number')
            binding_ptm_muts = binding_ptm_muts[['ddg_avg']].rename(columns={'ddg_avg' : ptm_col})
            final_table = final_table.join(binding_ptm_muts, on='position')

            binding_cancer_muts = binding_cancer_muts[['mutation', 'ddg_avg']].rename(columns={'ddg_avg' : mut_col}).set_index('mutation')
            final_table = final_table.join(binding_cancer_muts, on='mutation')

            final_table[mut_class_col] = final_table.apply(self._assign_ddg_class, ddg_col_name=mut_col, axis=1, stab_co=1.0, neut_co=1.0)
            final_table[ptm_class_col] = final_table.apply(self._assign_ddg_class, ddg_col_name=ptm_col, axis=1, stab_co=1.0, neut_co=1.0)

            if are_elms_valid:
                final_table[function_col] = final_table.apply(self._assign_function_class,
                                                              mut_col_name=mut_class_col,
                                                              ptm_col_name=ptm_class_col,
                                                              axis=1)
            else:
                final_table[function_col] = pd.NA

            if interactor is None:
                cols.append(function_col)
                new_names[function_col] = "Phosphorylation effect in function"
            else:
                cols.extend([mut_col, ptm_col, function_col])
                new_names[mut_col]      = f"Change in binding with mutation ({interactor}, FoldX5, kcal/mol)"
                new_names[ptm_col]      = f"Change in binding with phosphorylation ({interactor}, FoldX5, kcal/mol)"
                new_names[function_col] = f"Phosphorylation effect in function ({interactor})"

        final_table = final_table[final_table.columns.intersection(cols)]

        self.data = final_table.rename(columns=new_names)

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[])

class TaccPhosphorylation(Phosphorylation):

    expected_files = ['acc_REL.csv',
                      'metatable.csv']

    sasa_fname = expected_files[0]

    def _parse_sas(self, fname):

        return pd.read_csv(fname).set_index('residue').rename(columns={'acc_average' : 'sas_sc_rel'})

    def ingest(self, mutations):

        super().ingest(mutations)

        self.data.rename(columns = {"Phosphorylation site residue SASA (%)" : "Phosphorylation site residue SASA (%), average",
                                    "acc_std" : "Phosphorylation site residue SASA (%), standard deviation"})

class EnsemblePhosphorylation(MavispMultiEnsembleModule, module_class=TaccPhosphorylation):
    module_dir = "phosphorylation"
    name = "phosphorylation"


class Splicing(MavispModule):
    """Attach SpliceAI Lookup and Pangolin delta scores to MAVISp variants."""

    module_dir = "splicing"
    name = "splicing"
    splicing_outputs = {
        'pangolin_output.csv': (
            ('splice_loss', 'Pangolin Splice Loss Δ score'),
            ('splice_gain', 'Pangolin Splice Gain Δ score'),
        ),
        'spliceai_output.csv': (
            ('acceptor_loss', 'SpliceAI Acceptor Loss Δ score'),
            ('acceptor_gain', 'SpliceAI Acceptor Gain Δ score'),
            ('donor_loss', 'SpliceAI Donor Loss Δ score'),
            ('donor_gain', 'SpliceAI Donor Gain Δ score'),
        ),
    }

    def __init__(self, data_dir=None, *, entry_metadata=None):

        super().__init__(data_dir, entry_metadata=entry_metadata)

    def _read_splicing_output(self, source, output_columns):
        """Read one predictor output and return a Mutation/HGVSg/type score lookup."""
        try:
            data = pd.read_csv(source, dtype=str)
        except Exception as error:
            raise ValueError(
                f"Failed parsing splicing table {source}: {error}"
            ) from error

        required = {'Mutation', 'variant_coordinate', 'Δ_type', 'Δ_score'}
        missing = required.difference(data.columns)
        if missing:
            raise ValueError(
                f"{source}: missing columns {sorted(missing)}")

        accepted = {kind for kind, _ in output_columns}
        lookup = {}
        for _, row in data.iterrows():
            kind = str(row['Δ_type']).strip().casefold()
            if kind not in accepted or pd.isna(row['Δ_score']):
                continue
            if pd.isna(row['Mutation']) or pd.isna(row['variant_coordinate']):
                raise ValueError(
                    f"{source}: missing Mutation or variant_coordinate")

            score = str(row['Δ_score']).strip()
            try:
                numeric_score = float(score)
            except ValueError as error:
                raise ValueError(
                    f"{source}: invalid Δ_score {score!r}") from error

            if not pd.notna(numeric_score) or abs(numeric_score) == float('inf'):
                raise ValueError(f"{source}: non-finite Δ_score {score!r}")
            key = (
                str(row['Mutation']).strip(),
                re.sub(r'\s+', '', str(row['variant_coordinate'])),
                kind,
            )
            if key in lookup and float(lookup[key]) != numeric_score:
                raise ValueError("curate transcript predictions")
            lookup.setdefault(key, score)
        return lookup

    def _add_splicing_scores(self, dataset):
        """Match predictor scores using protein mutation and exact genomic annotation."""
        dataset = dataset.copy()
        folder = os.path.join(self.data_dir, self.module_dir)
        hgvs_column = next((column for column in ('HGVSg', 'HGVS') if column in dataset), None)

        for filename, output_columns in self.splicing_outputs.items():
            source = os.path.join(folder, filename)
            lookup = {}
            if os.path.isfile(source):
                lookup = self._read_splicing_output(source, output_columns)

            for kind, column in output_columns:
                values = []
                for mutation, row in dataset.iterrows():
                    annotations = (
                        [annotation.strip() for annotation in str(row[hgvs_column]).split(", ")]
                        if hgvs_column and pd.notna(row[hgvs_column])
                        else []
                    )
                    scores = [
                        lookup.get((str(mutation).strip(), annotation, kind))
                        for annotation in annotations
                    ]
                    if not scores or all(score is None for score in scores):
                        values.append(pd.NA)
                    else:
                        values.append(', '.join(
                            score if score is not None else 'NA' for score in scores))
                dataset[column] = values

        return dataset

    def ingest(self, mutations):
        warnings = []
        folder = os.path.join(self.data_dir, self.module_dir)

        metatable_path = os.path.join(folder, 'metatable.csv')

        if not os.path.isfile(metatable_path):
            raise MAVISpMultipleError(
                warning=warnings,
                critical=[MAVISpCriticalError(
                    f"{folder}: required file metatable.csv not found"
                )],
            )

        try:
            metatable = pd.read_csv(metatable_path)
        except Exception as error:
            raise MAVISpMultipleError(
                warning=warnings,
                critical=[MAVISpCriticalError(
                    f"Failed parsing Cancermuts metatable copy {metatable_path}: {error}"
                )],
            ) from error

        required = {'ref_aa', 'aa_position', 'alt_aa', 'genomic_mutation'}
        missing = required.difference(metatable.columns)
        if missing:
            raise MAVISpMultipleError(
                warning=warnings,
                critical=[MAVISpCriticalError(
                    f"{metatable_path}: missing columns {sorted(missing)}"
                )],
            )

        metatable = metatable.loc[metatable['alt_aa'].notna()].copy()
        metatable.index = (
            metatable['ref_aa']
            + metatable['aa_position'].astype(str)
            + metatable['alt_aa']
        )
        if metatable.index.has_duplicates:
            raise MAVISpMultipleError(
                warning=warnings,
                critical=[MAVISpCriticalError(
                    f"{metatable_path}: duplicate protein mutations"
                )],
            )

        available = [
            filename for filename in self.splicing_outputs
            if os.path.isfile(os.path.join(folder, filename))
        ]
        if not available:
            raise MAVISpMultipleError(
                warning=warnings,
                critical=[MAVISpCriticalError(
                    f"{folder}: neither expected splicing CSV is present"
                )],
            )

        for filename in self.splicing_outputs:
            if filename not in available:
                warnings.append(MAVISpWarningError(
                    f"{filename} not found; corresponding scores are NA"
                ))

        genomic_annotations = metatable[['genomic_mutation']].rename(
            columns={'genomic_mutation': 'HGVSg'}
        )
        base = genomic_annotations.reindex(mutations)

        try:
            annotated = self._add_splicing_scores(base)
        except Exception as error:
            raise MAVISpMultipleError(
                warning=warnings,
                critical=[MAVISpCriticalError(str(error))]
            ) from error

        columns = [
            column
            for outputs in self.splicing_outputs.values()
            for _, column in outputs
        ]
        self.data = annotated[columns]
        self.metadata = {'input': 'pre-filtered splicing outputs'}

        has_hgvs = base['HGVSg'].notna() & base['HGVSg'].astype(str).str.strip().ne('')
        for filename, outputs in self.splicing_outputs.items():
            if filename not in available:
                continue
            values = self.data.loc[has_hgvs, [column for _, column in outputs]]
            absent = values.isna().all(axis=1)
            incomplete = values.isna().any(axis=1)
            for column in values.columns:
                incomplete |= values[column].fillna('').astype(str).str.contains(
                    r'(?:^|,\s*)NA(?:,|$)', regex=True
                )
            missing_count = int(absent.sum())
            partial_count = int((incomplete & ~absent).sum())
            if missing_count or partial_count:
                predictor = 'Pangolin' if filename == 'pangolin_output.csv' else 'SpliceAI'
                warnings.append(MAVISpWarningError(
                    f"{predictor}: splicing annotations were missing or incomplete "
                    f"for {missing_count + partial_count} MAVISp mutations in {filename}."
                ))

        if warnings:
            raise MAVISpMultipleError(warning=warnings, critical=[])

class CancermutsTable(MavispModule):
    module_dir = "cancermuts"
    name = "cancermuts"

    def __init__(self, data_dir=None, *, entry_metadata=None):

        super().__init__(data_dir, entry_metadata=entry_metadata)

    def _process_sources(self, row):

        manual_pattern = r'Manual annotations from (.+)\..+'

        sources = row['sources'].split(',')
        for i,s in enumerate(sources):
            match = re.search(manual_pattern, s)

            if match is None:
                continue
            else:
                sources[i] = match.groups()[0]

        return ",".join(sources)

    def ingest(self, mutations):
        warnings = []

        # check that we have only one file
        cancermuts_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(cancermuts_files) != 1:
            this_error = f"multiple files found in {cancermuts_files}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        cancermuts_file = cancermuts_files[0]

        log.info(f"parsing Cancermuts file {cancermuts_file}")

        # parse cancermuts table
        try:
            cancermuts = pd.read_csv(os.path.join(self.data_dir, self.module_dir, cancermuts_file), low_memory=False)
        except:
            this_error = f"Failed parsing Cancermuts table {cancermuts_file}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # check if all the required columns are present
        required_columns = ['aa_position', 'ref_aa', 'alt_aa', 'gnomad_genome_af', 'gnomad_exome_af', 'REVEL_score', 'sources', 'genomic_mutation']
        if not set(required_columns).issubset(cancermuts.columns):
            this_error = f"input table doesn't have all the required columns"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # process table
        cancermuts = cancermuts[ ~ pd.isna(cancermuts.alt_aa)]
        cancermuts['mutation_index'] = cancermuts.ref_aa.astype(str) + cancermuts.aa_position.astype(str) + cancermuts.alt_aa.astype(str)
        cancermuts = cancermuts.set_index('mutation_index')
        cancermuts['sources'] = cancermuts.apply(self._process_sources, axis=1)

        # check if all mutations are present in the cancermuts table
        available_mutations = cancermuts.index.intersection(mutations)
        if len(available_mutations) != len(mutations):
            this_error = f"Not all the annotated mutations were found in the Cancermuts table"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # keep rows with mutations only
        cancermuts = cancermuts.loc[available_mutations]

        # check if all the mutations have a defined REVEL score
        # if np.any(pd.isna(cancermuts['REVEL_score'])):
        #     warnings.append(MAVISpWarningError("One or more mutations in the Cancermuts table don't have an associated REVEL score"))

        # filter by column and pretty rename column names

        # regular data columns - these are mandatory
        data_columns = ['genomic_mutation', 'gnomad_genome_af', 'gnomad_exome_af', 'REVEL_score', 'sources']


        # data columns from clinvar that might or might not exist
        do_clinvar_warning = False

        intermediate_cols = ["clinvar_variant_id",
                             "clinvar_classification",
                             "clinvar_condition",
                             "clinvar_review_status"]

        if all(c in cancermuts.columns for c in intermediate_cols):
            if not cancermuts[intermediate_cols].isna().all().all():
                this_error = "Deprecated ClinVar columns with non-empty content were detected in the metatable"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])
            warnings.append(MAVISpWarningError("ClinVar columns were removed as they were empty and in a currently deprecated format"))
        else:
            for col in ['clinvar_variant_id', 'clinvar_germline_classification', 'clinvar_germline_review_status', 'clinvar_oncogenicity_classification',
                        'clinvar_oncogenicity_review_status','clinvar_clinical_impact_classification', 'clinvar_clinical_impact_review_status']:
                if col in cancermuts.columns:
                    data_columns.append(col)
                else:
                    do_clinvar_warning = True
        if do_clinvar_warning:
            warnings.append(MAVISpWarningError(f"not all expected ClinVar columns found in Cancermuts; please double"
                                               "check that the ClinVar module is available (old-style entry)"))
        cancermuts = cancermuts.reindex(columns=data_columns)

        self.data = cancermuts.rename(columns={ 'genomic_mutation'       : 'HGVSg',
                                                'gnomad_genome_af'       : 'gnomAD genome allele frequency',
                                                'gnomad_exome_af'        : 'gnomAD exome allele frequency',
                                                'REVEL_score'            : 'REVEL score',
                                                'sources'                : 'Mutation sources',
                                                'clinvar_variant_id'     : 'ClinVar Variation ID',
                                                'clinvar_germline_classification' : 'ClinVar Germline Interpretation',
                                                'clinvar_germline_review_status'  : 'ClinVar Germline Review Status',
                                                'clinvar_oncogenicity_classification' : 'ClinVar Oncogenicity Interpretation',
                                                'clinvar_oncogenicity_review_status'  : 'ClinVar Oncogenicity Review Status',
                                                'clinvar_clinical_impact_classification' : 'ClinVar Clinical Impact Interpretation',
                                                'clinvar_clinical_impact_review_status'  : 'ClinVar Clinical Impact Review Status'})

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class ClinVar(MavispModule):

    module_dir = "clinvar"
    name = "clinvar"
    variants_fname = "variants_output.csv"
    mutation_pattern = re.compile(r'\(p\.([A-Z][a-z]{2}[0-9]+[A-Z][a-z]{2})\)')

    def _get_mutation_string(self, row):
        matches = self.mutation_pattern.findall(row['variant_name'])
        if len(matches) != 1:
            raise TypeError(f"processing ot variant {row['variant_id']} name failed")
        mutation = matches[0]
        try:
            mutation = three_to_one[mutation[0:3].upper()] + \
                       mutation[3:-3] + \
                       three_to_one[mutation[-3:].upper()]
        except KeyError:
            raise TypeError(f"non-standard residue name in variant {row['variant_id']}")

        return mutation

    def ingest(self, mutations):
        warnings = []

        clinvar_files = os.listdir(os.path.join(self.data_dir, self.module_dir))

        if self.variants_fname not in clinvar_files:
            this_error = f"Required file {self.variants_fname} was not found"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        try:
            clinvar_found = pd.read_csv(os.path.join(self.data_dir, self.module_dir, self.variants_fname), sep=';')
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if 'interpretation' not in clinvar_found.columns:
            this_error = f"The variants_output.csv file must contain the interpretation column"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if not ('clinvar_code' in clinvar_found.columns) ^ ('variant_id' in clinvar_found.columns):
            this_error = f"The variants_output.csv file must contain either the clinvar_code or the variant_id column"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if 'clinvar_code' in clinvar_found.columns:
            warnings.append(MAVISpWarningError(f"the input file has the old style clinvar_code column"))
            clinvar_found.rename({'clinvar_code' : 'variant_id'})

        if clinvar_found[['variant_id', 'interpretation']].isna().any().any():
            this_error = f"variant_id or interpretation columns have missing values"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if any(pd.isna(clinvar_found['condition'])):
            warnings.append(MAVISpWarningError(f"the condition column contains missing values"))

        clinvar_found = clinvar_found.drop(columns=['condition'])

        try:
            clinvar_found['mutations'] = clinvar_found.apply(self._get_mutation_string, axis=1)
        except TypeError as e:
            this_error = f"Error processing the variants file: {e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if "number_of_stars" in clinvar_found.columns:
            cols = ['variant_id', 'interpretation', 'number_of_stars']
        else:
            cols = ['variant_id', 'interpretation']
            warnings.append(MAVISpWarningError(f"the variant_output.csv file doesn't contain the number_of_stars column (ClinVar review status)"))

        clinvar_found = clinvar_found.groupby('mutations')[cols].agg(lambda x: ", ".join(x.fillna('nan').astype('string')))

        self.data = clinvar_found.rename({ 'variant_id'     : 'ClinVar Variation ID',
                                            'interpretation' : 'ClinVar Interpretation',
                                            'number_of_stars': 'ClinVar Review Status'}, axis=1)


        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class EVE(MavispModule):

    module_dir = "eve"
    name = "eve"

    def __init__(self, data_dir=None, *, entry_metadata=None):

        super().__init__(data_dir, entry_metadata=entry_metadata)

    def ingest(self, mutations):
        warnings = []

        # check that we have only one file
        eve_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(eve_files) != 1:
            this_error = f"multiple files found in {eve_files}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        eve_file = eve_files[0]

        log.info(f"parsing EVE file {eve_file}")

        # parse EVE table
        try:
            eve = pd.read_csv(os.path.join(self.data_dir, self.module_dir, eve_file))
        except:
            this_error = f"Failed parsing EVE csv file {eve_file}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # check if all the required columns are present
        required_columns = ['mutations', 'EVE_scores', 'EVE_classes_75_pct_retained']
        if not set(required_columns).issubset(eve.columns):
            this_error = f"input table doesn't have all the required columns"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # process table
        eve = eve[required_columns]
        eve = eve.set_index('mutations')

        self.data = eve.rename(columns={ 'EVE_scores' : 'EVE score',
                                         'EVE_classes_75_pct_retained' : 'EVE classification (25% Uncertain)'})

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class AlphaFoldMetadata(MavispModule):

    module_dir = "alphafold"
    name = "alphafold"

    def ingest(self, mutations):
        warnings = []

        af_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(af_files) != 1:
            this_error = f"multiple or no files found in {af_files}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        af_file = af_files[0]

        log.info(f"parsing AlphaFold metadata file {af_file}")

        try:
            afmd = pd.read_csv(os.path.join(self.data_dir, self.module_dir, af_file))
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if not set(['resnum', 'resname', 'pLDDT', 'secstruc']).issubset(set(afmd.columns)):
            this_error = f"The CSV file must contain the following columns: resnum, resname, pLDDT, secstruc"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        names = afmd['resname']
        invalid = names[~names.isin(three_to_one)].fillna('<missing>')
        if not invalid.empty:
            unknown = ', '.join(sorted(set(invalid.astype(str))))
            this_error = f"Unknown residue names in {af_file}: {unknown}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])
        afmd['resname'] = names.map(three_to_one)
        model_residues = defaultdict(set)
        for position, residue in zip(afmd['resnum'], afmd['resname']):
            model_residues[position].add(residue)

        requested_sites = {(int(mut[1:-1]), mut[0]) for mut in mutations}
        mismatches = defaultdict(set)
        for position, residue in requested_sites:
            if position in model_residues and residue not in model_residues[position]:
                mismatches[position].add(residue)

        outside = sorted({position for position, _ in requested_sites if position not in model_residues})
        if outside:
            examples = ', '.join(map(str, outside[:5]))
            warnings.append(MAVISpWarningError(
                f"{len(outside)} mutated position(s) are outside AlphaFold coverage in {af_file} "
                f"(e.g. {examples}). AlphaFold annotations are unavailable at these positions."
            ))

        if mismatches:
            examples = ', '.join(
                f"{position} (mutation list {'/'.join(sorted(mismatches[position]))}, "
                f"model {'/'.join(sorted(model_residues[position]))})"
                for position in sorted(mismatches)[:5]
            )
            this_error = (
                f"Wild-type residues disagree at {len(mismatches)} site(s) in {af_file}. "
                f"First affected sites: {examples}."
            )
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        nres = afmd.shape[0]
        afmd = afmd.iloc[np.arange(nres).repeat(len(three_to_one))]
        afmd['alt_aa'] = list(three_to_one.values()) * nres
        afmd['mutations'] = afmd['resname'].astype(str) + afmd['resnum'].astype(str) + afmd['alt_aa'].astype(str)
        afmd = afmd.set_index('mutations')
        afmd = afmd[['pLDDT', 'secstruc']]
        afmd = afmd.rename(columns={'pLDDT'    : 'AlphaFold2 model pLDDT score',
                                    'secstruc' : 'AlphaFold2 model secondary structure'})

        self.data = afmd

        if warnings:
            raise MAVISpMultipleError(warning=warnings, critical=[])

class DeMaSk(MavispModule):

    module_dir = "demask"
    name = "demask"

    def ingest(self, mutations):

        warnings = []

        demask_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(demask_files) != 1:
            this_error = f"multiple or no files found in {demask_files}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        demask_file = demask_files[0]

        log.info(f"parsing DeMaSk data file {demask_file}")

        try:
            demask = pd.read_csv(os.path.join(self.data_dir, self.module_dir, demask_file), sep=r"\s+")
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        if not set(['pos', 'WT', 'var', 'score', 'entropy', 'log2f_var', 'matrix']).issubset(set(demask.columns)):
            this_error = f"The input file doesn't have the columns expected for a DeMaSk output file"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        demask['mutations'] = demask['WT'].astype(str) + demask['pos'].astype(str) + demask['var'].astype(str)
        demask = demask[['mutations', 'score', 'entropy', 'log2f_var']]
        demask = demask.set_index('mutations')

        self.data = demask.rename(columns = {'score'     : 'DeMaSk delta fitness',
                                             'entropy'   : 'DeMaSk Shannon entropy',
                                             'log2f_var' : 'DeMaSk log2 variant frequency'})
        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class AlphaMissense(MavispModule):

    module_dir = "alphamissense"
    name = "alphamissense"

    def ingest(self, mutations):

        warnings = []

        am_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(am_files) != 1:
            this_error = f"multiple or no files found in {am_files}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        am_file = am_files[0]

        log.info(f"parsing AlphaMissense data file {am_file}")

        try:

            afm = pd.read_csv(os.path.join(self.data_dir, self.module_dir, am_file),
                             usecols=['protein_variant', 'am_pathogenicity', 'am_class'],
                             dtype={ 'protein_variant' :  'string',
                                     'am_pathogenicity' : 'float32',
                                     'am_class' :         'category' },
                             sep='\t',
                             index_col='protein_variant')
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])
        missing_mutations = set(mutations).difference(afm.index)
        if missing_mutations:
            raise MAVISpMultipleError(
                warning=warnings,
                critical=[MAVISpCriticalError(
                    "One or more requested mutations have no AlphaMissense entry. "
                    "Check that the wild-type residues and numbering match "
                    "the sequence used by AlphaMissense."
                )],
            )

        self.data = afm.rename(columns = {'am_pathogenicity'     : 'AlphaMissense pathogenicity score',
                                          'am_class'   : 'AlphaMissense classification',})

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class popEVE(MavispModule):

    module_dir = "popeve"
    name = "popeve"

    def ingest(self, mutations):

        warnings = []

        popeve_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(popeve_files) != 1:
            this_error = f"multiple or no files found in {popeve_files}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        popeve_file = popeve_files[0]

        log.info(f"parsing popEVE data file {popeve_file}")

        try:

            popeve_df = pd.read_csv(os.path.join(self.data_dir, self.module_dir, popeve_file),
                             usecols=['mutant', 'popEVE', 'gap frequency'],
                             dtype={ 'mutant' :  'string',
                                     'popEVE' : 'float32',
                                     'gap frequency' :'float32'},
                             index_col='mutant')
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        popeve_df['popEVE status'] = 'available'

        popeve_df.loc[
            popeve_df['popEVE'].isna(),
             'popEVE status'
        ] = 'not available'

        gap_filter = popeve_df['gap frequency'] >= 0.5

        popeve_df.loc[gap_filter, 'popEVE status'] = 'filtered out'
        popeve_df.loc[gap_filter, 'popEVE'] = pd.NA

        self.data = popeve_df.rename(columns = {'popEVE'     : 'popEVE score'}).drop(columns = ['gap frequency'])

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class GEMME(MavispModule):

    module_dir = "gemme"
    name = "gemme"
    accepted_filenames = ['normPred_evolCombi.txt']

    def ingest(self, mutations):

        warnings = []

        gemme_files = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(gemme_files) != 1:
            this_error = f"multiple or no files found in {gemme_files}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        gemme_file = gemme_files[0]

        if gemme_file not in self.accepted_filenames:
            this_error = f"the input file for GEMME must be named {gemme_file}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])


        log.info(f"parsing GEMME data file {gemme_file}")

        try:
            gemme = pd.read_csv(os.path.join(self.data_dir, self.module_dir, gemme_file),
                                sep=' ', index_col=None)
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # rename columns and rows as better names; first copy to reduce fragmentation and avoid warning
        gemme = gemme.copy()
        gemme = gemme.rename(columns={h:h[1:] for h in gemme.columns},
                             index={r:r.upper() for r in gemme.index})

        # melt matrix to one mutation per row
        gemme = gemme.reset_index().melt('index').rename(columns={'index':'mut', 'variable':'res', 'value':'score'})

        # calculate which residue is WT for each row (for every residue, this would
        # be the one with score 'None')
        wts = gemme.groupby('res').apply(lambda x: x[pd.isna(x['score'])]['mut'].to_list()[0], include_groups=False)
        wts.name = 'wt'

        # join WT definition on main dataframe
        gemme = gemme.join(wts, on='res')

        # reconstruct mutations in the usual format
        gemme['mutations'] = gemme['wt'].astype(str) + gemme['res'].astype(str) + gemme['mut'].astype(str)

        # drop unnecessary columns
        gemme = gemme.drop(columns=['wt', 'res', 'mut'])

        # rename for pretty
        gemme = gemme.rename(columns={'score'    : 'GEMME Score'})

        self.data = gemme.set_index('mutations')

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class FunctionalDynamics(MavispModule):

    module_dir = "functional_dynamics"
    name = "functional_dynamics"
    allowed_values = set(['uncertain', 'neutral', 'destabilizing', 'stabilizing'])

    def _parse_table(self, fname):

        df = pd.read_csv(fname, sep='\t', index_col=False)

        if len(df.columns) != 2:
            this_error = f"Functional Dynamics table must have two columns (mutations and classification)"
            raise TypeError(this_error)

        if 'mutation' not in df.columns:
            this_error = f"Functional Dynamics table must have a column named mutation"
            raise TypeError(this_error)

        df = df.set_index('mutation')

        other_col = df.columns.to_list()[0]

        if not set(df[other_col]).issubset(self.allowed_values):
            this_error = f"Functional Dynamics table must have only the following values: {', '.join(self.allowed_values)}"
            raise TypeError(this_error)

        df = df.rename(columns={other_col : f"Functional dynamics ({other_col})"})

        return df

    def ingest(self, mutations):

        warnings = []

        self.data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

        # check that we have one or more directories
        fd_dirs = sorted(os.listdir(os.path.join(self.data_dir, self.module_dir)))

        if len(fd_dirs) == 0 or not all([os.path.isdir(os.path.join(self.data_dir, self.module_dir, d)) for d in fd_dirs]):
            this_error = f"functional_dynamics directory must contain one or more subdirectory"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])
        for fd_dir in fd_dirs:

            # check that we have only one file
            fd_files = os.listdir(os.path.join(self.data_dir, self.module_dir, fd_dir))
            if len(fd_files) != 1:
                this_error = f"multiple or no files found in {fd_files}; only one expected"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])

            fd_file = fd_files[0]

            log.info(f"parsing Functional Dynamics data file {fd_file}")

            # parse functional dynamics table
            try:
                fd = self._parse_table(os.path.join(self.data_dir, self.module_dir, fd_dir, fd_file))
            except Exception as e:
                this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])

            # join this functional dynamics table to main table
            self.data = self.data.join(fd)

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class EnsembleFunctionalDynamics(MavispMultiEnsembleModule, module_class=FunctionalDynamics):
    module_dir = "functional_dynamics"
    name = "functional_dynamics"

class FunctionalSites(MavispModule):

    module_dir = "functional_sites"
    name = "functional_sites"

    accepted_filenames = [
        'cofactor_local_aggregate.txt',
        'active_site_local_aggregate.txt',
        'catalytic_residues.csv',
        'cofactor_binding.csv']

    column_headers = {
        'cofactor_local_aggregate.txt'    : 'Functional sites (cofactor)',
        'active_site_local_aggregate.txt' : 'Functional sites (active site)'}

    boolean_headers = {
        'catalytic_residues.csv' : 'Active site',
        'cofactor_binding.csv'   : 'Cofactor binding site'}

    _mut_re = re.compile(r'^(?P<ref>[ACDEFGHIKLMNPQRSTVWY])(?P<pos>[0-9]+)(?P<alt>[ACDEFGHIKLMNPQRSTVWY])$')

    _res3pos_re = re.compile(r'^(?P<aa3>[A-Za-z]{3})(?P<pos>[0-9]+)$')

    def _parse_table(self, fname):

        df = pd.read_csv(fname, index_col=False, header=None)

        if len(df.columns) != 1:
            this_error = f"Functional Sites table {fname} must have one column (mutations)"
            raise TypeError(this_error)

        df[0] = df[0].astype(str).str.strip()

        # check if each element of the column is in the format XnY, where X/Y are residue types
        # and n is an arbitrary number
        if df[0].apply(lambda x: self._mut_re.match(x) is None).any():
            this_error = (f"Functional Sites table {fname} must have mutations in the format XnY, "
                          f"where X and Y are residue types and n is an arbitrary number")
            raise TypeError(this_error)

        df = df.drop_duplicates()
        df = df.rename(columns={0: 'mutation'})
        df = df.set_index('mutation')
        df['classification'] = pd.Series(index=df.index, data='damaging')

        return df

    def _load_residue_set(self, csv_path):

        df = pd.read_csv(csv_path)
        residues = df["catalytic_residue"].astype(str).str.strip()

        out = set()

        for r in residues:
            aa3 = r[:3]
            pos = int(r[3:])
            aa1 = three_to_one_hgvsp[aa3]
            out.add((aa1, pos))

        return out

    def ingest(self, mutations):

        warnings = []

        fs_dir = os.path.join(self.data_dir, self.module_dir)
        fs_files = os.listdir(fs_dir)

        if not set(fs_files).issubset(set(self.accepted_filenames)):
            this_error = f"the input files for Functional Sites must be named {', '.join(self.accepted_filenames)}"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        out_df = pd.DataFrame({'mutations': mutations})
        out_df = out_df.set_index('mutations')

        for fs_file in sorted(fs_files):

            if fs_file in self.boolean_headers:
                continue

            log.info(f"parsing Functional Sites data file {fs_file}")

            try:
                df = self._parse_table(os.path.join(self.data_dir, self.module_dir, fs_file))
            except Exception as e:
                this_error = f"Exception {type(e).__name__} occurred when parsing the csv files. Arguments:{e.args}"
                raise MAVISpMultipleError(warning=warnings,
                                          critical=[MAVISpCriticalError(this_error)])

            # join by mutation (index)
            out_df = out_df.join(
                df.rename(columns={'classification': self.column_headers[fs_file]}),
                how='left'
            )

        cat_path = os.path.join(fs_dir, "catalytic_residues.csv")
        cof_path = os.path.join(fs_dir, "cofactor_binding.csv")

        if os.path.exists(cat_path):
            catalytic_set = self._load_residue_set(cat_path)
            out_df[self.boolean_headers['catalytic_residues.csv']] = [
                ((mm := self._mut_re.match(m)).group("ref"), int(mm.group("pos"))) in catalytic_set
                for m in out_df.index]

        if os.path.exists(cof_path):
            cofactor_set = self._load_residue_set(cof_path)
            out_df[self.boolean_headers['cofactor_binding.csv']] = [
                ((mm := self._mut_re.match(m)).group("ref"), int(mm.group("pos"))) in cofactor_set
                for m in out_df.index]

        # final: only keep functional-sites columns; fill missing with neutral
        self.data = out_df.fillna('neutral')

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings, critical=[])

class AllosigmaPSNLongRange(MavispModule):

    module_dir = "long_range"
    name = "long_range"
    method_dir = "allosigma2_psn"

    exp_files = ['allosigma_mut.txt']

    dataset_aliases = {"sub_cat": "active sites",
        "cofactor": "cofactor sites",
        "summary": "pockets and interfaces"}
    
    def _get_dataset_label(self, filename):
        
        suffix = filename.removeprefix("results_").removesuffix(".txt")
        
        suffix = self.dataset_aliases.get(suffix, suffix.replace("_", " "))
        
        return f"AlloSigMA2-PSN classification - {suffix}"
    
    def _generate_allosigma_psn_classification(self, row, ensemble_data):
        allosigma_mode = row['allosigma-mode']

        # Mutation not classified by Allosigma
        if not allosigma_mode in ['UP', 'DOWN']:
            return 'uncertain'

        if 'Variants' in ensemble_data.columns:
            muts = row['mutations']
            variant_sites = ensemble_data[ensemble_data['Variants'].str.contains(rf'\b{muts}\b', regex=True)]
        else:
            res_num = row['res_num']
            variant_sites = ensemble_data[ensemble_data['Variant_Site'].astype(str) == res_num]

        # Mutation not predicted w/ Allosigma effects
        if variant_sites.empty:
            return 'neutral'

        # Predicted Allosigma effects
        total_paths = variant_sites['Total_Paths'].max()
        if total_paths >= 1:
            # Predictions validated
            return 'damaging'
        else:
            # Predictions could not be validated
            return 'uncertain'

    def _read_file(self, file_path, columns, warnings):
        try:
            # Read the file with the specified columns
            df = pd.read_csv(file_path, sep='\t', usecols=columns)
        except Exception as e:
            this_error = f"Error while parsing file {file_path}: {e}"
            raise MAVISpMultipleError(warning=warnings,
                                            critical=[MAVISpCriticalError(this_error)])
        return df

    def ingest(self, mutations):

        warnings = []

        base_path = os.path.join(self.data_dir, self.module_dir, self.method_dir)
        psn_files = os.listdir(base_path)

        if not set(self.exp_files).issubset(set(psn_files)):
            this_error = (f"the input files for AlloSigma2-PSN must include {', '.join(self.exp_files)}, "
            f"found {', '.join(psn_files)}")
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        found_data_files = [f for f in psn_files if f.startswith("results_") and f.endswith(".txt")]

        if len(found_data_files) < 1:
            this_error = (f"no results_*.txt files were found in {base_path}; "
            f"found {', '.join(psn_files)}")
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        out_data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

        # Parsing constant input file - immutable
        simple_mode_data = self._read_file(
            file_path=os.path.join(base_path, self.exp_files[0]),
            columns=['wt_residue', 'position', 'mutated_residue', 'allosigma-mode'],
            warnings=warnings)

        for data_file in sorted(found_data_files):

            # Create copy of simple mode data for processing
            df_simple_data = simple_mode_data.copy(deep=True)

            # Parse ensemble mode data
            try:
                df_ensemble_data = self._read_file(
                    file_path=os.path.join(base_path, data_file),
                    columns=['Variant_Site', 'Variants', 'Total_Paths'],
                    warnings=warnings)
            except MAVISpMultipleError as e:
                # Retry with reduced columns (interim)
                df_ensemble_data = self._read_file(
                    file_path=os.path.join(base_path, data_file),
                    columns=['Variant_Site', 'Total_Paths'],
                    warnings=warnings)

            # Build mutations column + order columns
            df_simple_data['mutations'] = (df_simple_data['wt_residue'].astype(str) +
                df_simple_data['position'].astype(str) +
                df_simple_data['mutated_residue'].astype(str))
            df_simple_data = df_simple_data[['mutations', 'allosigma-mode']]

            # Define working copy of data
            psn = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

            # Add residue number column
            psn['res_num'] = psn.index.str[1:-1].astype(str)

            # Merge allosigma data with psn
            psn = psn.merge(df_simple_data, on='mutations', how='left')

            try:
                # Perform classification
                column_name = self._get_dataset_label(data_file)
                psn[column_name] = psn.apply(self._generate_allosigma_psn_classification, ensemble_data=df_ensemble_data, axis=1)
            except Exception as e:
                this_error = f"Exception {type(e).__name__} occurred while performing allosigma-psn classifcation."
                raise MAVISpMultipleError(warning=warnings,
                                                critical=[MAVISpCriticalError(this_error)])
            # Drop unnecessary column
            psn = psn.drop(columns=['res_num', 'allosigma-mode'])

            # Set index
            psn = psn.set_index('mutations')

            out_data = out_data.join(psn)

        self.data = out_data

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class EnsembleAllosigmaPSNLongRange(MavispMultiEnsembleModule, module_class=AllosigmaPSNLongRange):
    module_dir = "long_range"
    name = "long_range"

class ExperimentalData(MavispModule):

    module_dir = "experimental_data"
    name = "experimental_data"

    hgvsp_regexp = r"p\.[A-Z][a-z][a-z][0-9]+[A-Z][a-z][a-z]"

    def _hgvs_to_mavisp(self, hgvsp, offset):
        return f"{three_to_one_hgvsp[hgvsp[2:5]]}{int(hgvsp[5:-3]) + int(offset)}{three_to_one_hgvsp[hgvsp[-3:]]}"

    def _get_classification(self, series, thresholds, threshold_type):
        masks = []
        mask_descriptions = []

        # create a mask for every threshold we have
        for desc, thres in thresholds.items():
            if threshold_type == 'values':
                if not isinstance(thres, list):
                    mask = series == thres
                    masks.append(mask)
                    mask_descriptions.append(desc)
                else:
                    for t in thres:
                        mask = series == t
                        masks.append(mask)
                        mask_descriptions.append(desc)
            else:
                for t in thres:
                    if type(t) != list or len(t) != 2:
                        raise RuntimeError("when using threshold type ranges, classes need to be made of a list of lists, each containing two values (min, max)")
                    if not t[0] < t[1]:
                        raise RuntimeError("when using threshold type ranges, the first value (min) must be lower than the second value (max)")

                    mask = (series >= t[0]) & (series < t[1])
                    masks.append(mask)
                    mask_descriptions.append(desc)

        # check if any threshold overlap or do not cover the whole space
        all_masks = pd.concat(masks, axis=1)
        if any(all_masks.sum(axis=1) > 1):
            raise RuntimeError("one or more mutations belong to multiple classes; are your definitions overlapping?")
        if any(all_masks.sum(axis=1) < 1):
            raise RuntimeError("some mutations could not be classified - does your classification cover the whole range?")

        # generate classification
        out_series = pd.Series(index=series.index, dtype='string')

        for mask, desc in zip(masks, mask_descriptions):
            out_series[mask] = desc

        return out_series

    def ingest(self, mutations):
        warnings = []

        module_path = os.path.join(self.data_dir, self.module_dir)

        yaml_files = os.listdir(module_path)
        yaml_files = [ f for f in yaml_files if f.endswith('.yaml') ]

        if len(yaml_files) == 0:
            this_error = f"At least one metadata yaml file is required"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        all_data = pd.DataFrame({'mutations' : mutations}).set_index('mutations')

        module_metadata = []

        for yaml_file in sorted(yaml_files):
            try:
                with open(os.path.join(module_path, yaml_file)) as fh:
                    metadata = yaml.safe_load(fh)
            except Exception as e:
                this_error = f"Error parsing YAML metadata {yaml_file}: {e}"
                raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

            dd_metadata = defaultdict(lambda: str(), metadata)
            assay_metadata = {'Assay type' : dd_metadata['assay'],
                              'Class of assay' : dd_metadata['class_of_assay'],
                              'Reference' : dd_metadata['reference'],
                              'Score set ID' : dd_metadata['score_set'],
                              'Is reference peer-reviewed' : dd_metadata['peer-reviewed'],
                              'License type' : dd_metadata['license'],
                              'Columns in MAVISp' : []}

            for col in metadata['columns'].keys():

                col_metadata = metadata['columns'][col]

                if col_metadata['threshold_type'] not in ['values', 'ranges']:
                    this_error = f"Error in {yaml_file}, {col}: threshold_type can either be values or ranges"
                    raise MAVISpMultipleError(warning=warnings,
                                            critical=[MAVISpCriticalError(this_error)])
                try:
                    data = pd.read_csv(os.path.join(module_path, col_metadata['data_file']))
                except Exception as e:
                    this_error = f"Error parsing data file {col_metadata['data_file']}: {e}"
                    raise MAVISpMultipleError(warning=warnings,
                                            critical=[MAVISpCriticalError(this_error)])

                if col_metadata['mutation_format'] == 'hgvsp':
                    data = data[ ~ data[col_metadata['mutation_column']].str.endswith('=') ]
                    data = data[ ~ data[col_metadata['mutation_column']].str.endswith('Ter') ]
                    full_data_len = data.shape[0]
                    data = data[   data[col_metadata['mutation_column']].str.contains(self.hgvsp_regexp, regex=True, na=False) ]
                    if data.shape[0] != full_data_len:
                        warnings.append(MAVISpWarningError(f"{yaml_file}, {col}: rows with inconsistent HGVSp notation in mutation column were removed from the dataset"))

                    data['mutations'] = data[col_metadata['mutation_column']].apply(self._hgvs_to_mavisp, offset=col_metadata['offset'])

                elif col_metadata['mutation_format'] == 'mavisp':
                    data['mutations'] = data[col_metadata['mutation_column']]

                else:
                    this_error = f"in file {yaml_file}, mutations format should be either hgvsp or mavisp"
                    raise MAVISpMultipleError(warning=warnings,
                                              critical=[MAVISpCriticalError(this_error)])


                # check missing data
                data_na = pd.isna(data[col])
                if any(data_na):
                    warnings.append(MAVISpWarningError(f"{yaml_file}, {col}: rows with missing data removed from the dataset"))
                    data = data[~ data_na]

                data = data[['mutations', col]].set_index('mutations')

                try:
                    data[f"{col} classification"] = self._get_classification(data[col], col_metadata['thresholds'], col_metadata['threshold_type'])
                except Exception as e:
                    this_error = f"Error while generating classification for {col} in {yaml_file}: {e}"
                    raise MAVISpMultipleError(warning=warnings,
                                              critical=[MAVISpCriticalError(this_error)])

                colname = f"Experimental data ({metadata['assay']}, {col_metadata['header']})"
                classification_colname = f"Experimental data classification ({metadata['assay']}, {col_metadata['header']})"
                data = data.rename(columns={col : colname,
                                            f"{col} classification" : classification_colname})

                assay_metadata['Columns in MAVISp'].append({})
                assay_metadata['Columns in MAVISp'][-1]['Data column'] = colname
                assay_metadata['Columns in MAVISp'][-1]['Classification column'] = classification_colname
                assay_metadata['Columns in MAVISp'][-1]['Classification strategy'] = col_metadata['thresholds']

                all_data = all_data.join(data)

            module_metadata.append(assay_metadata)

        self.metadata = module_metadata

        self.data = all_data

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class TransmembraneRegions(MavispModule):

    module_dir = "transmembrane_regions"
    name = "transmembrane_regions"
    column = "In potential transmembrane region"

    @staticmethod
    def _input_error(detail):
        return MAVISpMultipleError(
            warning=[], critical=[MAVISpCriticalError(f"tm_regions.csv: {detail}")]
        )

    def ingest(self, mutations):
        folder = os.path.join(self.data_dir, self.module_dir)
        filename = os.path.join(folder, "tm_regions.csv")
        required = {"protein_name", "uniprot", "tm_helices", "tm_regions", "is_TM", "reviewed"}
        try:
            table = pd.read_csv(filename, dtype=str, keep_default_na=False)
        except (OSError, UnicodeError, pd.errors.ParserError, pd.errors.EmptyDataError) as exc:
            detail = exc.strerror if isinstance(exc, OSError) else str(exc)
            raise self._input_error(detail) from exc

        aliases = {"PROTEIN": "protein_name", "UNIPROT": "uniprot"}
        for alias, canonical in aliases.items():
            if alias in table.columns and canonical in table.columns:
                raise self._input_error(f"use either {alias} or {canonical}, not both")
        table = table.rename(columns=aliases)

        if not required.issubset(table.columns) or len(table) != 1:
            raise self._input_error(f"expected one row with columns {', '.join(sorted(required))}")
        row = table.iloc[0]
        if row["is_TM"] not in {"YES", "NO"} or row["reviewed"] not in {"YES", "NO"}:
            raise self._input_error("is_TM and reviewed must be YES or NO")

        try:
            helix_count = int(row["tm_helices"])
        except ValueError as exc:
            raise self._input_error("tm_helices must be an integer") from exc

        regions = []
        for interval in row["tm_regions"].split(";") if row["tm_regions"] else []:
            match = re.fullmatch(r"([1-9][0-9]*)-([1-9][0-9]*)", interval.strip())
            if match is None:
                raise self._input_error(f"invalid transmembrane range {interval!r}")
            start, end = map(int, match.groups())
            if start > end:
                raise self._input_error(f"invalid transmembrane range {interval!r}")
            if regions and start <= regions[-1][1]:
                raise self._input_error(
                    f"transmembrane ranges must be sorted and non-overlapping at {interval!r}"
                )
            regions.append((start, end))
        if helix_count != len(regions) or (row["is_TM"] == "YES") != bool(regions):
            raise self._input_error("tm_helices and is_TM must agree with tm_regions")

        flags = []
        for mutation in mutations:
            position = int(mutation[1:-1])
            flags.append(any(start <= position <= end for start, end in regions))
        self.data = pd.DataFrame({self.column: flags}, index=pd.Index(mutations, name="mutations"))
        self.metadata = {"reviewed": row["reviewed"]}


class Pfam(MavispModule):

    module_dir = "pfam"
    name = "pfam"

    def ingest(self, mutations):
        warnings = []

        pfam_file = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(pfam_file) != 1:
            this_error = f"multiple or no files found in {pfam_file}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        pfam_file = pfam_file[0]

        log.info(f"parsing pfam file {pfam_file}")

        try:
            pfam = pd.read_csv(os.path.join(self.data_dir, self.module_dir, pfam_file),
                               sep=';',
                               dtype={'start': int, 'end': int, 'pfam_domain': str, 'accession': str})
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the summary.csv file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        if not set(['start', 'end', 'pfam_domain', 'accession']).issubset(set(pfam.columns)):
            this_error = f"The input file doesn't have the columns expected for a Pfam output file"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # Dictionary of muts + res_numbers
        mutation_residues = {mut: int(mut[1:-1]) for mut in mutations}

        pfam_intervals = [(row.start, row.end, f"{row.pfam_domain} ({row.accession})")
            for row in pfam.itertuples(index=False)]

        # Map res_numbers to PFAM domains
        pfam_annotations = {}
        for mutation, resn in mutation_residues.items():
            matching_domains = [label for start, end, label in pfam_intervals if start <= resn <= end]
            pfam_annotations[mutation] = ", ".join(matching_domains) if matching_domains else None
        
        # Add new column to data
        self.data = pd.DataFrame.from_dict(pfam_annotations, orient='index', columns=['Pfam domain classification'])

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class TED(MavispModule):

    module_dir = "ted"
    name = "ted"

    def ingest(self, mutations):
        warnings = []

        ted_file = os.listdir(os.path.join(self.data_dir, self.module_dir))
        if len(ted_file) != 1:
            this_error = f"multiple or no files found in {ted}; only one expected"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        ted_file = ted_file[0]

        log.info(f"parsing ted file {ted_file}")

        try:
            ted = pd.read_csv(os.path.join(self.data_dir, self.module_dir, ted_file),
                               sep=',',
                               dtype={'TED_id': str, 'TED_boundaries': str, 'CATH_label': str})
        except Exception as e:
            this_error = f"Exception {type(e).__name__} occurred when parsing the summary.csv file. Arguments:{e.args}"
            raise MAVISpMultipleError(warning=warnings,
                                        critical=[MAVISpCriticalError(this_error)])

        if not set(['TED_id','TED_boundaries','CATH_label']).issubset(set(ted.columns)):
            this_error = f"The input file doesn't have the columns expected for a TED output file"
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        # Split TED_boundaries into start and end residues
        multi_boundaries = []
        for _, row in ted.iterrows():
            boundaries = str(row['TED_boundaries']).split('_')
            for b in boundaries:
                try:
                    start, end = map(int, b.split('-'))
                    multi_boundaries.append({
                        'TED_id': row['TED_id'],
                        'CATH_label': row['CATH_label'],
                        'start': start,
                        'end': end})
                except Exception as e:
                    this_error = (f"Could not parse boundary '{b}' in TED_id {row['TED_id']}: {e}")
                    raise MAVISpMultipleError(warning=warnings,
                                      critical=[MAVISpCriticalError(this_error)])

        ted_intervals = [(row['start'], row['end'], row['CATH_label']) for row in multi_boundaries]

        # Dictionary of muts + res_numbers
        mutation_residues = {mut: int(mut[1:-1]) for mut in mutations}

        # Map res_numbers to TED domains
        ted_annotations = {}
        for mutation, resn in mutation_residues.items():
            labels = []
            for start, end, cath_label in ted_intervals:
                if start <= resn <= end and not pd.isna(cath_label):
                    label = str(cath_label)
                    if label.strip() != "":
                        labels.append(label)
            if labels:
                ted_annotations[mutation] = " | ".join(labels)

        # Add new column to data
        self.data = pd.DataFrame.from_dict(ted_annotations, orient='index', columns=['TED-CATH domain classification'])

        if len(warnings) > 0:
            raise MAVISpMultipleError(warning=warnings,
                                      critical=[])

class DisulfideBridges(MavispModule):

    module_dir = "disulfide_bridges"
    name = "disulfide_bridges"

    def ingest(self, mutations):
        out_df = pd.DataFrame({'mutation': mutations}).set_index('mutation')
        module_path = os.path.join(self.data_dir, self.module_dir)
        inputs = (
            ('mutlist_disulfide_disruptions.tsv', '\t', 'Loss of disulfide bridge'),
            ('denovo_summary.csv', ',', 'Predicted de-novo disulfide bridge'),
        )
        available_files = set(os.listdir(module_path))
        if not any(filename in available_files for filename, _, _ in inputs):
            filenames = ', '.join(filename for filename, _, _ in inputs)
            raise MAVISpMultipleError(
                warning=[],
                critical=[MAVISpCriticalError(f"at least one of these files is required: {filenames}")],
            )

        for filename, separator, column in inputs:
            if filename not in available_files:
                continue

            try:
                predictions = pd.read_csv(os.path.join(module_path, filename), sep=separator)
                predictions['mutation'] = (
                    predictions['wt'].astype(str)
                    + predictions['pos'].astype(str)
                    + predictions['mut'].astype(str)
                )
                predictions = predictions.set_index('mutation')
                if filename == 'denovo_summary.csv':
                    predictions[column] = predictions['classification'].replace(
                        {'de_novo_disulfide': 'damaging'}
                    )
                else:
                    predictions[column] = 'damaging'
            except Exception as e:
                this_error = (
                    f"Exception {type(e).__name__} occurred when parsing the "
                    f"{filename} file. Arguments:{e.args}"
                )
                raise MAVISpMultipleError(
                    warning=[], critical=[MAVISpCriticalError(this_error)]
                ) from e

            out_df = out_df.join(predictions[[column]])
            out_df[column] = out_df[column].fillna('neutral')

        self.data = out_df
