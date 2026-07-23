#!/usr/bin/env python
"""Postprocess raw PartMC freezing_part output into per-ensemble iceGrowth files.

Schema v2 output files are self-contained with respect to raw-file deletion:
they embed per-species physical constants, removal records, case parameters,
the run_part.spec text and provenance attributes, and are zlib-compressed.

Expected postprocess outputs are derived from experiment_config.json
(run_options.n_ensemble), NOT from listing raw files, so completeness checks
keep working after the raw freezing_part files have been deleted.

Usage:
    process_iceGrowth.py CASE_NAME OUT_DIR
    process_iceGrowth.py --verify CASE_NAME OUT_DIR
"""

import datetime
import fnmatch
import json
import math
import os
import socket
import sys
from glob import glob
from multiprocessing import Pool

import netCDF4 as nc
import numpy as np


SCRIPT_VERSION = "2.0"
SCHEMA_VERSION = 2

REQUIRED_TIME_VARIABLES = [
    "time",
    "temperature",
    "pressure",
    "relative_humidity",
    "aero_num_conc",
    "aero_frozen",
    "aero_ice_shape_phi",
    "aero_particle_mass",
    "aero_density",
    "aero_species",
    "aero_ice_density",
    "aero_particle_weight_class",
    "aero_id",
]

# v1 variable set, frozen forever: files without an iceGrowth_schema_version
# attribute are validated against this list only, so legacy outputs whose raw
# files are already deleted keep counting as complete.
REQUIRED_OUTPUT_VARIABLES_V1 = [
    "time",
    "particles",
    "particle_ids",
    "species",
    "modes",
    "temperature",
    "pressure",
    "RH",
    "IWC",
    "LWC",
    "n_conc",
    "particle_present",
    "Dp",
    "phi",
    "frozen",
    "ice_density",
    "aero_mass",
    "aero_particle_modes",
]

# Per-species constants copied from the raw output into iceGrowth.nc
# (variable name is identical in both), as (name, units, long_name).
# The required group exists in every PartMC raw output generation and is part
# of the schema v2 validity check.
REQUIRED_SPECIES_CONSTANTS = [
    ("aero_density", "kg/m^3", "densities of aerosol species"),
    ("aero_kappa", "1", "hygroscopicity parameters (kappas) of aerosol species"),
    ("aero_molec_weight", "kg/mol", "molecular weights of aerosol species"),
]
# The optional group depends on the PartMC version that wrote the raw files:
# older builds expose ABIFM m/c per species, newer builds an INS table
# (ins_* on the ins_entry dimension). Whatever exists is copied; absence does
# not invalidate an output file.
OPTIONAL_SPECIES_CONSTANTS = [
    ("aero_abifm_m", "1", "m parameter of ABIFM"),
    ("aero_abifm_c", "1", "c parameter of ABIFM"),
]
# Ice nucleation scheme table (newer raw format; one entry per INS.dat line),
# as (name, dtype, units, long_name). All share the ins_entry dimension.
INS_TABLE_VARIABLES = [
    ("ins_species", "i", None, "1-based aero_species index for each INS entry"),
    ("ins_scheme", "i", None, "ice nucleation scheme code for each INS entry"),
    ("ins_parameter_1", "d", "1", "generic ice nucleation scheme parameter"),
    ("ins_parameter_2", "d", "1", "generic ice nucleation scheme parameter"),
    ("ins_parameter_3", "d", "1", "generic ice nucleation scheme parameter"),
    ("ins_parameter_4", "d", "1", "generic ice nucleation scheme parameter"),
    ("ins_parameter_5", "d", "1", "generic ice nucleation scheme parameter"),
]

SCHEMA_V2_EXTRA_VARIABLES = [name for name, _, _ in REQUIRED_SPECIES_CONSTANTS] + [
    "removed_time_index",
    "removed_time",
    "removed_id",
    "removed_action",
    "removed_other_id",
]

REMOVED_ACTION_DESCRIPTION = (
    "reason for particle removal: 1 (dilution), 2 (coagulation -- combined "
    "particle ID is in removed_other_id), 3 (population halving), 4 "
    "(weighting changes), 5 (extreme ice shape removal)"
)

# Raw files eligible for deletion after a verified postprocess. The first
# output frame of each ensemble is kept as a metadata safety net. The shell
# driver (loop_drop_ice_run.sh) and delete_raw_partmc_nc.sh replicate this
# rule with literal find patterns; keep the three in sync.
RAW_DELETE_GLOB = "freezing_part_0*_00*.nc"
RAW_KEEP_GLOB = "freezing_part_*_00000001.nc"

COMPRESSION_KWARGS = {"zlib": True, "complevel": 4, "shuffle": True}
COMPRESSION_DESCRIPTION = "zlib complevel=4 shuffle"


def get_positive_env_int(name, default):
    value = os.environ.get(name, str(default))
    try:
        result = int(value)
    except ValueError:
        raise ValueError(name + " must be a positive integer, got " + value + ".")
    if result < 1:
        raise ValueError(name + " must be a positive integer, got " + value + ".")
    return result


def decode_attr(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return value


def read_variable(ncf, var_name, integer_fill = 0):
    if var_name not in ncf.variables:
        raise KeyError("Missing variable " + var_name + " in " + ncf.filepath() + ".")

    data = ncf.variables[var_name][...]
    if np.ma.isMaskedArray(data):
        if np.issubdtype(ncf.variables[var_name].dtype, np.integer):
            data = data.filled(integer_fill)
        else:
            data = data.filled(np.nan)
    return np.asarray(data)


def read_scalar_float(ncf, var_name):
    return float(np.asarray(read_variable(ncf, var_name)).reshape(()))


def read_var_attrs(ncf, var_name):
    var = ncf.variables[var_name]
    attrs = {}
    for attr in var.ncattrs():
        attrs[attr] = decode_attr(var.getncattr(attr))
    return attrs


def require_h2o_index(aero_species, species_names):
    clean_names = [name.strip() for name in species_names.split(",")]
    species_name_by_index = {int(ind) - 1: name for ind, name in zip(aero_species, clean_names)}
    species_index_by_name = {name: ind for ind, name in species_name_by_index.items()}
    if "H2O" not in species_index_by_name:
        raise ValueError("Cannot compute wet/ice volume because H2O is absent from aero_species names.")
    return species_index_by_name["H2O"]


def resolve_case_output(caseName, OutDir):
    case_output = os.path.join(OutDir, caseName)
    if os.path.exists(case_output):
        return case_output
    case_output = os.path.join(OutDir, "out_" + caseName)
    if os.path.exists(case_output):
        return case_output
    raise FileNotFoundError(caseName + " couldn't be found in " + OutDir + ".")


def parse_partmc_file_name(fileName):
    base = os.path.basename(fileName)
    if not(base.endswith(".nc")):
        raise ValueError("Unexpected non-NetCDF file: " + fileName)
    stem = base[:-3]
    parts = stem.split("_")
    if len(parts) < 4:
        raise ValueError("Unexpected PartMC output filename: " + base)
    ensemble_name = parts[-2]
    try:
        time_index = int(parts[-1])
    except ValueError:
        raise ValueError("Unexpected PartMC time index in filename: " + base)
    return ensemble_name, time_index


def collect_ensemble_files(case_output):
    fileList = glob(os.path.join(case_output, "freezing_part_*.nc"))
    ensemble_files = {}
    for fileName in fileList:
        ensemble_name, time_index = parse_partmc_file_name(fileName)
        ensemble_files.setdefault(ensemble_name, []).append((time_index, fileName))

    for ensemble_name in ensemble_files:
        ensemble_files[ensemble_name].sort(key = lambda item: item[0])
        ensemble_files[ensemble_name] = [fileName for _, fileName in ensemble_files[ensemble_name]]

    return dict(sorted(ensemble_files.items()))


def count_deletable_raw_files(case_output):
    n_deletable = 0
    for fileName in glob(os.path.join(case_output, RAW_DELETE_GLOB)):
        if not fnmatch.fnmatch(os.path.basename(fileName), RAW_KEEP_GLOB):
            n_deletable += 1
    return n_deletable


def load_experiment_config(OutDir):
    config_path = os.path.join(OutDir, "experiment_config.json")
    if not os.path.exists(config_path):
        return None
    try:
        with open(config_path, "r", encoding = "utf-8") as handle:
            return json.load(handle)
    except Exception as exc:
        sys.stderr.write("WARNING: cannot read " + config_path + ": " + str(exc) + "\n")
        return None


def find_case_entry(config, caseName):
    if not isinstance(config, dict):
        return None
    for case in config.get("cases", []):
        if isinstance(case, dict) and case.get("case_name") == caseName:
            return case
    return None


def config_run_options(config):
    if not isinstance(config, dict):
        return {}
    run_options = config.get("run_options")
    if not isinstance(run_options, dict):
        return {}
    return run_options


def config_n_ensemble(config):
    n_ensemble = config_run_options(config).get("n_ensemble")
    if isinstance(n_ensemble, bool) or not isinstance(n_ensemble, int) or n_ensemble < 1:
        return None
    return n_ensemble


def parse_spec_float(spec_path, key):
    if not os.path.exists(spec_path):
        return None
    try:
        with open(spec_path, "r", encoding = "utf-8", errors = "replace") as handle:
            for line in handle:
                parts = line.split()
                if len(parts) >= 2 and parts[0] == key:
                    try:
                        return float(parts[1])
                    except ValueError:
                        return None
    except OSError:
        return None
    return None


def expected_frames_per_ensemble(case_output, case_entry):
    """Expected number of raw output frames (and iceGrowth time steps).

    Derived from t_output in the retained run_part.spec and t_max (spec,
    falling back to the case total_time parameter). Returns None if unknown.
    """
    spec_path = os.path.join(case_output, "run_part.spec")
    t_output = parse_spec_float(spec_path, "t_output")
    t_max = parse_spec_float(spec_path, "t_max")
    if t_max is None and isinstance(case_entry, dict):
        try:
            t_max = float(case_entry.get("parameters", {}).get("total_time"))
        except (TypeError, ValueError):
            t_max = None
    if t_output is None or t_max is None or t_output <= 0 or t_max < 0:
        return None
    return int(math.floor(t_max / t_output + 1.0e-9)) + 1


def expected_ensemble_names(n_ensembles):
    return ["%04d" % i_ensemble for i_ensemble in range(1, n_ensembles + 1)]


def read_sample_metadata(first_file):
    with nc.Dataset(first_file) as ncf:
        for var_name in ["aero_species", "aero_data_weight_class"]:
            if var_name not in ncf.variables:
                raise KeyError("Missing variable " + var_name + " in " + first_file + ".")
        aero_species = read_variable(ncf, "aero_species").astype(np.int32, copy = False)
        aero_species_attrs = read_var_attrs(ncf, "aero_species")
        aero_modes = read_variable(ncf, "aero_data_weight_class").astype(np.int32, copy = False)
        aero_modes_attrs = read_var_attrs(ncf, "aero_data_weight_class")

        species_constants = {}
        for var_name, _, _ in REQUIRED_SPECIES_CONSTANTS + OPTIONAL_SPECIES_CONSTANTS:
            if var_name in ncf.variables:
                species_constants[var_name] = read_variable(ncf, var_name).astype(float, copy = False)
            else:
                species_constants[var_name] = None
        for var_name, _, _ in REQUIRED_SPECIES_CONSTANTS:
            if species_constants[var_name] is None:
                raise KeyError("Missing variable " + var_name + " in " + first_file + ".")

        ins_table = {}
        for var_name, dtype, _, _ in INS_TABLE_VARIABLES:
            if var_name in ncf.variables:
                values = read_variable(ncf, var_name)
                if dtype == "i":
                    values = values.astype(np.int32, copy = False)
                else:
                    values = values.astype(float, copy = False)
                ins_table[var_name] = values

        partmc_attrs = {}
        for attr in ("source", "UUID", "history"):
            if attr in ncf.ncattrs():
                partmc_attrs[attr] = str(decode_attr(ncf.getncattr(attr)))

    return {
        "aero_species": aero_species,
        "species_name": aero_species_attrs.get("names", ""),
        "modes": aero_modes,
        "modes_name": aero_modes_attrs.get("names", ""),
        "species_constants": species_constants,
        "ins_table": ins_table,
        "partmc_attrs": partmc_attrs,
    }


def build_case_metadata(caseName, OutDir, case_output):
    """Provenance information embedded as global attributes (best effort)."""
    config = load_experiment_config(OutDir)
    case_entry = find_case_entry(config, caseName)
    run_options = config_run_options(config)

    spec_text = ""
    spec_path = os.path.join(case_output, "run_part.spec")
    if os.path.exists(spec_path):
        try:
            with open(spec_path, "r", encoding = "utf-8", errors = "replace") as handle:
                spec_text = handle.read()
        except OSError:
            spec_text = ""

    case_parameters = {}
    if isinstance(case_entry, dict) and isinstance(case_entry.get("parameters"), dict):
        case_parameters = {str(key): str(value) for key, value in case_entry["parameters"].items()}
    else:
        sys.stderr.write(
            "WARNING: case " + caseName + " not found in experiment_config.json; "
            "provenance attributes will be incomplete.\n"
        )

    exp_name = "unknown"
    if isinstance(config, dict) and isinstance(config.get("exp_name"), str):
        exp_name = config["exp_name"]

    return {
        "case_name": caseName,
        "exp_name": exp_name,
        "case_parameters": case_parameters,
        "run_options": {str(key): str(value) for key, value in run_options.items()},
        "spec_text": spec_text,
    }


def read_time_file(fileName):
    with nc.Dataset(fileName) as ncf:
        for var_name in REQUIRED_TIME_VARIABLES:
            if var_name not in ncf.variables:
                raise KeyError("Missing variable " + var_name + " in " + fileName + ".")
        result = {
            "time": read_scalar_float(ncf, "time"),
            "temperature": read_scalar_float(ncf, "temperature"),
            "pressure": read_scalar_float(ncf, "pressure"),
            "RH": read_scalar_float(ncf, "relative_humidity"),
            "n_conc": read_variable(ncf, "aero_num_conc").astype(float, copy = False),
            "frozen": read_variable(ncf, "aero_frozen").astype(np.int32, copy = False),
            "phi": read_variable(ncf, "aero_ice_shape_phi").astype(float, copy = False),
            "aero_mass": read_variable(ncf, "aero_particle_mass").astype(float, copy = False),
            "aero_density": read_variable(ncf, "aero_density").astype(float, copy = False),
            "aero_species": read_variable(ncf, "aero_species").astype(np.int32, copy = False),
            "ice_density": read_variable(ncf, "aero_ice_density").astype(float, copy = False),
            "aero_particle_modes": read_variable(ncf, "aero_particle_weight_class").astype(np.int32, copy = False),
            "aero_id": read_variable(ncf, "aero_id").astype(np.int64, copy = False),
        }

        # Removal records are only present when the run had record_removals
        # enabled; a single id==0 entry is PartMC's "no removals" placeholder.
        if "aero_removed_id" in ncf.variables:
            removed_id = read_variable(ncf, "aero_removed_id").astype(np.int64, copy = False).reshape(-1)
            removed_action = read_variable(ncf, "aero_removed_action").astype(np.int32, copy = False).reshape(-1)
            removed_other_id = read_variable(ncf, "aero_removed_other_id").astype(np.int64, copy = False).reshape(-1)
            keep = removed_id != 0
            result["removed"] = (removed_id[keep], removed_action[keep], removed_other_id[keep])
        else:
            result["removed"] = None
    return result


def compute_aero_volume(time_data, species_names):
    aero_mass = time_data["aero_mass"]
    aero_density = time_data["aero_density"]
    frozen = time_data["frozen"]
    ice_density = time_data["ice_density"]
    i_water = require_h2o_index(time_data["aero_species"], species_names)

    aero_volume = np.full(aero_mass.shape, np.nan)
    for i_spec in range(len(aero_density)):
        if i_spec == i_water:
            aero_volume[i_spec, :] = np.where(
                frozen == 1,
                aero_mass[i_spec, :] / ice_density,
                aero_mass[i_spec, :] / aero_density[i_spec],
            )
        else:
            aero_volume[i_spec, :] = aero_mass[i_spec, :] / aero_density[i_spec]
    return aero_volume, i_water


def get_aligned_particle_ids(aero_id_list):
    id_arrays = [np.asarray(aero_ids).reshape(-1) for aero_ids in aero_id_list]
    return np.unique(np.concatenate(id_arrays)).astype(np.int64, copy = False)


def align_particle_array(data_list, aero_id_list, particle_ids, particle_axis = -1, fill_value = np.nan, dtype = float):
    id_to_aligned_ind = {int(particle_id): i_part for i_part, particle_id in enumerate(particle_ids)}
    aligned_list = []

    for i_time, (data, aero_ids) in enumerate(zip(data_list, aero_id_list)):
        data = np.asarray(data)
        aero_ids = np.asarray(aero_ids).reshape(-1)
        axis = particle_axis % data.ndim

        if data.shape[axis] != len(aero_ids):
            raise ValueError(
                "Cannot align particle data at time index "
                + str(i_time)
                + ": particle axis has length "
                + str(data.shape[axis])
                + " but aero_id has length "
                + str(len(aero_ids))
                + "."
            )
        if len(np.unique(aero_ids)) != len(aero_ids):
            raise ValueError("Duplicate aero_id values found at time index " + str(i_time) + ".")

        aligned_shape = list(data.shape)
        aligned_shape[axis] = len(particle_ids)
        aligned_data = np.full(aligned_shape, fill_value, dtype = dtype)
        target_inds = np.array([id_to_aligned_ind[int(aero_id)] for aero_id in aero_ids], dtype = int)
        aligned_slices = [slice(None)] * data.ndim
        aligned_slices[axis] = target_inds
        aligned_data[tuple(aligned_slices)] = data
        aligned_list.append(aligned_data)

    return np.stack(aligned_list, axis = 0)


def weighted_particle_sum(quantity, num_conc):
    valid_weight = num_conc != 0
    contribution = np.zeros(num_conc.shape, dtype = float)
    contribution[valid_weight] = quantity[valid_weight] * num_conc[valid_weight]
    return contribution.sum(axis = 1)


def process_ensemble_files(fileList, metadata):
    time_list = []
    temperature_list = []
    pressure_list = []
    rh_list = []
    n_conc_list = []
    frozen_list = []
    phi_list = []
    ice_density_list = []
    aero_mass_list = []
    aero_volume_list = []
    aero_particle_modes_list = []
    aero_id_list = []
    removed_time_index_list = []
    removed_time_list = []
    removed_id_list = []
    removed_action_list = []
    removed_other_id_list = []
    removals_recorded = False
    i_water = None

    species_names = metadata["species_name"]
    for i_time, fileName in enumerate(fileList):
        time_data = read_time_file(fileName)
        aero_volume, i_water_now = compute_aero_volume(time_data, species_names)
        if i_water is None:
            i_water = i_water_now
        elif i_water != i_water_now:
            raise ValueError("H2O species index changed while reading " + fileName + ".")

        time_list.append(time_data["time"])
        temperature_list.append(time_data["temperature"])
        pressure_list.append(time_data["pressure"])
        rh_list.append(time_data["RH"])
        n_conc_list.append(time_data["n_conc"])
        frozen_list.append(time_data["frozen"])
        phi_list.append(time_data["phi"])
        ice_density_list.append(time_data["ice_density"])
        aero_mass_list.append(time_data["aero_mass"])
        aero_volume_list.append(aero_volume)
        aero_particle_modes_list.append(time_data["aero_particle_modes"])
        aero_id_list.append(time_data["aero_id"])

        if time_data["removed"] is not None:
            removals_recorded = True
            removed_id, removed_action, removed_other_id = time_data["removed"]
            if len(removed_id) > 0:
                removed_time_index_list.append(np.full(len(removed_id), i_time, dtype = np.int32))
                removed_time_list.append(np.full(len(removed_id), time_data["time"], dtype = float))
                removed_id_list.append(removed_id)
                removed_action_list.append(removed_action)
                removed_other_id_list.append(removed_other_id)

    particle_ids = get_aligned_particle_ids(aero_id_list)
    particle_present_source = [np.ones(len(np.asarray(aero_ids).reshape(-1)), dtype = np.int32) for aero_ids in aero_id_list]
    particle_present = align_particle_array(particle_present_source, aero_id_list, particle_ids, fill_value = 0, dtype = np.int32)
    frozen = align_particle_array(frozen_list, aero_id_list, particle_ids, fill_value = 0, dtype = np.int32)
    n_conc = align_particle_array(n_conc_list, aero_id_list, particle_ids, fill_value = 0.0)
    phi = align_particle_array(phi_list, aero_id_list, particle_ids, fill_value = np.nan)
    ice_density = align_particle_array(ice_density_list, aero_id_list, particle_ids, fill_value = np.nan)
    aero_mass = align_particle_array(aero_mass_list, aero_id_list, particle_ids, particle_axis = -1, fill_value = np.nan)
    aero_volume = align_particle_array(aero_volume_list, aero_id_list, particle_ids, particle_axis = -1, fill_value = np.nan)
    aero_particle_modes = align_particle_array(aero_particle_modes_list, aero_id_list, particle_ids, fill_value = 0, dtype = np.int32)

    IWC = weighted_particle_sum(aero_mass[:, i_water, :] * frozen, n_conc)
    LWC = weighted_particle_sum(aero_mass[:, i_water, :] * (1 - frozen), n_conc)
    Dp = (6 / np.pi * aero_volume.sum(axis = 1)) ** (1 / 3.0)

    if len(removed_id_list) > 0:
        removed_time_index = np.concatenate(removed_time_index_list)
        removed_time = np.concatenate(removed_time_list)
        removed_id = np.concatenate(removed_id_list)
        removed_action = np.concatenate(removed_action_list)
        removed_other_id = np.concatenate(removed_other_id_list)
    else:
        removed_time_index = np.zeros(0, dtype = np.int32)
        removed_time = np.zeros(0, dtype = float)
        removed_id = np.zeros(0, dtype = np.int64)
        removed_action = np.zeros(0, dtype = np.int32)
        removed_other_id = np.zeros(0, dtype = np.int64)

    return {
        "time": np.array(time_list),
        "n_conc": n_conc,
        "particle_ids": particle_ids,
        "particle_present": particle_present,
        "temperature": np.array(temperature_list),
        "pressure": np.array(pressure_list),
        "RH": np.array(rh_list),
        "IWC": IWC,
        "LWC": LWC,
        "Dp": Dp,
        "frozen": frozen,
        "phi": phi,
        "ice_density": ice_density,
        "aero_mass": aero_mass,
        "aero_species": metadata["aero_species"],
        "species_name": metadata["species_name"],
        "modes": metadata["modes"],
        "modes_name": metadata["modes_name"],
        "aero_particle_modes": aero_particle_modes,
        "species_constants": metadata["species_constants"],
        "ins_table": metadata["ins_table"],
        "partmc_attrs": metadata["partmc_attrs"],
        "removals_recorded": removals_recorded,
        "removed_time_index": removed_time_index,
        "removed_time": removed_time,
        "removed_id": removed_id,
        "removed_action": removed_action,
        "removed_other_id": removed_other_id,
    }


def read_output_schema_version(ncf):
    if "iceGrowth_schema_version" not in ncf.ncattrs():
        return 1
    try:
        return int(ncf.getncattr("iceGrowth_schema_version"))
    except (TypeError, ValueError):
        return 1


def existing_output_is_valid(fileName, expected_n_times = None):
    if not(os.path.exists(fileName)):
        return False
    try:
        with nc.Dataset(fileName) as ncf:
            for var_name in REQUIRED_OUTPUT_VARIABLES_V1:
                if var_name not in ncf.variables:
                    return False
            if read_output_schema_version(ncf) >= 2:
                for var_name in SCHEMA_V2_EXTRA_VARIABLES:
                    if var_name not in ncf.variables:
                        return False
            if len(ncf.dimensions["time"]) == 0 or len(ncf.dimensions["particles"]) == 0:
                return False
            if expected_n_times is not None and len(ncf.dimensions["time"]) != expected_n_times:
                return False
            return True
    except Exception:
        return False


def netcdf_out(fileName, results_dict, global_attrs = None):
    timeList = results_dict["time"]
    n_conc_list = results_dict["n_conc"]
    T_list = results_dict["temperature"]
    P_list = results_dict["pressure"]
    RH_list = results_dict["RH"]
    IWC_list = results_dict["IWC"]
    LWC_list = results_dict["LWC"]
    Dp = results_dict["Dp"]
    phis = results_dict["phi"]
    ice_density = results_dict["ice_density"]
    aero_mass = results_dict["aero_mass"]
    aero_species = results_dict["aero_species"]
    species_name = results_dict["species_name"]
    modes = results_dict["modes"]
    modes_name = results_dict["modes_name"]
    aero_particle_modes = results_dict["aero_particle_modes"]
    particle_ids = results_dict["particle_ids"]
    particle_present = results_dict["particle_present"]
    species_constants = results_dict["species_constants"]
    removed_time_index = results_dict["removed_time_index"]
    n_removals = len(removed_time_index)

    def create_var(ncf, name, dtype, dims, units = None, long_name = None, description = None):
        var = ncf.createVariable(name, dtype, dims, **COMPRESSION_KWARGS)
        if units is not None:
            var.units = units
        if long_name is not None:
            var.long_name = long_name
        if description is not None:
            var.description = description
        return var

    tmp_file = fileName + ".tmp." + str(os.getpid())
    if os.path.exists(tmp_file):
        os.remove(tmp_file)

    try:
        ncf = nc.Dataset(tmp_file, "w", format = "NETCDF4")
        ncf.createDimension("time", len(timeList))
        ncf.createDimension("particles", Dp.shape[1])
        ncf.createDimension("species", len(aero_species))
        ncf.createDimension("modes", len(modes))
        # A zero-length "removals" dimension is legal (created as unlimited).
        ncf.createDimension("removals", n_removals)

        create_var(ncf, "time", "f", ("time"),
                   units = "s", long_name = "time elapsed since simulation start")[:] = timeList
        create_var(ncf, "particles", "i", ("particles"),
                   long_name = "particle index in this file")[:] = np.arange(Dp.shape[1])
        create_var(ncf, "particle_ids", "i8", ("particles"),
                   long_name = "unique PartMC aerosol particle ID")[:] = particle_ids
        ncv_species = create_var(ncf, "species", "i", ("species"),
                                 long_name = "aerosol species index (names in the 'names' attribute)")
        ncv_species[:] = aero_species
        ncv_species.names = species_name
        ncv_modes = create_var(ncf, "modes", "i", ("modes"),
                               long_name = "aerosol weight class index (names in the 'names' attribute)")
        ncv_modes[:] = modes
        ncv_modes.names = modes_name
        create_var(ncf, "temperature", "f", ("time"),
                   units = "K", long_name = "air temperature")[:] = T_list
        create_var(ncf, "pressure", "f", ("time"),
                   units = "Pa", long_name = "air pressure")[:] = P_list
        create_var(ncf, "RH", "f", ("time"),
                   units = "1", long_name = "relative humidity with respect to liquid water")[:] = RH_list
        create_var(ncf, "IWC", "f", ("time"),
                   units = "kg/m^3", long_name = "ice water content (H2O mass of frozen particles)")[:] = IWC_list
        create_var(ncf, "LWC", "f", ("time"),
                   units = "kg/m^3", long_name = "liquid water content (H2O mass of unfrozen particles)")[:] = LWC_list
        create_var(ncf, "n_conc", "f", ("time", "particles"),
                   units = "m^-3", long_name = "number concentration of each computational particle")[:] = n_conc_list
        create_var(ncf, "particle_present", "i", ("time", "particles"),
                   units = "1", long_name = "1 if the particle exists in the population at this time, else 0")[:] = particle_present
        create_var(ncf, "Dp", "f", ("time", "particles"),
                   units = "m", long_name = "sphere-equivalent total (wet/ice) diameter")[:] = Dp
        create_var(ncf, "phi", "f", ("time", "particles"),
                   units = "1", long_name = "ice shape aspect ratio parameter phi")[:] = phis
        create_var(ncf, "frozen", "i", ("time", "particles"),
                   units = "1", long_name = "1 if the particle is ice, else 0")[:] = results_dict["frozen"]
        create_var(ncf, "ice_density", "f", ("time", "particles"),
                   units = "kg/m^3", long_name = "deposition ice density (-9999/NaN if not ice)")[:] = ice_density
        create_var(ncf, "aero_mass", "f", ("time", "species", "particles"),
                   units = "kg", long_name = "constituent masses of each particle")[:] = aero_mass
        create_var(ncf, "aero_particle_modes", "i", ("time", "particles"),
                   units = "1", long_name = "weight class id of each particle (names in 'modes')")[:] = aero_particle_modes

        for var_name, units, long_name in REQUIRED_SPECIES_CONSTANTS + OPTIONAL_SPECIES_CONSTANTS:
            values = species_constants.get(var_name)
            if values is None:
                continue
            create_var(ncf, var_name, "d", ("species"), units = units, long_name = long_name)[:] = values

        ins_table = results_dict["ins_table"]
        if len(ins_table) > 0:
            n_ins = len(next(iter(ins_table.values())))
            ncf.createDimension("ins_entry", n_ins)
            for var_name, dtype, units, long_name in INS_TABLE_VARIABLES:
                if var_name not in ins_table:
                    continue
                ncv = create_var(ncf, var_name, dtype, ("ins_entry"), units = units, long_name = long_name)
                if n_ins > 0:
                    ncv[:] = ins_table[var_name]

        ncv = create_var(ncf, "removed_time_index", "i", ("removals"),
                         units = "1", long_name = "time index of the snapshot recording each removal (interval end)")
        if n_removals > 0:
            ncv[:] = removed_time_index
        ncv = create_var(ncf, "removed_time", "f", ("removals"),
                         units = "s", long_name = "time of the snapshot recording each removal (interval end)")
        if n_removals > 0:
            ncv[:] = results_dict["removed_time"]
        ncv = create_var(ncf, "removed_id", "i8", ("removals"),
                         long_name = "ID of each removed particle (matches particle_ids)")
        if n_removals > 0:
            ncv[:] = results_dict["removed_id"]
        ncv = create_var(ncf, "removed_action", "i", ("removals"),
                         units = "1", long_name = "reason for particle removal",
                         description = REMOVED_ACTION_DESCRIPTION)
        if n_removals > 0:
            ncv[:] = results_dict["removed_action"]
        ncv = create_var(ncf, "removed_other_id", "i8", ("removals"),
                         long_name = "combined particle ID for coagulation removals, else 0")
        if n_removals > 0:
            ncv[:] = results_dict["removed_other_id"]

        if global_attrs:
            for attr_name, attr_value in global_attrs.items():
                ncf.setncattr(attr_name, attr_value)
        ncf.setncattr("iceGrowth_schema_version", SCHEMA_VERSION)

        ncf.close()
        os.replace(tmp_file, fileName)
    except Exception:
        try:
            ncf.close()
        except Exception:
            pass
        if os.path.exists(tmp_file):
            os.remove(tmp_file)
        raise


def output_file_for_ensemble(case_output, ensemble_name, n_ensembles):
    if n_ensembles == 1:
        return os.path.join(case_output, "iceGrowth.nc")
    return os.path.join(case_output, "iceGrowth_" + ensemble_name + ".nc")


def expected_postprocess_outputs(caseName, OutDir):
    """Expected (ensemble_name, output_file) pairs for a case.

    Derived from experiment_config.json run_options.n_ensemble when available
    so the expectation stays correct after raw files are deleted; falls back
    to listing raw files only when no config is present.
    """
    case_output = resolve_case_output(caseName, OutDir)
    n_ensemble = config_n_ensemble(load_experiment_config(OutDir))
    if n_ensemble is not None:
        return [
            (ensemble_name, output_file_for_ensemble(case_output, ensemble_name, n_ensemble))
            for ensemble_name in expected_ensemble_names(n_ensemble)
        ]

    ensemble_files = collect_ensemble_files(case_output)
    if len(ensemble_files) == 0:
        raise FileNotFoundError("No freezing_part ensemble files found in " + case_output + ".")

    outputs = []
    n_ensembles = len(ensemble_files)
    for ensemble_name in ensemble_files:
        output_file = output_file_for_ensemble(case_output, ensemble_name, n_ensembles)
        outputs.append((ensemble_name, output_file))
    return outputs


def postprocess_output_status(caseName, OutDir):
    try:
        outputs = expected_postprocess_outputs(caseName, OutDir)
        case_output = resolve_case_output(caseName, OutDir)
        case_entry = find_case_entry(load_experiment_config(OutDir), caseName)
        expected_n_times = expected_frames_per_ensemble(case_output, case_entry)
    except Exception as exc:
        return {
            "complete": False,
            "reason": str(exc),
            "outputs": [],
        }

    invalid_outputs = []
    output_status = []
    for ensemble_name, output_file in outputs:
        valid = existing_output_is_valid(output_file, expected_n_times = expected_n_times)
        output_status.append({
            "ensemble_name": ensemble_name,
            "output_file": output_file,
            "valid": valid,
        })
        if not(valid):
            invalid_outputs.append(output_file)

    if len(invalid_outputs) == 0:
        return {
            "complete": True,
            "reason": "all expected postprocess outputs are valid",
            "outputs": output_status,
        }

    return {
        "complete": False,
        "reason": "%d invalid or missing postprocess output(s)" % len(invalid_outputs),
        "outputs": output_status,
    }


def raw_pipeline_status(caseName, OutDir):
    """Raw-file view of a case, used by the driver's restart state machine."""
    case_output = resolve_case_output(caseName, OutDir)
    config = load_experiment_config(OutDir)
    n_ensemble = config_n_ensemble(config)
    case_entry = find_case_entry(config, caseName)
    n_frames = expected_frames_per_ensemble(case_output, case_entry)
    ensemble_files = collect_ensemble_files(case_output)

    complete, reason = raw_files_complete(ensemble_files, n_ensemble, n_frames)
    return {
        "raw_complete_for_postprocess": complete,
        "reason": reason,
        "n_deletable": count_deletable_raw_files(case_output),
    }


def raw_files_complete(ensemble_files, n_ensemble, n_frames):
    if len(ensemble_files) == 0:
        return False, "no raw freezing_part files"

    if n_ensemble is not None:
        if sorted(ensemble_files) != expected_ensemble_names(n_ensemble):
            return False, (
                "raw ensembles %s do not match the %d ensembles expected from "
                "experiment_config.json" % (sorted(ensemble_files), n_ensemble)
            )

    counts = set()
    for ensemble_name, fileList in ensemble_files.items():
        indices = [parse_partmc_file_name(fileName)[1] for fileName in fileList]
        if n_frames is not None:
            if indices != list(range(1, n_frames + 1)):
                return False, (
                    "ensemble %s raw files are not the contiguous set 1..%d"
                    % (ensemble_name, n_frames)
                )
        else:
            if indices != list(range(1, len(indices) + 1)):
                return False, "ensemble %s raw file indices are not contiguous from 1" % ensemble_name
            counts.add(len(indices))

    if n_frames is None and len(counts) > 1:
        return False, "raw ensembles have differing file counts: %s" % sorted(counts)
    return True, "raw file set is complete"


def cleanup_stale_tmp_files(case_output):
    for tmp_file in glob(os.path.join(case_output, "iceGrowth*.nc.tmp.*")):
        try:
            os.remove(tmp_file)
            print("Removed stale temporary file " + tmp_file + ".")
        except OSError:
            pass


def process_and_write_ensemble(args):
    caseName, ensemble_name, fileList, metadata, output_file, overwrite, expected_n_times, case_meta = args
    if not(overwrite) and existing_output_is_valid(output_file, expected_n_times = expected_n_times):
        print("Skipping existing valid output " + output_file + ".")
        return

    print("Processing ensemble " + ensemble_name + " for case " + caseName + "...")
    results_dict = process_ensemble_files(fileList, metadata)

    time_indices = [parse_partmc_file_name(fileName)[1] for fileName in fileList]
    global_attrs = {
        "case_name": case_meta["case_name"],
        "exp_name": case_meta["exp_name"],
        "ensemble_name": ensemble_name,
        "case_parameters_json": json.dumps(case_meta["case_parameters"], sort_keys = True),
        "run_options_json": json.dumps(case_meta["run_options"], sort_keys = True),
        "run_part_spec_text": case_meta["spec_text"],
        "removals_recorded": int(results_dict["removals_recorded"]),
        "n_raw_files": len(fileList),
        "raw_time_index_range": "%d..%d" % (min(time_indices), max(time_indices)),
        "processing_script": os.path.basename(__file__),
        "processing_script_version": SCRIPT_VERSION,
        "processing_time_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "processing_hostname": socket.gethostname(),
        "compression": COMPRESSION_DESCRIPTION,
    }
    for param_name, param_value in case_meta["case_parameters"].items():
        global_attrs["param_" + param_name] = param_value
    for attr_name, attr_value in results_dict["partmc_attrs"].items():
        global_attrs["partmc_" + attr_name] = attr_value

    netcdf_out(output_file, results_dict, global_attrs = global_attrs)


def run_verify(caseName, OutDir):
    status = postprocess_output_status(caseName, OutDir)
    for output in status["outputs"]:
        print(
            "%s: %s"
            % (output["output_file"], "valid" if output["valid"] else "INVALID or missing")
        )
    if status["complete"]:
        print("VERIFY OK: " + status["reason"])
        return 0
    print("VERIFY FAILED: " + status["reason"])
    return 1


def main(argv):
    args = list(argv[1:])
    verify_only = False
    if len(args) > 0 and args[0] == "--verify":
        verify_only = True
        args = args[1:]

    if len(args) != 2:
        sys.stderr.write("Usage: " + argv[0] + " [--verify] CASE_NAME OUT_DIR\n")
        return 2

    caseName = args[0]
    OutDir = args[1]

    if verify_only:
        return run_verify(caseName, OutDir)

    overwrite = os.environ.get("PROCESS_OVERWRITE", "0") == "1"
    ensemble_cores = get_positive_env_int("PROCESS_ENSEMBLE_CORES", 1)

    case_output = resolve_case_output(caseName, OutDir)
    cleanup_stale_tmp_files(case_output)

    config = load_experiment_config(OutDir)
    n_ensemble = config_n_ensemble(config)
    case_entry = find_case_entry(config, caseName)
    expected_n_times = expected_frames_per_ensemble(case_output, case_entry)

    status = postprocess_output_status(caseName, OutDir)
    if status["complete"] and not(overwrite):
        print("All expected postprocess outputs are already valid; nothing to do.")
        return 0

    ensemble_files = collect_ensemble_files(case_output)
    if len(ensemble_files) == 0:
        raise FileNotFoundError(
            "No freezing_part ensemble files found in " + case_output
            + " and postprocess outputs are incomplete (" + status["reason"]
            + "); rerun the case with RunMode=restart."
        )

    raw_complete, raw_reason = raw_files_complete(ensemble_files, n_ensemble, expected_n_times)
    if not(raw_complete):
        raise RuntimeError(
            "Raw file set in " + case_output + " is incomplete (" + raw_reason
            + ") and postprocess outputs are incomplete (" + status["reason"]
            + "); rerun the case with RunMode=restart."
        )

    first_file = next(iter(ensemble_files.values()))[0]
    metadata = read_sample_metadata(first_file)
    case_meta = build_case_metadata(caseName, OutDir, case_output)
    n_output_ensembles = n_ensemble if n_ensemble is not None else len(ensemble_files)
    tasks = []
    for ensemble_name, fileList in ensemble_files.items():
        output_file = output_file_for_ensemble(case_output, ensemble_name, n_output_ensembles)
        tasks.append((caseName, ensemble_name, fileList, metadata, output_file, overwrite, expected_n_times, case_meta))

    workers = min(ensemble_cores, len(tasks))
    if workers == 1:
        for task in tasks:
            process_and_write_ensemble(task)
    else:
        with Pool(processes = workers) as pool:
            pool.map(process_and_write_ensemble, tasks)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
