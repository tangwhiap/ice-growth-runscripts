#!/usr/bin/env python

import os
import sys
from glob import glob
from multiprocessing import Pool

import netCDF4 as nc
import numpy as np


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

REQUIRED_OUTPUT_VARIABLES = [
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


def read_sample_metadata(first_file):
    with nc.Dataset(first_file) as ncf:
        for var_name in ["aero_species", "aero_data_weight_class"]:
            if var_name not in ncf.variables:
                raise KeyError("Missing variable " + var_name + " in " + first_file + ".")
        aero_species = read_variable(ncf, "aero_species").astype(np.int32, copy = False)
        aero_species_attrs = read_var_attrs(ncf, "aero_species")
        aero_modes = read_variable(ncf, "aero_data_weight_class").astype(np.int32, copy = False)
        aero_modes_attrs = read_var_attrs(ncf, "aero_data_weight_class")

    return {
        "aero_species": aero_species,
        "species_name": aero_species_attrs.get("names", ""),
        "modes": aero_modes,
        "modes_name": aero_modes_attrs.get("names", ""),
    }


def read_time_file(fileName):
    with nc.Dataset(fileName) as ncf:
        for var_name in REQUIRED_TIME_VARIABLES:
            if var_name not in ncf.variables:
                raise KeyError("Missing variable " + var_name + " in " + fileName + ".")
        return {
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
    i_water = None

    species_names = metadata["species_name"]
    for fileName in fileList:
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
    }


def existing_output_is_valid(fileName):
    if not(os.path.exists(fileName)):
        return False
    try:
        with nc.Dataset(fileName) as ncf:
            for var_name in REQUIRED_OUTPUT_VARIABLES:
                if var_name not in ncf.variables:
                    return False
            return len(ncf.dimensions["time"]) > 0 and len(ncf.dimensions["particles"]) > 0
    except Exception:
        return False


def netcdf_out(fileName, results_dict):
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

    tmp_file = fileName + ".tmp." + str(os.getpid())
    if os.path.exists(tmp_file):
        os.remove(tmp_file)

    try:
        ncf = nc.Dataset(tmp_file, "w", format = "NETCDF4")
        ncf.createDimension("time", len(timeList))
        ncf.createDimension("particles", Dp.shape[1])
        ncf.createDimension("species", len(aero_species))
        ncf.createDimension("modes", len(modes))
        ncf.createVariable("time", "f", ("time"))[:] = timeList
        ncf.createVariable("particles", "i", ("particles"))[:] = np.arange(Dp.shape[1])
        ncf.createVariable("particle_ids", "i8", ("particles"))[:] = particle_ids
        ncv_species = ncf.createVariable("species", "i", ("species"))
        ncv_species[:] = aero_species
        ncv_species.names = species_name
        ncv_modes = ncf.createVariable("modes", "i", ("modes"))
        ncv_modes[:] = modes
        ncv_modes.names = modes_name
        ncf.createVariable("temperature", "f", ("time"))[:] = T_list
        ncf.createVariable("pressure", "f", ("time"))[:] = P_list
        ncf.createVariable("RH", "f", ("time"))[:] = RH_list
        ncf.createVariable("IWC", "f", ("time"))[:] = IWC_list
        ncf.createVariable("LWC", "f", ("time"))[:] = LWC_list
        ncf.createVariable("n_conc", "f", ("time", "particles"))[:] = n_conc_list
        ncf.createVariable("particle_present", "i", ("time", "particles"))[:] = particle_present
        ncf.createVariable("Dp", "f", ("time", "particles"))[:] = Dp
        ncf.createVariable("phi", "f", ("time", "particles"))[:] = phis
        ncf.createVariable("frozen", "i", ("time", "particles"))[:] = results_dict["frozen"]
        ncf.createVariable("ice_density", "f", ("time", "particles"))[:] = ice_density
        ncf.createVariable("aero_mass", "f", ("time", "species", "particles"))[:] = aero_mass
        ncf.createVariable("aero_particle_modes", "i", ("time", "particles"))[:] = aero_particle_modes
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
    case_output = resolve_case_output(caseName, OutDir)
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
    except Exception as exc:
        return {
            "complete": False,
            "reason": str(exc),
            "outputs": [],
        }

    invalid_outputs = []
    output_status = []
    for ensemble_name, output_file in outputs:
        valid = existing_output_is_valid(output_file)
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


def process_and_write_ensemble(args):
    caseName, ensemble_name, fileList, metadata, output_file, overwrite = args
    if not(overwrite) and existing_output_is_valid(output_file):
        print("Skipping existing valid output " + output_file + ".")
        return

    print("Processing ensemble " + ensemble_name + " for case " + caseName + "...")
    results_dict = process_ensemble_files(fileList, metadata)
    netcdf_out(output_file, results_dict)


def main(argv):
    if len(argv) != 3:
        sys.stderr.write("Usage: " + argv[0] + " CASE_NAME OUT_DIR\n")
        return 2

    caseName = argv[1]
    OutDir = argv[2]
    overwrite = os.environ.get("PROCESS_OVERWRITE", "0") == "1"
    ensemble_cores = get_positive_env_int("PROCESS_ENSEMBLE_CORES", 1)

    case_output = resolve_case_output(caseName, OutDir)
    ensemble_files = collect_ensemble_files(case_output)
    if len(ensemble_files) == 0:
        raise FileNotFoundError("No freezing_part ensemble files found in " + case_output + ".")

    first_file = next(iter(ensemble_files.values()))[0]
    metadata = read_sample_metadata(first_file)
    tasks = []
    for ensemble_name, fileList in ensemble_files.items():
        output_file = output_file_for_ensemble(case_output, ensemble_name, len(ensemble_files))
        tasks.append((caseName, ensemble_name, fileList, metadata, output_file, overwrite))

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
