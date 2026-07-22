#!/usr/bin/env python

import math
import sys

species_dict = {
    "AS": {
        "comp_ratio": {
            "NH4": 0.375,
            "SO4": 1.0,
        },
        "density": 1800,
    },
    "NaCl": {
        "comp_ratio": {
            "Na": 0.393,
            "Cl": 0.607,
        },
        "density": 2200,
    },

    "DUST": {
        "comp_ratio": {
            "DUST": 1.0,
        },
        "density": 2600,
    },
    "Fe2O3": 
    {
        "comp_ratio": {
            "Fe2O3": 1.0,
        },
        "density": 5240,
    },
}

background_highCCN = {
    "mode2": {
        "weight_class_name": "mode2",
        "mass_frac": "aero_init_comp_mode2.dat",
        "num_conc": 185e6,
        "mean_diam": 26e-9,
        "logstd_diam": 0.191089572,
    },
    "mode3": {
        "weight_class_name": "mode3",
        "mass_frac": "aero_init_comp_mode3.dat",
        "num_conc": 1364e6,
        "mean_diam": 85e-9,
        "logstd_diam": 0.20411840649452836,
    },
    "mode4": {
        "weight_class_name": "mode4",
        "mass_frac": "aero_init_comp_mode4.dat",
        "num_conc": 276e6,
        "mean_diam": 246e-9,
        "logstd_diam": 0.13897423420904062,
    }
}
background_lowCCN = {
    "mode1": {
        "weight_class_name": "mode1",
        "mass_frac": "aero_init_comp_mode1.dat",
        "num_conc": 60e6,
        "mean_diam": 60e-9,
        "logstd_diam": 0.1954325,
    }
}
backgrounds = {
    "highCCN": background_highCCN,
    "lowCCN": background_lowCCN,
}

#species1 = "AS"
#species2 = "DUST"
#Dp1 = 0.08e-6
#Dp2 = 0.08e-6
#Nconc1 = 1e9
#A_ratio = 0.5

def parse_nonnegative_float(value, description):
    try:
        result = float(value)
    except ValueError:
        raise ValueError(
            "invalid BackType %s %r; use a non-negative number such as 0, 100e6, or 10.6"
            % (description, value)
        )
    if not math.isfinite(result) or result < 0:
        raise ValueError(
            "invalid BackType %s %r; value must be non-negative"
            % (description, value)
        )
    return result


def parse_background_type(background_type):
    if background_type in backgrounds:
        return background_type, 1.0

    for base_type in sorted(backgrounds, key=len, reverse=True):
        prefix = base_type + "_"
        if not background_type.startswith(prefix):
            continue

        suffix = background_type[len(prefix):]
        if len(suffix) == 0:
            raise ValueError(
                "invalid BackType %r; expected %s_<total_num_conc> or %s_x<factor>"
                % (background_type, base_type, base_type)
            )

        if suffix[0] in ("x", "X"):
            if len(suffix) == 1:
                raise ValueError(
                    "invalid BackType %r; expected a non-negative factor after %s_"
                    % (background_type, suffix[0])
                )
            return base_type, parse_nonnegative_float(suffix[1:], "scale factor")

        target_total = parse_nonnegative_float(suffix, "target total concentration")
        current_total = sum(mode["num_conc"] for mode in backgrounds[base_type].values())
        if current_total <= 0:
            raise ValueError(
                "cannot rescale BackType %r because default total concentration is not positive"
                % base_type
            )
        return base_type, target_total / current_total

    valid_base_types = ", ".join(sorted(backgrounds))
    raise ValueError(
        "unsupported BackType %r; use one of [%s], <base>_<total_num_conc>, "
        "or <base>_x<factor> / <base>_X<factor>"
        % (background_type, valid_base_types)
    )


def build_background_modes(background_type):
    base_type, scale = parse_background_type(background_type)
    dist_dict = {}
    for mode_name, mode in backgrounds[base_type].items():
        dist_dict[mode_name] = mode.copy()
        dist_dict[mode_name]["num_conc"] = mode["num_conc"] * scale
    return dist_dict


def compute_Nconc2(species1, species2, Dp1, Dp2, Nconc1, A_ratio):
    rho1 = species_dict[species1]["density"]
    rho2 = species_dict[species2]["density"]
    rr = A_ratio / (1 - A_ratio)
    Nconc2 = Nconc1 / rr * (Dp1**3 / Dp2**3)
    return Nconc2

def compute_Nconc_modes_for_external(species1, species2, Nconc):
    rho1 = species_dict[species1]["density"]
    rho2 = species_dict[species2]["density"]
    rr = A_ratio / (1 - A_ratio)
    Nconc1 = rr*rho2 / (rr*rho2 + rho1) * Nconc
    Nconc2 = rho1 / (rr*rho2 + rho1) * Nconc
    return Nconc1, Nconc2


def compute_init_dist(species1, species2, Dp, log10sigma, Nconc, mixing_state, A_ratio, background_type):
    dist_dict = build_background_modes(background_type)
    if mixing_state == "internal":
        dist_dict["INP"] = {
            "weight_class_name": "INP",
            "mass_frac": "aero_init_comp_INP.dat",
            "num_conc": Nconc,
            "mean_diam": Dp,
            "logstd_diam": log10sigma,
        }
    else:
        Nconc1, Nconc2 = compute_Nconc_modes_for_external(species1, species2, Nconc)
        dist_dict["INP_1"] = {
            "weight_class_name": "INP",
            "mass_frac": "aero_init_comp_INP_1.dat",
            "num_conc": Nconc1,
            "mean_diam": Dp,
            "logstd_diam": log10sigma,
        }
        dist_dict["INP_2"] = {
            "weight_class_name": "INP",
            "mass_frac": "aero_init_comp_INP_2.dat",
            "num_conc": Nconc2,
            "mean_diam": Dp,
            "logstd_diam": log10sigma,
        }

    return dist_dict


def compute_write_init_comp(species1, species2, mixing_state, A_ratio, fileDir):
    rho1 = species_dict[species1]["density"]
    rho2 = species_dict[species2]["density"]
    rr = A_ratio / (1 - A_ratio)
    if mixing_state == "internal":
        init_comp_dict = {}
        comp_ratio_sum1 = 0
        for comp in species_dict[species1]["comp_ratio"]:
            comp_ratio_sum1 += species_dict[species1]["comp_ratio"][comp]
        comp_ratio_sum2 = 0
        for comp in species_dict[species2]["comp_ratio"]:
            comp_ratio_sum2 += species_dict[species2]["comp_ratio"][comp]

        rect2_coef = comp_ratio_sum1 / comp_ratio_sum2 / rr
        for comp in species_dict[species1]["comp_ratio"]:
            init_comp_dict[comp] = species_dict[species1]["comp_ratio"][comp]
        for comp in species_dict[species2]["comp_ratio"]:
            init_comp_dict[comp] = species_dict[species2]["comp_ratio"][comp] * rect2_coef

        write_aero_init_comp(init_comp_dict, "aero_init_comp_INP.dat", fileDir = fileDir)


    if mixing_state == "external":
        init_comp_dict1 = {} 
        init_comp_dict2 = {} 
        for comp in species_dict[species1]["comp_ratio"]:
            init_comp_dict1[comp] = species_dict[species1]["comp_ratio"][comp]
        for comp in species_dict[species2]["comp_ratio"]:
            init_comp_dict2[comp] = species_dict[species2]["comp_ratio"][comp]

        write_aero_init_comp(init_comp_dict1, "aero_init_comp_INP_1.dat", fileDir = fileDir)
        write_aero_init_comp(init_comp_dict2, "aero_init_comp_INP_2.dat", fileDir = fileDir)


def write_aero_init_dist_mono(dist_dict, fileDir = "."):
    with open(fileDir + "/aero_init_dist.dat", "w") as fw:
        fw.write("#\n")
        for mode_name in dist_dict:
            fw.write("mode_name %s\n" % (mode_name))
            fw.write("weight_class_name %s\n" % (dist_dict[mode_name]["weight_class_name"]))
            fw.write("mass_frac %s\n" % (dist_dict[mode_name]["mass_frac"]))
            fw.write("diam_type geometric\n")
            fw.write("mode_type mono\n")
            fw.write("num_conc %.4E\n" % (dist_dict[mode_name]["num_conc"]))
            fw.write("diam %.4E\n" % (dist_dict[mode_name]["diam"]))
            fw.write("\n")

def write_aero_init_dist_lognormal(dist_dict, fileDir = "."):
    with open(fileDir + "/aero_init_dist.dat", "w") as fw:
        fw.write("#\n")
        for mode_name in dist_dict:
            fw.write("mode_name %s\n" % (mode_name))
            fw.write("weight_class_name %s\n" % (dist_dict[mode_name]["weight_class_name"]))
            fw.write("mass_frac %s\n" % (dist_dict[mode_name]["mass_frac"]))
            fw.write("diam_type geometric\n")
            fw.write("mode_type log_normal\n")
            fw.write("num_conc %.4E\n" % (dist_dict[mode_name]["num_conc"]))
            fw.write("geom_mean_diam %.4E\n" % (dist_dict[mode_name]["mean_diam"]))
            fw.write("log10_geom_std_dev %.4E\n" % (dist_dict[mode_name]["logstd_diam"]))
            fw.write("\n")

def write_aero_init_comp(init_comp_dict, fileName, fileDir = "."):

    with open(fileDir + "/" + fileName, "w") as fw:
        fw.write("# mass fractions\n")
        for comp in init_comp_dict:
            fw.write("%s %.4f\n" % (comp, init_comp_dict[comp]))

if __name__ == "__main__":

    species1 = sys.argv[1]
    species2 = sys.argv[2]
    Dp = float(sys.argv[3])
    log10sigma = float(sys.argv[4])
    Nconc = float(sys.argv[5])
    A_ratio = float(sys.argv[6])
    mixing_state = sys.argv[7]
    background_type = sys.argv[8]
    fileDir = sys.argv[9]

    compute_write_init_comp(species1, species2, mixing_state, A_ratio, fileDir)
    try:
        dist_dict = compute_init_dist(species1, species2, Dp, log10sigma, Nconc, mixing_state, A_ratio, background_type)
    except ValueError as exc:
        raise SystemExit("ERROR: %s" % exc)
    write_aero_init_dist_lognormal(dist_dict, fileDir = fileDir)
