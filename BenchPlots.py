#!/usr/bin/env python

import os

# Cap BLAS/thread-pool sizes before importing numpy (thread-pool sizes are read
# at library import). This workload is elementwise-numpy + I/O, not BLAS-bound,
# so a single BLAS thread costs nothing and avoids N_workers x cores
# oversubscription when --jobs > 1 forks worker processes. setdefault lets a
# user override by exporting these vars.
for _thread_env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_thread_env, "1")

import argparse
import json
import math
import multiprocessing
import textwrap
from pathlib import Path

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import Name, PdfPages
from matplotlib.colors import ListedColormap
import matplotlib.gridspec as gridspec


# =========================
# User parameters
# =========================

ExpName = "base1"
OutDir = Path("/data/keeling/a/wenhant2/e/modeldata2/partmc_cases2/drop_ice/%s" % ExpName)
DISPLAY_PARAM = "A_ratio"
#DISPLAY_PARAM = "BackType"
FIXED_PARAM_VALUES = {
    "BackType": "lowCCN",
    #"A_ratio": "0.1",
}
# Optional override (also settable via the environment): path to an
# experiment_config.json. When set, OutDir is derived from its parent
# directory so a non-default driver OutDir works for plotting too.
EXPERIMENT_CONFIG_PATH = os.environ.get("EXPERIMENT_CONFIG_PATH") or None

plot_chi_list = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]

# Summary plots use every iceGrowth_XXXX.nc member when they exist.
# Particle-resolved plots accept one member ("0001"), a member list
# (["0001", "0002"]), or None to draw all discovered members in sorted order.
PARTICLE_ENSEMBLE = ["0001"]
#PARTICLE_ENSEMBLE = None

# How the shaded variance band is computed (CLI: --spread_mode):
#   "ensemble": spread across the iceGrowth_XXXX.nc members of a single
#               repeat case (legacy behavior); n_repeat stays a normal
#               parameter (fixable via --n_repeat or usable as display_param).
#   "repeat":   average each repeat's members first, then spread across the
#               per-repeat means; pools every n_repeat value in the config
#               (or just the one given via --n_repeat). n_repeat must not be
#               the display_param in this mode.
SPREAD_MODE = "ensemble"
POOLED_REPEAT_VALUES = None  # set by configure_experiments when SPREAD_MODE == "repeat"
# In SPREAD_MODE == "repeat" the spread always pools every config repeat; this
# selects which single repeat feeds the particle-resolved detail pages
# (default = first config repeat; overridable via --n_repeat). Ignored in
# ensemble mode.
DETAIL_REPEAT = None

# Worker processes for the per-cell data-loading phase (CLI: --jobs; the driver
# passes Ncore). 1 = serial (identical to legacy behavior).
LOAD_WORKERS = 1

def sanitize_filename_component(value):
    allowed = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-"
    text = str(value)
    cleaned = "".join(char if char in allowed else "_" for char in text).strip("_")
    return cleaned or "none"


def build_pdf_name():
    parts = [
        "CCN_INP_competition",
        sanitize_filename_component(ExpName),
        "display",
        sanitize_filename_component(DISPLAY_PARAM),
    ]
    for name, value in FIXED_PARAM_VALUES.items():
        parts.append(sanitize_filename_component(name))
        parts.append(sanitize_filename_component(value))
    if SPREAD_MODE == "repeat":
        parts.append("spread_repeat")
    return "_".join(parts)


PDF_NAME = build_pdf_name()
INP_modeName_list = ["INP_1", "INP_2", "INP"]
PLOT_SPECIES_GROUPS = []

label_fontsize = 14
tick_fontsize = 12
N_bins = 80
N_bins_iceDp = 50
N_bins_phi = 40
N_bins_back = 50
DP_LOG_RANGE = (-8.0, -4.0)
ICE_DP_LOG_RANGE = (-7.0, -2.0)
LN_PHI_RANGE = (np.log(0.1), np.log(10.0))
MULTI_PARTICLE_MAX = 300
SCATTER_MARKER_SIZE_SCALE = 90.0
SCATTER_MARKER_SIZE_MIN = 0.45
SCATTER_MARKER_SIZE_MAX = 10.0
BIN_BAR_GAP_FRACTION = 0.12
SPECIES_LABEL_MIN_RATIO = 0.0005

spread_scheme = "std"  # "std", "min-max", or "percentile"
spread_percentiles = (25, 75)

SPECIES_GROUPS = {
    "NaCl": ["Na", "Cl"],
    "DUST": ["DUST"],
    "(NH4)2SO4": ["NH4", "SO4"],
    "Fe2O3": ["Fe2O3"],
}
SPECIES_COLORS = {
    "NaCl": "tab:blue",
    "DUST": "tab:brown",
    "(NH4)2SO4": "tab:gray",
    "Fe2O3": "tab:orange",
}


SCRIPT_DIR = Path(__file__).parent.absolute()
BACKGROUND_DIR = SCRIPT_DIR / "web_figures"

PARAMETER_ORDER = [
    "species1",
    "species2",
    "Dp",
    "log10sigma",
    "Nconc",
    "A_ratio",
    "BackType",
    "chi",
    "vertical_w",
    "P_surface",
    "T_surface",
    "dt",
    "total_time",
    "RH_init",
    "n_repeat",
]
CASE_NAME_TEMPLATE = (
    "chis_{chi}_{BackType}_{species1}_{species2}_Dp{Dp}_sigma{log10sigma}_"
    "N{Nconc}_A{A_ratio}_w{vertical_w}_repeat{n_repeat}"
)


def clean_cli_value(value):
    if value is None:
        return None
    return str(value).rstrip(",")


def build_arg_parser():
    parser = argparse.ArgumentParser(
        description = "Draw 5_drop_ice benchmark plots with optional command-line parameter overrides."
    )
    parser.add_argument("exp_name", nargs = "?", help = "ExpName under the drop_ice output root.")
    parser.add_argument("--display_param", help = "Parameter to spread across plot columns.")
    parser.add_argument(
        "--spread_mode",
        choices = ["ensemble", "repeat"],
        default = None,
        help = "Variance band source: 'ensemble' = members of one repeat "
               "(legacy default); 'repeat' = std across per-repeat member means "
               "(pools all repeats; n_repeat must not be the display_param).",
    )
    parser.add_argument(
        "--jobs",
        type = int,
        default = None,
        help = "Worker processes for the per-cell data-loading phase "
               "(default 1 = serial; the driver passes Ncore here).",
    )
    for name in PARAMETER_ORDER:
        if name == "chi":
            continue
        parser.add_argument(
            "--%s" % name,
            dest = "fixed_%s" % name,
            help = "Fix %s to this value for this plotting run." % name,
        )
    return parser


def apply_cli_overrides(argv = None):
    global ExpName, OutDir, DISPLAY_PARAM, FIXED_PARAM_VALUES, PDF_NAME, SPREAD_MODE
    global LOAD_WORKERS

    parser = build_arg_parser()
    args = parser.parse_args(argv)

    if args.exp_name is not None:
        ExpName = clean_cli_value(args.exp_name)
        OutDir = OutDir.parent / ExpName

    if EXPERIMENT_CONFIG_PATH is not None:
        OutDir = Path(EXPERIMENT_CONFIG_PATH).parent

    if args.display_param is not None:
        DISPLAY_PARAM = clean_cli_value(args.display_param)

    if args.jobs is not None:
        if args.jobs < 1:
            parser.error("--jobs must be a positive integer.")
        LOAD_WORKERS = args.jobs

    if args.spread_mode is not None:
        SPREAD_MODE = args.spread_mode
    if SPREAD_MODE == "repeat" and DISPLAY_PARAM == "n_repeat":
        parser.error(
            "--spread_mode repeat pools across repeats and cannot be combined "
            "with --display_param n_repeat; use --spread_mode ensemble instead."
        )

    fixed_param_values = dict(FIXED_PARAM_VALUES)
    for name in PARAMETER_ORDER:
        if name == "chi":
            continue
        value = getattr(args, "fixed_%s" % name)
        if value is not None:
            fixed_param_values[name] = clean_cli_value(value)

    fixed_param_values.pop(DISPLAY_PARAM, None)
    FIXED_PARAM_VALUES = fixed_param_values
    PDF_NAME = build_pdf_name()


PARAMETER_VALUES = {}
DISPLAY_VALUES = []
FIXED_PARAM_SELECTION = {}
CASE_LOOKUP = {}
CONFIG_SOURCE = None
chi_list = np.array([])
BACKGROUND_FILES = {
    "snow": {"lowCCN": "snow_lowCCN.png", "highCCN": "snow_highCCN.png"},
    "droplet": {"lowCCN": "droplets_clean_cutted.png", "highCCN": "droplets_polluted_cutted.png"},
}


def alpha_vary_cmap(colormap):
    cmap = plt.get_cmap(colormap)
    my_cmap = cmap(np.arange(cmap.N))
    my_cmap[:, -1] = np.linspace(0, 1, cmap.N)
    return ListedColormap(my_cmap)


cmap_jet = alpha_vary_cmap(plt.cm.jet)
iceColor = plt.cm.Blues(np.linspace(0.4, 1, 11))[::-1]
dropColor = plt.cm.Greens(np.linspace(0.4, 0.7, 11))[::-1]


class BenchPlotsPDF(object):
    def __init__(self, figsize = (8, 11), save_name = "bench"):
        self.figsize = figsize
        self.cfig = plt.figure(figsize = self.figsize)
        save_path = Path(save_name)
        if save_path.suffix != ".pdf":
            save_path = Path(str(save_path) + ".pdf")
        self.save_path = save_path
        self.pdf = PdfPages(str(save_path))
        self.pdf_open = True
        self.contents_written = False
        self.expected_page_titles = []
        self.page_titles = []
        self.contents_links = []
        self.back_links = []
        self.navigation_links_written = False

    def change_pageSize(self, figsize):
        plt.close(self.cfig)
        self.figsize = figsize
        self.cfig = plt.figure(figsize = self.figsize)

    def clear(self):
        self.cfig.clf()

    def print(self):
        self.pdf.savefig(self.cfig)

    def write_contents(self, page_titles, metadata_lines = None):
        if self.contents_written or self.pdf.get_pagecount() != 0:
            raise RuntimeError("The table of contents must be the first PDF page.")

        self.expected_page_titles = list(page_titles)
        metadata_lines = list(metadata_lines or [])
        wrapped_metadata = []
        for line in metadata_lines:
            wrapped_metadata.extend(textwrap.wrap(str(line), width = 180) or [""])

        entry_count = len(self.expected_page_titles)
        base_rows_per_column = 24
        n_columns = max(1, min(3, int(math.ceil(entry_count / float(base_rows_per_column)))))
        n_rows = max(1, int(math.ceil(entry_count / float(n_columns))))
        header_height = 0.95 + 0.22 * len(wrapped_metadata)
        bottom_margin = 0.50
        row_height = 0.36
        contents_height = max(11.0, header_height + bottom_margin + n_rows * row_height)
        contents_width = 16.0

        self.change_pageSize((contents_width, contents_height))
        self.cfig.text(
            0.04,
            1.0 - 0.38 / contents_height,
            "Table of Contents",
            ha = "left",
            va = "top",
            fontsize = 20,
            fontweight = "bold",
        )
        metadata_y_inches = contents_height - 0.88
        for line in wrapped_metadata:
            self.cfig.text(
                0.04,
                metadata_y_inches / contents_height,
                line,
                ha = "left",
                va = "top",
                fontsize = 9,
                color = "0.25",
            )
            metadata_y_inches -= 0.22

        entries_top_inches = contents_height - header_height
        available_entry_height = entries_top_inches - bottom_margin
        entry_pitch = available_entry_height / float(n_rows)
        left_margin = 0.04
        right_margin = 0.03
        column_gap = 0.025
        column_width = (
            1.0 - left_margin - right_margin - column_gap * (n_columns - 1)
        ) / n_columns
        title_width = {1: 140, 2: 78, 3: 56}[n_columns]

        for entry_index, title in enumerate(self.expected_page_titles):
            column = entry_index // n_rows
            row = entry_index % n_rows
            x_left = left_margin + column * (column_width + column_gap)
            x_right = x_left + column_width
            y_inches = entries_top_inches - (row + 0.5) * entry_pitch
            y = y_inches / contents_height
            target_page_number = entry_index + 2
            short_title = textwrap.shorten(str(title), width = title_width, placeholder = "...")
            self.cfig.text(
                x_left,
                y,
                "%d   %s" % (target_page_number, short_title),
                ha = "left",
                va = "center",
                fontsize = 9,
                color = "#1457a6",
            )
            self.contents_links.append(
                (
                    [
                        x_left * contents_width * 72.0,
                        (y_inches - 0.45 * entry_pitch) * 72.0,
                        x_right * contents_width * 72.0,
                        (y_inches + 0.45 * entry_pitch) * 72.0,
                    ],
                    entry_index + 1,
                )
            )

        self.print()
        self.contents_written = True
        self.clear()

    def add_back_to_contents_control(self):
        width, height = self.figsize
        self.cfig.text(
            0.985,
            0.985,
            "Back to contents (p. 1)",
            ha = "right",
            va = "top",
            fontsize = 9,
            color = "#1457a6",
            bbox = {
                "boxstyle": "round,pad=0.22",
                "facecolor": "white",
                "edgecolor": "#1457a6",
                "linewidth": 0.6,
                "alpha": 0.90,
            },
        )
        return [
            max(0.0, width * 72.0 - 130.0),
            max(0.0, height * 72.0 - 28.0),
            max(0.0, width * 72.0 - 5.0),
            max(0.0, height * 72.0 - 5.0),
        ]

    def next_page(self, title):
        if not self.contents_written:
            raise RuntimeError("write_contents() must be called before saving content pages.")
        back_link_rect = self.add_back_to_contents_control()
        self.print()
        page_index = self.pdf.get_pagecount() - 1
        self.back_links.append((page_index, back_link_rect))
        self.page_titles.append(str(title))
        self.clear()

    def validate_page_plan(self):
        if not self.contents_written:
            raise RuntimeError("The PDF table of contents was not written.")
        if self.page_titles != self.expected_page_titles:
            raise RuntimeError(
                "PDF page plan mismatch: expected %d content pages, wrote %d."
                % (len(self.expected_page_titles), len(self.page_titles))
            )
        expected_page_count = len(self.expected_page_titles) + 1
        actual_page_count = self.pdf.get_pagecount()
        if actual_page_count != expected_page_count:
            raise RuntimeError(
                "PDF page count mismatch: expected %d pages including contents, wrote %d."
                % (expected_page_count, actual_page_count)
            )

    def pdf_backend_file(self):
        pdf_file = getattr(self.pdf, "_file", None)
        if pdf_file is None:
            raise RuntimeError("Matplotlib did not create the PDF backend file.")
        if not hasattr(pdf_file, "pageList") or not hasattr(pdf_file, "_annotations"):
            raise RuntimeError(
                "This Matplotlib PDF backend does not expose the page references "
                "needed for internal navigation links."
            )
        if len(pdf_file.pageList) != len(pdf_file._annotations):
            raise RuntimeError("Matplotlib PDF page and annotation counts do not match.")
        return pdf_file

    @staticmethod
    def internal_link_annotation(rect, target_page):
        return {
            "Type": Name("Annot"),
            "Subtype": Name("Link"),
            "Rect": rect,
            "Border": [0, 0, 0],
            "Dest": [target_page, Name("Fit")],
        }

    def write_navigation_links(self):
        if self.navigation_links_written or not self.contents_written:
            return
        pdf_file = self.pdf_backend_file()
        page_count = len(pdf_file.pageList)
        if page_count == 0:
            return

        for rect, target_page_index in self.contents_links:
            if target_page_index >= page_count:
                continue
            pdf_file._annotations[0][1].append(
                self.internal_link_annotation(rect, pdf_file.pageList[target_page_index])
            )
        for page_index, rect in self.back_links:
            if page_index >= page_count:
                continue
            pdf_file._annotations[page_index][1].append(
                self.internal_link_annotation(rect, pdf_file.pageList[0])
            )
        self.navigation_links_written = True

    def close(self):
        if self.pdf_open:
            self.write_navigation_links()
            self.pdf.close()
            self.pdf_open = False
        plt.close(self.cfig)


def set_tick_font(ax, fontsize):
    for label in ax.get_xticklabels():
        label.set_fontsize(fontsize)
    for label in ax.get_yticklabels():
        label.set_fontsize(fontsize)
    return ax


def has_labeled_artists(ax):
    handles, labels = ax.get_legend_handles_labels()
    return any(label and not label.startswith("_") for label in labels)


def bin_bar_width(bin_centers):
    finite_centers = np.asarray(bin_centers)[np.isfinite(bin_centers)]
    if finite_centers.size < 2:
        return 0.04
    spacing = np.nanmedian(np.diff(np.sort(finite_centers)))
    return spacing * (1.0 - BIN_BAR_GAP_FRACTION)


def mod_xlabel_to_log(ax, dig = 1, isint = True):
    x_ticks = ax.get_xticks()
    if isint:
        x_ticks = [int(xtick) for xtick in x_ticks]
    x_ticks_label = ["10$^{" + ("%." + str(dig) + "f") % (xtick) + "}$" for xtick in x_ticks]
    ax.set_xticks(x_ticks, x_ticks_label)
    return ax


def clean_particle_modes(mode_values):
    return np.nan_to_num(mode_values, nan = 0).astype(np.int32, copy = False)


def clean_frozen_values(frozen_values):
    return np.nan_to_num(frozen_values, nan = 0).astype(bool, copy = False)


def computational_particle_status_counts(group_mask, particle_present, frozen_all, Dp_all):
    group_mask = np.asarray(group_mask, dtype = bool) & particle_present[0]
    total = int(np.count_nonzero(group_mask))
    if total == 0:
        return {"total": 0, "frozen": 0, "activated": 0}

    group_present = particle_present[:, group_mask]
    group_Dp = Dp_all[:, group_mask]
    group_Dp_initial = group_Dp[0]
    with np.errstate(invalid = "ignore"):
        activated = (group_Dp**3 >= 60 * group_Dp_initial**3) & group_present

    return {
        "total": total,
        "frozen": int(np.count_nonzero(frozen_all[-1, group_mask] & group_present[-1])),
        "activated": int(np.count_nonzero(np.any(activated, axis = 0))),
    }


def aggregate_computational_particle_counts(output_list):
    totals = {
        "INP": {"total": 0, "frozen": 0, "activated": 0},
        "non-INP": {"total": 0, "frozen": 0, "activated": 0},
    }
    for output in output_list:
        member_counts = output["computational_particle_counts"]
        for group_name in totals:
            for count_name in totals[group_name]:
                totals[group_name][count_name] += int(member_counts[group_name][count_name])
    return totals


def weighted_bool_sum(flag_values, weights, axis = 1):
    valid_weight = weights != 0
    contribution = np.zeros(weights.shape, dtype = float)
    contribution[valid_weight] = flag_values[valid_weight] * weights[valid_weight]
    return contribution.sum(axis = axis)


def background(ax, figure_name, alpha = 0.25):
    if figure_name is None:
        return ax
    figure_path = BACKGROUND_DIR / Path(figure_name).name
    if not figure_path.exists():
        return ax
    img = plt.imread(figure_path)
    x_left, x_right = ax.get_xlim()
    y_left, y_right = ax.get_ylim()
    ax.imshow(img, alpha = alpha, extent = [x_left, x_right, y_left, y_right], aspect = "auto")
    return ax


def slug(value):
    return "".join(ch if ch.isalnum() or ch in "._=-" else "_" for ch in str(value))


def chi_str(chi):
    return "%.1f" % float(chi)


def chi_key(chi):
    return "%.2f" % float(chi)


def unique_preserve_order(values):
    seen = set()
    result = []
    for value in values:
        if value in seen:
            continue
        seen.add(value)
        result.append(value)
    return result


def config_path():
    if EXPERIMENT_CONFIG_PATH is None:
        return OutDir / "experiment_config.json"
    return Path(EXPERIMENT_CONFIG_PATH)


def read_experiment_config():
    path = config_path()
    if not path.exists():
        raise FileNotFoundError(
            "Cannot find %s. Run loop_drop_ice_run.sh for ExpName=%s first, "
            "or set EXPERIMENT_CONFIG_PATH to an existing experiment_config.json."
            % (path, ExpName)
        )
    with path.open("r", encoding = "utf-8") as handle:
        config = json.load(handle)
    if config.get("schema_version") != 1:
        raise ValueError("Unsupported experiment_config.json schema_version: %r" % config.get("schema_version"))
    return config


def normalize_parameter_values(values):
    normalized = [str(value) for value in values]
    if len(normalized) == 0:
        raise ValueError("parameter list cannot be empty")
    return normalized


def parameter_values_from_config(config):
    raw_parameters = config.get("parameters", {})
    parameter_values = {}
    for name in PARAMETER_ORDER:
        if name not in raw_parameters:
            raise ValueError("experiment_config.json is missing parameter list: %s" % name)
        parameter_values[name] = normalize_parameter_values(raw_parameters[name])
    return parameter_values


def validate_plot_selection(parameter_values):
    if DISPLAY_PARAM == "chi":
        raise ValueError("DISPLAY_PARAM cannot be 'chi'; chi is always used as the mixing-state dimension.")
    if DISPLAY_PARAM not in parameter_values:
        raise ValueError("Unknown DISPLAY_PARAM %r. Available parameters: %s" % (DISPLAY_PARAM, ", ".join(PARAMETER_ORDER)))

    for name, value in FIXED_PARAM_VALUES.items():
        if name not in parameter_values:
            raise ValueError("Unknown FIXED_PARAM_VALUES key %r. Available parameters: %s" % (name, ", ".join(PARAMETER_ORDER)))
        if name == "chi":
            raise ValueError("FIXED_PARAM_VALUES cannot fix chi; chi is always plotted.")
        if name == DISPLAY_PARAM:
            raise ValueError("FIXED_PARAM_VALUES cannot fix DISPLAY_PARAM %r." % DISPLAY_PARAM)
        if str(value) not in parameter_values[name]:
            raise ValueError(
                "Invalid fixed value for %s: %r. Available values: %s"
                % (name, str(value), ", ".join(parameter_values[name]))
            )


def case_lookup_key(case_parameters):
    return tuple((name, str(case_parameters[name])) for name in PARAMETER_ORDER if name in PARAMETER_VALUES)


def build_case_lookup(config):
    if config is None:
        return {}
    lookup = {}
    for case in config.get("cases", []):
        case_name = case.get("case_name")
        case_parameters = {name: str(value) for name, value in case.get("parameters", {}).items()}
        if case_name is None:
            continue
        if not all(name in case_parameters for name in PARAMETER_ORDER if name in PARAMETER_VALUES):
            continue
        lookup[case_lookup_key(case_parameters)] = case_name
    return lookup


def resolve_chi_value(chi):
    target = float(chi)
    for value in PARAMETER_VALUES.get("chi", []):
        try:
            if abs(float(value) - target) < 1.0e-9:
                return value
        except ValueError:
            continue
    return chi_str(chi)


def build_case_parameters(display_value, chi, n_repeat_value = None):
    case_parameters = {}
    for name, values in PARAMETER_VALUES.items():
        if name == DISPLAY_PARAM:
            case_parameters[name] = str(display_value)
        elif name == "chi":
            case_parameters[name] = resolve_chi_value(chi)
        elif name == "n_repeat" and n_repeat_value is not None:
            case_parameters[name] = str(n_repeat_value)
        else:
            case_parameters[name] = FIXED_PARAM_SELECTION.get(name, values[0])
    return case_parameters


def compute_case_name(display_value, chi, n_repeat_value = None):
    case_parameters = build_case_parameters(display_value, chi, n_repeat_value = n_repeat_value)
    key = case_lookup_key(case_parameters)
    if key not in CASE_LOOKUP:
        fixed_desc = ", ".join("%s=%s" % item for item in case_parameters.items())
        raise KeyError("No experiment_config.json case for %s" % fixed_desc)
    return CASE_LOOKUP[key]


def selected_species_groups():
    species_groups = []
    for name in ["species1", "species2"]:
        if name == DISPLAY_PARAM:
            species_groups.extend(DISPLAY_VALUES)
        else:
            species_groups.append(FIXED_PARAM_SELECTION.get(name, PARAMETER_VALUES[name][0]))
    return unique_preserve_order(species_groups)


def configure_experiments():
    global PARAMETER_VALUES, DISPLAY_VALUES, FIXED_PARAM_SELECTION, CASE_LOOKUP, CONFIG_SOURCE
    global PLOT_SPECIES_GROUPS, chi_list, POOLED_REPEAT_VALUES, DETAIL_REPEAT

    config = read_experiment_config()
    PARAMETER_VALUES = parameter_values_from_config(config)
    validate_plot_selection(PARAMETER_VALUES)

    if SPREAD_MODE == "repeat" and DISPLAY_PARAM == "n_repeat":
        raise ValueError(
            "SPREAD_MODE 'repeat' pools across repeats and cannot be combined "
            "with DISPLAY_PARAM 'n_repeat'."
        )

    DISPLAY_VALUES = list(PARAMETER_VALUES[DISPLAY_PARAM])
    FIXED_PARAM_SELECTION = {}
    POOLED_REPEAT_VALUES = None
    DETAIL_REPEAT = None
    for name, values in PARAMETER_VALUES.items():
        if name in ["chi", DISPLAY_PARAM]:
            continue
        if name == "n_repeat" and SPREAD_MODE == "repeat":
            # The spread always pools every config repeat. --n_repeat instead
            # selects which single repeat feeds the particle-resolved detail
            # pages (default = first config repeat).
            repeat_values = [str(value) for value in values]
            POOLED_REPEAT_VALUES = repeat_values
            DETAIL_REPEAT = str(FIXED_PARAM_VALUES.get("n_repeat", repeat_values[0]))
            if DETAIL_REPEAT not in repeat_values:
                raise ValueError(
                    "detail repeat %s (from --n_repeat) is not among the config "
                    "n_repeat values %s; pass --n_repeat with one of them."
                    % (DETAIL_REPEAT, repeat_values)
                )
            continue
        FIXED_PARAM_SELECTION[name] = str(FIXED_PARAM_VALUES.get(name, values[0]))

    CASE_LOOKUP = build_case_lookup(config)
    if not CASE_LOOKUP:
        raise ValueError("experiment_config.json must contain at least one case entry.")
    CONFIG_SOURCE = str(config_path())
    chi_list = np.array([float(value) for value in PARAMETER_VALUES["chi"]])
    PLOT_SPECIES_GROUPS = selected_species_groups()
    print("Using display parameter: %s = %s" % (DISPLAY_PARAM, ", ".join(DISPLAY_VALUES)))
    print("Using fixed parameters: %s" % fixed_params_text(prefix = ""))


def display_value_label(display_value):
    if DISPLAY_PARAM == "BackType":
        return str(display_value)
    return "%s=%s" % (DISPLAY_PARAM, display_value)


def detail_member_label(member_id):
    """Label a particle-resolved detail page. In repeat mode the pages come
    from a specific repeat (DETAIL_REPEAT), so tag it to avoid confusion with
    the pooled spread."""
    if SPREAD_MODE == "repeat" and DETAIL_REPEAT is not None:
        return "repeat%s/%s" % (DETAIL_REPEAT, member_id)
    return str(member_id)


def fixed_params_text(prefix = "Fixed: "):
    parts = []
    for name in PARAMETER_ORDER:
        if name in ["chi", DISPLAY_PARAM]:
            continue
        if name in FIXED_PARAM_SELECTION:
            parts.append("%s=%s" % (name, FIXED_PARAM_SELECTION[name]))
    if POOLED_REPEAT_VALUES is not None:
        parts.append("n_repeat=spread pooled(%s) detail(repeat%s)"
                     % (",".join(POOLED_REPEAT_VALUES), DETAIL_REPEAT))
    if not parts:
        return prefix + "none"
    return prefix + ", ".join(parts)


def add_fixed_params_footer(fig):
    text = fixed_params_text()
    wrapped = textwrap.wrap(text, width = 150)
    fig.text(0.5, 0.02, "\n".join(wrapped), ha = "center", va = "bottom", fontsize = 10)


def build_pdf_page_titles(particle_members):
    page_titles = [
        "Overview: temperature, RH, droplet and ice time series",
        "Frozen INP species size distributions",
        "Frozen and activated particle size distributions",
        "Ice shape and diameter maps",
    ]
    for display_value in DISPLAY_VALUES:
        display_label = display_value_label(display_value)
        for chi in plot_chi_list:
            chi_label = "%.0f%%" % (float(chi) * 100.0)
            page_titles.append(
                "Final frozen INP scatter: %s, chi=%s" % (display_label, chi_label)
            )
            page_titles.append(
                "Multi-ensemble frozen INP: %s, chi=%s" % (display_label, chi_label)
            )
    for member_id in particle_members:
        member_label = detail_member_label(member_id)
        for display_value in DISPLAY_VALUES:
            page_titles.append(
                "Species ratio: ensemble %s, %s"
                % (member_label, display_value_label(display_value))
            )
        page_titles.extend(
            [
                "Droplet curves: ensemble %s" % member_label,
                "Ice diameter curves: ensemble %s" % member_label,
                "Ice shape curves: ensemble %s" % member_label,
            ]
        )
    return page_titles


def contents_metadata_lines():
    display_values_text = ", ".join(str(value) for value in DISPLAY_VALUES)
    return [
        "Experiment: %s | Display parameter: %s (%s)"
        % (ExpName, DISPLAY_PARAM, display_values_text),
        "Spread mode: %s" % SPREAD_MODE,
        fixed_params_text(),
    ]


def background_file_for_output(output, kind):
    if output is None:
        return None
    back_type = output.get("case_params", {}).get("BackType")
    return BACKGROUND_FILES.get(kind, {}).get(back_type)


def find_summary_files(case_dir):
    case_dir = Path(case_dir)
    ensemble_files = sorted(case_dir.glob("iceGrowth_[0-9][0-9][0-9][0-9].nc"))
    if len(ensemble_files) > 0:
        return ensemble_files, True

    single_file = case_dir / "iceGrowth.nc"
    if single_file.exists():
        return [single_file], False

    raise FileNotFoundError("Cannot find iceGrowth.nc or iceGrowth_XXXX.nc in %s" % case_dir)


def normalize_particle_member(member):
    if isinstance(member, (int, np.integer)):
        return "%04d" % int(member)

    member = str(member).strip()
    if member.startswith("iceGrowth_"):
        member = member[len("iceGrowth_"):]
    if member.endswith(".nc"):
        member = member[:-3]
    if member.isdigit():
        return "%04d" % int(member)
    raise ValueError("Particle ensemble member must be a number or #### id, got %r" % member)


def particle_member_from_file(file_path):
    stem = Path(file_path).stem
    if stem == "iceGrowth":
        return "0001"
    if stem.startswith("iceGrowth_"):
        return normalize_particle_member(stem[len("iceGrowth_"):])
    return normalize_particle_member(stem)


def find_particle_files(case_dir):
    case_dir = Path(case_dir)
    ensemble_files = sorted(case_dir.glob("iceGrowth_[0-9][0-9][0-9][0-9].nc"))
    if ensemble_files:
        return {particle_member_from_file(file_path): file_path for file_path in ensemble_files}

    single_file = case_dir / "iceGrowth.nc"
    if single_file.exists():
        return {"0001": single_file}

    raise FileNotFoundError("Cannot find particle-resolved iceGrowth output in %s" % case_dir)


def resolve_particle_members(particle_file_maps):
    if PARTICLE_ENSEMBLE is None:
        member_ids = set()
        for display_value in DISPLAY_VALUES:
            for key in particle_file_maps[display_value]:
                member_ids.update(particle_file_maps[display_value][key].keys())
        return sorted(member_ids)

    if isinstance(PARTICLE_ENSEMBLE, (list, tuple)):
        return [normalize_particle_member(member) for member in PARTICLE_ENSEMBLE]

    return [normalize_particle_member(PARTICLE_ENSEMBLE)]


def get_attr_names(data_array):
    names = data_array.attrs.get("names", "")
    if isinstance(names, bytes):
        names = names.decode("utf-8")
    return [name.strip() for name in names.split(",") if name.strip()]


def dataset_particle_present(ds, Dp_all, n_conc_all):
    if "particle_present" in ds:
        return ds["particle_present"].values.astype(bool)
    return np.isfinite(Dp_all) & (n_conc_all > 0)


def compute_spread(values):
    mean = values.mean(axis = 0)
    if spread_scheme == "std":
        spread = values.std(axis = 0)
        low = mean - spread
        high = mean + spread
    elif spread_scheme == "min-max":
        low = values.min(axis = 0)
        high = values.max(axis = 0)
    elif spread_scheme == "percentile":
        low, high = np.percentile(values, spread_percentiles, axis = 0)
    else:
        raise ValueError("Unsupported spread_scheme: %s" % spread_scheme)
    return mean, low, high


def add_timeseries_spread(output, output_list):
    for key in ["temperature", "RH", "ice_numconc", "drop_numconc"]:
        values = np.array([member[key] for member in output_list])
        mean, low, high = compute_spread(values)
        output[key + "_mean"] = mean
        output[key + "_spread_low"] = low
        output[key + "_spread_high"] = high
    return output


def add_repeat_timeseries_spread(output, per_repeat_output_lists):
    """Mean each repeat's members first, then spread across the repeat means."""
    for key in ["temperature", "RH", "ice_numconc", "drop_numconc"]:
        repeat_means = np.array([
            np.mean([member[key] for member in output_list], axis = 0)
            for output_list in per_repeat_output_lists
        ])
        mean, low, high = compute_spread(repeat_means)
        output[key + "_mean"] = mean
        output[key + "_spread_low"] = low
        output[key + "_spread_high"] = high
    return output


def finite_log10(values):
    values = np.asarray(values)
    return np.log10(values[np.isfinite(values) & (values > 0)])


# Variables compute_exp_file needs from every iceGrowth file (v1 and v2).
REQUIRED_ICEGROWTH_VARIABLES = [
    "time", "temperature", "RH", "Dp", "n_conc", "frozen",
    "aero_particle_modes", "species", "modes", "aero_mass", "phi",
]


def compute_exp_file(file_path):
    with xr.open_dataset(file_path) as ds:
        missing = [name for name in REQUIRED_ICEGROWTH_VARIABLES if name not in ds]
        if missing:
            raise KeyError(
                "iceGrowth file %s is missing required variable(s): %s"
                % (file_path, ", ".join(missing))
            )
        Ns = ds.sizes["species"]
        timeList = ds.time.values
        temperature = ds.temperature.values
        RH = ds.RH.values
        Dp_all = ds.Dp.values
        n_conc_all = np.nan_to_num(ds.n_conc.values, nan = 0.0)
        particle_present = dataset_particle_present(ds, Dp_all, n_conc_all)
        n_conc_all = np.where(particle_present, n_conc_all, 0.0)
        frozen_all = clean_frozen_values(ds.frozen.values) & particle_present
        particle_modes = clean_particle_modes(ds.aero_particle_modes.values)
        species_names = get_attr_names(ds.species)
        mode_names = get_attr_names(ds.modes)
        mode_values = ds.modes.values
        aero_mass = np.nan_to_num(ds.aero_mass.values, nan = 0.0)
        particle_ids = ds.particle_ids.values if "particle_ids" in ds else ds.particles.values

        INP_part_ind = np.full(particle_modes.shape[1], False)
        for INP_modeName in INP_modeName_list:
            if INP_modeName not in mode_names:
                continue
            INP_mode_id = mode_values[mode_names.index(INP_modeName)]
            INP_part_ind = INP_part_ind | (particle_modes[0] == INP_mode_id)
        INP_part_ind = INP_part_ind & particle_present[0]
        non_INP_part_ind = (~INP_part_ind) & particle_present[0]

        computational_particle_counts = {
            "INP": computational_particle_status_counts(
                INP_part_ind, particle_present, frozen_all, Dp_all
            ),
            "non-INP": computational_particle_status_counts(
                non_INP_part_ind, particle_present, frozen_all, Dp_all
            ),
        }

        Dp_INP = Dp_all[:, INP_part_ind]
        phi_INP = ds.phi.values[:, INP_part_ind]
        frozen_INP = frozen_all[:, INP_part_ind]
        n_conc_INP = n_conc_all[:, INP_part_ind]
        present_INP = particle_present[:, INP_part_ind]
        particle_ids_INP = particle_ids[INP_part_ind]
        Dp_dry_INP = Dp_all[0, INP_part_ind]
        mass_INP = aero_mass[0][:, INP_part_ind]

        Dp_back = Dp_all[:, non_INP_part_ind]
        n_conc_back = n_conc_all[:, non_INP_part_ind]
        Dp_dry_back = Dp_all[0, non_INP_part_ind]

        ice_numconc = weighted_bool_sum(frozen_INP, n_conc_INP)
        total_INP_numconc = n_conc_INP.sum(axis = 1)
        ff_INP = np.divide(ice_numconc, total_INP_numconc, out = np.zeros_like(ice_numconc), where = total_INP_numconc != 0)

        if Dp_INP.shape[1] > 0:
            with np.errstate(invalid = "ignore"):
                activated = Dp_INP**3 >= 60 * Dp_dry_INP**3
            INP_is_activated = np.any(activated & present_INP, axis = 0)
            activated_INP_numconc = (activated * n_conc_INP).sum(axis = 1)
        else:
            INP_is_activated = np.array([], dtype = bool)
            activated_INP_numconc = np.zeros(len(timeList))
        INP_is_frozen = frozen_INP[-1] if frozen_INP.shape[1] > 0 else np.array([], dtype = bool)
        frac_activate = np.divide(
            activated_INP_numconc,
            total_INP_numconc,
            out = np.zeros_like(activated_INP_numconc),
            where = total_INP_numconc != 0,
        )
        ff_activate = np.divide(ff_INP, frac_activate, out = np.zeros_like(ff_INP), where = frac_activate != 0)

        with np.errstate(invalid = "ignore"):
            drop_numconc = ((Dp_all**3 >= 10 * Dp_all[0]**3) * n_conc_all).sum(axis = 1)

        last_frozen_INP_ind = frozen_INP[-1, :] & present_INP[-1, :]
        Dp_ice = Dp_INP[-1, last_frozen_INP_ind]
        phi_ice = phi_INP[-1, last_frozen_INP_ind]
        n_conc_ice = n_conc_INP[-1, last_frozen_INP_ind]

        output = {
            "time": timeList,
            "temperature": temperature,
            "RH": RH,
            "ice_numconc": ice_numconc,
            "drop_numconc": drop_numconc,
            "activated_INP_numconc": activated_INP_numconc,
            "ff_INP": ff_INP,
            "frac_activate": frac_activate,
            "ff_activate": ff_activate,
            "mass_INP": mass_INP,
            "is_activated": INP_is_activated,
            "is_frozen": INP_is_frozen,
            "species_names": species_names,
            "Dp_INP": Dp_INP,
            "phi_INP": phi_INP,
            "frozen_INP": frozen_INP,
            "present_INP": present_INP,
            "n_conc_INP": n_conc_INP,
            "particle_ids_INP": particle_ids_INP,
            "Dp_back": Dp_back,
            "n_conc_back": n_conc_back,
            "Dp_ice": Dp_ice,
            "phi_ice": phi_ice,
            "n_conc_ice": n_conc_ice,
            "Dp_dry_INP": Dp_dry_INP,
            "Dp_dry_back": Dp_dry_back,
            "computational_particle_counts": computational_particle_counts,
        }

    output.update(compute_bin_stats([output]))
    return output


def compute_bin_stats(output_list):
    rep = output_list[0]
    Ns = len(rep["species_names"])
    eps = 1e-12

    Dp_INP = np.concatenate([output["Dp_INP"] for output in output_list], axis = 1)
    frozen_INP = np.concatenate([output["frozen_INP"] for output in output_list], axis = 1)
    present_INP = np.concatenate([output["present_INP"] for output in output_list], axis = 1)
    n_conc_INP = np.concatenate([output["n_conc_INP"] for output in output_list], axis = 1)
    mass_INP = np.concatenate([output["mass_INP"] for output in output_list], axis = 1)
    Dp_dry_INP = np.concatenate([output["Dp_dry_INP"] for output in output_list])

    Dp_back = np.concatenate([output["Dp_back"] for output in output_list], axis = 1)
    n_conc_back = np.concatenate([output["n_conc_back"] for output in output_list], axis = 1)
    Dp_dry_back = np.concatenate([output["Dp_dry_back"] for output in output_list])

    Dp_ice = np.concatenate([output["Dp_ice"] for output in output_list])
    phi_ice = np.concatenate([output["phi_ice"] for output in output_list])
    n_conc_ice = np.concatenate([output["n_conc_ice"] for output in output_list])

    counts_iceDp, bin_edges_iceDp = np.histogram(
        finite_log10(Dp_ice),
        weights = n_conc_ice[np.isfinite(Dp_ice) & (Dp_ice > 0)],
        bins = N_bins_iceDp,
        range = ICE_DP_LOG_RANGE,
    )
    valid_phi = np.isfinite(phi_ice) & (phi_ice > 0)
    counts_ln_phi, bin_edges_ln_phi = np.histogram(
        np.log(phi_ice[valid_phi]),
        weights = n_conc_ice[valid_phi],
        bins = N_bins_phi,
        range = LN_PHI_RANGE,
    )
    bin_centers_iceDp = 0.5 * (bin_edges_iceDp[1:] + bin_edges_iceDp[:-1])
    bin_centers_ln_phi = 0.5 * (bin_edges_ln_phi[1:] + bin_edges_ln_phi[:-1])

    valid_dry_INP = np.isfinite(Dp_dry_INP) & (Dp_dry_INP > 0)
    log10Dp_dry_INP = np.full_like(Dp_dry_INP, np.nan, dtype = float)
    log10Dp_dry_INP[valid_dry_INP] = np.log10(Dp_dry_INP[valid_dry_INP])
    counts, bin_edges = np.histogram(
        log10Dp_dry_INP[valid_dry_INP],
        weights = n_conc_INP[0, valid_dry_INP],
        bins = N_bins,
        range = DP_LOG_RANGE,
    )
    bin_centers = 0.5 * (bin_edges[1:] + bin_edges[:-1])
    bin_indices = np.digitize(log10Dp_dry_INP, bin_edges) - 1
    bin_indices = np.where(bin_indices >= N_bins, N_bins - 1, bin_indices)

    bins_percent_activated = []
    bins_percent_frozen_in_activated = []
    bins_percent_frozen = []
    bins_numconc = []
    bins_species_mass = []

    for i_bins in range(N_bins):
        ibin_part_index = np.where((bin_indices == i_bins) & valid_dry_INP)[0]
        if len(ibin_part_index) >= 1:
            Dp_INP_ibin = Dp_INP[:, ibin_part_index]
            Dp_dry_INP_ibin = Dp_dry_INP[ibin_part_index]
            present_ibin = present_INP[:, ibin_part_index]
            weights = n_conc_INP[0, ibin_part_index]
            bin_species_mass = (mass_INP[:, ibin_part_index] * weights[np.newaxis, :]).sum(axis = 1)
            with np.errstate(invalid = "ignore"):
                activate = (Dp_INP_ibin**3 >= 60 * Dp_dry_INP_ibin**3) & present_ibin
            is_activate = np.any(activate, axis = 0)
            is_frozen = frozen_INP[-1, ibin_part_index]
            activate_particle_number = np.sum(is_activate * weights)
            ibin_particle_number = np.sum(weights)
            frozen_number = np.sum(is_frozen * weights)
            activate_frozen_number = np.sum((is_activate & is_frozen) * weights)
            percent_activated = activate_particle_number / (ibin_particle_number + eps)
            percent_frozen_in_activated = activate_frozen_number / (activate_particle_number + eps)
            percent_frozen = frozen_number / (ibin_particle_number + eps)
        else:
            percent_activated = 0.0
            percent_frozen_in_activated = 0.0
            percent_frozen = 0.0
            ibin_particle_number = 0.0
            bin_species_mass = np.zeros((Ns))

        bins_percent_activated.append(percent_activated)
        bins_percent_frozen_in_activated.append(percent_frozen_in_activated)
        bins_percent_frozen.append(percent_frozen)
        bins_numconc.append(ibin_particle_number)
        bins_species_mass.append(bin_species_mass)

    valid_dry_back = np.isfinite(Dp_dry_back) & (Dp_dry_back > 0)
    log10Dp_dry_back = np.full_like(Dp_dry_back, np.nan, dtype = float)
    log10Dp_dry_back[valid_dry_back] = np.log10(Dp_dry_back[valid_dry_back])
    counts_backDp, bin_edges_backDp = np.histogram(
        log10Dp_dry_back[valid_dry_back],
        weights = n_conc_back[0, valid_dry_back],
        bins = N_bins_back,
        range = DP_LOG_RANGE,
    )
    bin_centers_backDp = 0.5 * (bin_edges_backDp[1:] + bin_edges_backDp[:-1])
    bin_indices_back = np.digitize(log10Dp_dry_back, bin_edges_backDp) - 1
    bin_indices_back = np.where(bin_indices_back >= N_bins_back, N_bins_back - 1, bin_indices_back)

    bins_percent_activated_back = []
    bins_numconc_back = []
    for i_bins in range(N_bins_back):
        ibin_part_index = np.where((bin_indices_back == i_bins) & valid_dry_back)[0]
        if len(ibin_part_index) >= 1:
            Dp_back_ibin = Dp_back[:, ibin_part_index]
            Dp_dry_back_ibin = Dp_dry_back[ibin_part_index]
            with np.errstate(invalid = "ignore"):
                activate = Dp_back_ibin**3 >= 60 * Dp_dry_back_ibin**3
            is_activate = np.any(activate, axis = 0)
            weights = n_conc_back[0, ibin_part_index]
            activate_particle_number = np.sum(is_activate * weights)
            ibin_particle_number = np.sum(weights)
            percent_activated = activate_particle_number / (ibin_particle_number + eps)
        else:
            percent_activated = 0.0
            ibin_particle_number = 0.0
        bins_percent_activated_back.append(percent_activated)
        bins_numconc_back.append(ibin_particle_number)

    return {
        "bin_centers": bin_centers,
        "bins_numconc": np.array(bins_numconc),
        "bins_species_mass": np.array(bins_species_mass),
        "bins_percent_activated": np.array(bins_percent_activated),
        "bins_percent_frozen_in_activated": np.array(bins_percent_frozen_in_activated),
        "bins_percent_frozen": np.array(bins_percent_frozen),
        "bin_centers_ln_phi": bin_centers_ln_phi,
        "counts_ln_phi": counts_ln_phi,
        "bin_centers_backDp": bin_centers_backDp,
        "bins_percent_activated_back": np.array(bins_percent_activated_back),
        "bins_numconc_back": np.array(bins_numconc_back),
        "counts_iceDp": counts_iceDp,
        "bin_centers_iceDp": bin_centers_iceDp,
    }


def compute_exp(display_value, chi):
    if SPREAD_MODE == "repeat":
        return compute_exp_pooled_repeats(display_value, chi)

    case_parameters = build_case_parameters(display_value, chi)
    caseName = compute_case_name(display_value, chi)
    case_dir = OutDir / caseName
    file_paths, is_ensemble = find_summary_files(case_dir)
    output_list = [compute_exp_file(file_path) for file_path in file_paths]
    particle_files = find_particle_files(case_dir)

    output = output_list[0].copy()
    output.update(compute_bin_stats(output_list))
    output["computational_particle_counts"] = aggregate_computational_particle_counts(output_list)
    output["is_ensemble"] = is_ensemble
    output["members"] = [particle_member_from_file(file_path) for file_path in file_paths]
    output["particle_members_available"] = sorted(particle_files.keys())
    output["particle_member"] = None
    output["caseName"] = caseName
    output["case_dir"] = str(case_dir)
    output["case_params"] = case_parameters
    output["display_param"] = DISPLAY_PARAM
    output["display_value"] = str(display_value)
    output["multi_particle_summary"] = compute_multi_particle_summary(output_list, case_parameters)
    output = add_timeseries_spread(output, output_list)
    return output, particle_files


def compute_exp_pooled_repeats(display_value, chi):
    """SPREAD_MODE == 'repeat': the aggregate/summary pages pool every config
    repeat (the band = spread across per-repeat member means), while the
    particle-resolved detail pages use the single DETAIL_REPEAT (default first
    config repeat, selectable via --n_repeat)."""
    per_repeat_output_lists = []
    first_case = None
    for repeat_value in POOLED_REPEAT_VALUES:
        try:
            caseName = compute_case_name(display_value, chi, n_repeat_value = repeat_value)
            case_dir = OutDir / caseName
            file_paths, _ = find_summary_files(case_dir)
        except (KeyError, FileNotFoundError) as exc:
            print(
                "Warning: skipping repeat %s for %s chi=%s (%s)"
                % (repeat_value, display_value_label(display_value), chi_key(chi), exc)
            )
            continue
        per_repeat_output_lists.append(
            [compute_exp_file(file_path) for file_path in file_paths]
        )
        if first_case is None:
            first_case = (caseName, case_dir)

    if not per_repeat_output_lists:
        raise FileNotFoundError(
            "No repeat case with iceGrowth output found for %s chi=%s (repeats: %s)"
            % (display_value_label(display_value), chi_key(chi), ",".join(POOLED_REPEAT_VALUES))
        )

    all_outputs = [member for output_list in per_repeat_output_lists for member in output_list]

    # Particle-resolved detail pages come from the DETAIL_REPEAT case, not the
    # pool. If that repeat is missing for this cell the aggregate pages still
    # render; only the particle pages go blank here.
    particle_files = {}
    try:
        detail_caseName = compute_case_name(display_value, chi, n_repeat_value = DETAIL_REPEAT)
        detail_dir = OutDir / detail_caseName
        particle_files = find_particle_files(detail_dir)
    except (KeyError, FileNotFoundError) as exc:
        print(
            "Warning: detail repeat %s unavailable for %s chi=%s (%s); "
            "particle pages blank for this cell."
            % (DETAIL_REPEAT, display_value_label(display_value), chi_key(chi), exc)
        )
        detail_caseName, detail_dir = first_case
    detail_members = sorted(particle_files.keys())

    case_parameters = build_case_parameters(
        display_value, chi, n_repeat_value = DETAIL_REPEAT
    )
    case_parameters["n_repeat"] = "spread(pooled %s);detail(repeat%s)" % (
        ",".join(POOLED_REPEAT_VALUES), DETAIL_REPEAT
    )

    output = all_outputs[0].copy()
    output.update(compute_bin_stats(all_outputs))
    output["computational_particle_counts"] = aggregate_computational_particle_counts(all_outputs)
    output["is_ensemble"] = len(all_outputs) > 1
    output["members"] = detail_members
    output["particle_members_available"] = detail_members
    output["particle_member"] = None
    output["caseName"] = detail_caseName
    output["case_dir"] = str(detail_dir)
    output["case_params"] = case_parameters
    output["display_param"] = DISPLAY_PARAM
    output["display_value"] = str(display_value)
    output["multi_particle_summary"] = compute_multi_particle_summary(all_outputs, case_parameters)
    output = add_repeat_timeseries_spread(output, per_repeat_output_lists)
    return output, particle_files


def compute_particle_exp(summary_output, member_id, particle_file):
    output = compute_exp_file(particle_file)
    output["is_ensemble"] = summary_output["is_ensemble"]
    output["members"] = summary_output["members"]
    output["particle_members_available"] = summary_output["particle_members_available"]
    output["particle_member"] = member_id
    output["caseName"] = summary_output["caseName"]
    output["case_dir"] = summary_output["case_dir"]
    output["case_params"] = summary_output["case_params"]
    output["display_param"] = summary_output["display_param"]
    output["display_value"] = summary_output["display_value"]
    return output


# Fields of a summary output that compute_particle_exp reads; only these are
# shipped to particle-phase workers so the big per-cell arrays never cross the
# pipe.
_PARTICLE_META_KEYS = (
    "is_ensemble", "members", "particle_members_available", "caseName",
    "case_dir", "case_params", "display_param", "display_value",
)


def _map_cells(worker_fn, tasks, workers, on_result):
    """Run worker_fn over tasks, calling on_result(result) in task order.

    Serial when workers <= 1 or there is a single task (identical to the legacy
    loops). Otherwise an explicit fork Pool so children inherit the already
    configured module globals (spawn would re-import the module but never re-run
    apply_cli_overrides/configure_experiments). The context manager guarantees
    the Pool is closed before this returns, so no figure/PDF drawing overlaps a
    live worker pool."""
    n = min(max(workers, 1), max(len(tasks), 1))
    if n <= 1 or len(tasks) <= 1:
        for task in tasks:
            on_result(worker_fn(task))
        return
    ctx = multiprocessing.get_context("fork")
    with ctx.Pool(processes = n) as pool:
        for result in pool.imap(worker_fn, tasks):  # imap: order-preserving, streaming
            on_result(result)


def _load_summary_cell(task):
    display_value, chi = task
    key = chi_key(chi)
    try:
        output, particle_files = compute_exp(display_value, chi = chi)
        return (display_value, key, output, particle_files, None)
    except Exception as exc:  # one bad cell must not abort the whole map
        return (display_value, key, None, {}, str(exc))


def _load_particle_cell(task):
    display_value, chi, member_id, summary_meta, particle_file = task
    key = chi_key(chi)
    if summary_meta is None:
        return (display_value, key, None, None)
    if particle_file is None:
        return (display_value, key, None, "missing_member")
    try:
        output = compute_particle_exp(summary_meta, member_id, particle_file)
        return (display_value, key, output, None)
    except Exception as exc:
        return (display_value, key, None, str(exc))


def load_experiments():
    data_exps = {display_value: {} for display_value in DISPLAY_VALUES}
    particle_file_maps = {display_value: {} for display_value in DISPLAY_VALUES}
    tasks = [(display_value, chi) for chi in chi_list for display_value in DISPLAY_VALUES]

    def _store(result):
        display_value, key, output, particle_files, err = result
        data_exps[display_value][key] = output
        particle_file_maps[display_value][key] = particle_files
        if err is None:
            print("Loaded %s chi=%s" % (display_value_label(display_value), key))
        else:
            print("Warning! failed to access the experiment: %s chi=%s (%s)"
                  % (display_value_label(display_value), key, err))

    _map_cells(_load_summary_cell, tasks, LOAD_WORKERS, _store)

    particle_members = resolve_particle_members(particle_file_maps)
    return data_exps, particle_file_maps, particle_members


def load_particle_experiments(member_id, data_exps, particle_file_maps):
    member_data_exps = {display_value: {} for display_value in DISPLAY_VALUES}
    tasks = []
    for chi in chi_list:
        for display_value in DISPLAY_VALUES:
            key = chi_key(chi)
            summary_output = data_exps[display_value][key]
            summary_meta = (None if summary_output is None
                            else {k: summary_output[k] for k in _PARTICLE_META_KEYS})
            particle_file = particle_file_maps[display_value][key].get(member_id)
            tasks.append((display_value, chi, member_id, summary_meta, particle_file))

    def _store(result):
        display_value, key, output, err = result
        member_data_exps[display_value][key] = output
        if err == "missing_member":
            print(
                "Warning: particle member %s not found for %s chi=%s; leaving subplot empty."
                % (member_id, display_value_label(display_value), key)
            )
        elif err is not None:
            print(
                "Warning! failed to load particle member %s for %s chi=%s (%s)"
                % (member_id, display_value_label(display_value), key, err)
            )

    _map_cells(_load_particle_cell, tasks, LOAD_WORKERS, _store)
    return member_data_exps


def species_groups_for_dataset(species_names):
    groups = []
    for group_name in PLOT_SPECIES_GROUPS:
        if group_name not in SPECIES_GROUPS:
            continue
        members = [name for name in SPECIES_GROUPS[group_name] if name in species_names]
        if members and group_name not in [item[0] for item in groups]:
            groups.append((group_name, members, SPECIES_COLORS.get(group_name, None)))
    return groups


def group_species_ratio(mass_values, species_names, groups):
    species_ratio = np.zeros((len(groups), mass_values.shape[1]))
    for i_group, (group_name, members, color) in enumerate(groups):
        for member_name in members:
            species_ratio[i_group, :] += mass_values[species_names.index(member_name), :]
    species_sum = species_ratio.sum(axis = 0, keepdims = True)
    return np.divide(species_ratio, species_sum, out = np.zeros_like(species_ratio), where = species_sum != 0)


def multi_particle_sort_group(groups, case_parameters):
    if not groups:
        return None, None

    target_group_name = str(case_parameters.get("species2", ""))
    for i_group, (group_name, members, color) in enumerate(groups):
        if group_name == target_group_name:
            return i_group, group_name

    fallback_index = len(groups) - 1
    fallback_name = groups[fallback_index][0]
    print(
        "Warning: species2 group %r is unavailable for multi-ensemble particle sorting; using %r."
        % (target_group_name, fallback_name)
    )
    return fallback_index, fallback_name


def empty_multi_particle_summary(species_names, groups, sort_group_name):
    return {
        "species_names": species_names,
        "group_names": [group[0] for group in groups],
        "group_colors": [group[2] for group in groups],
        "sort_group_name": sort_group_name,
        "species_ratio": np.zeros((len(groups), 0)),
        "sort_ratio": np.array([]),
        "activation_time": np.array([]),
        "frozen_time": np.array([]),
        "initial_aerosol_Dp_um": np.array([]),
        "initial_ice_Dp_um": np.array([]),
        "final_ice_Dp_um": np.array([]),
        "final_ln_phi": np.array([]),
        "particle_count": 0,
    }


def first_true_times_and_indices(time_values, flags):
    count = flags.shape[1]
    has_true = np.any(flags, axis = 0)
    first_index = np.full(count, -1, dtype = int)
    first_index[has_true] = np.argmax(flags[:, has_true], axis = 0)
    first_time = np.full(count, np.nan, dtype = float)
    first_time[has_true] = time_values[first_index[has_true]]
    return first_time, first_index


def compute_multi_particle_summary(output_list, case_parameters):
    rep = output_list[0]
    species_names = rep["species_names"]
    groups = species_groups_for_dataset(species_names)
    sort_group_index, sort_group_name = multi_particle_sort_group(groups, case_parameters)
    if not groups:
        return empty_multi_particle_summary(species_names, groups, sort_group_name)

    collected = {
        "species_ratio": [],
        "sort_ratio": [],
        "activation_time": [],
        "frozen_time": [],
        "initial_aerosol_Dp_um": [],
        "initial_ice_Dp_um": [],
        "final_ice_Dp_um": [],
        "final_ln_phi": [],
    }

    for output in output_list:
        time_values = output["time"]
        Dp_INP = output["Dp_INP"]
        phi_INP = output["phi_INP"]
        frozen_INP = output["frozen_INP"]
        present_INP = output["present_INP"]
        mass_INP = output["mass_INP"]
        Dp_dry_INP = output["Dp_dry_INP"]

        final_frozen = frozen_INP[-1, :] & present_INP[-1, :]
        if not np.any(final_frozen):
            continue

        particle_index = np.where(final_frozen)[0]
        with np.errstate(invalid = "ignore"):
            activated = (Dp_INP**3 >= 60 * Dp_dry_INP**3) & present_INP

        activation_time, _ = first_true_times_and_indices(time_values, activated[:, particle_index])
        frozen_time, frozen_index = first_true_times_and_indices(time_values, frozen_INP[:, particle_index] & present_INP[:, particle_index])

        initial_ice_Dp_um = np.full(len(particle_index), np.nan, dtype = float)
        valid_frozen_index = frozen_index >= 0
        if np.any(valid_frozen_index):
            initial_ice_Dp_um[valid_frozen_index] = (
                Dp_INP[frozen_index[valid_frozen_index], particle_index[valid_frozen_index]] * 1.0e6
            )

        initial_aerosol_Dp_um = Dp_dry_INP[particle_index] * 1.0e6
        final_ice_Dp_um = Dp_INP[-1, particle_index] * 1.0e6
        final_phi = phi_INP[-1, particle_index]
        final_ln_phi = np.full(len(particle_index), np.nan, dtype = float)
        valid_phi = np.isfinite(final_phi) & (final_phi > 0)
        final_ln_phi[valid_phi] = np.log(final_phi[valid_phi])

        species_ratio = group_species_ratio(mass_INP[:, particle_index], species_names, groups)
        collected["species_ratio"].append(species_ratio)
        collected["sort_ratio"].append(species_ratio[sort_group_index, :])
        collected["activation_time"].append(activation_time)
        collected["frozen_time"].append(frozen_time)
        collected["initial_aerosol_Dp_um"].append(initial_aerosol_Dp_um)
        collected["initial_ice_Dp_um"].append(initial_ice_Dp_um)
        collected["final_ice_Dp_um"].append(final_ice_Dp_um)
        collected["final_ln_phi"].append(final_ln_phi)

    if not collected["sort_ratio"]:
        return empty_multi_particle_summary(species_names, groups, sort_group_name)

    summary = {
        "species_names": species_names,
        "group_names": [group[0] for group in groups],
        "group_colors": [group[2] for group in groups],
        "sort_group_name": sort_group_name,
        "species_ratio": np.concatenate(collected["species_ratio"], axis = 1),
    }
    for key in ["sort_ratio", "activation_time", "frozen_time", "initial_aerosol_Dp_um", "initial_ice_Dp_um", "final_ice_Dp_um", "final_ln_phi"]:
        summary[key] = np.concatenate(collected[key])
    summary["particle_count"] = len(summary["sort_ratio"])
    return summary


def plot_bin(ax, output):
    bin_centers = output["bin_centers"]
    bins_numconc = output["bins_numconc"]
    bins_percent_activated = output["bins_percent_activated"]
    bins_percent_frozen = output["bins_percent_frozen"]
    width = bin_bar_width(bin_centers)

    ax.bar(bin_centers + 6, bins_numconc, width = width, color = "gray", label = "inactivated")
    ax.bar(bin_centers + 6, bins_numconc * bins_percent_activated, width = width, color = "green", label = "activated")
    ax.bar(bin_centers + 6, bins_numconc * bins_percent_frozen, width = width, color = "skyblue", label = "frozen")
    ax = mod_xlabel_to_log(ax, dig = 1, isint = False)
    ax.legend()
    return ax


def plot_bin_species(ax, output):
    bin_centers = output["bin_centers"]
    bins_numconc = output["bins_numconc"]
    bins_species_mass = output["bins_species_mass"]
    species_names = output["species_names"]
    groups = species_groups_for_dataset(species_names)
    if not groups:
        return ax

    Nbin = bins_species_mass.shape[0]
    species_total_mass = np.zeros((Nbin, len(groups)))
    for i_group, (group_name, members, color) in enumerate(groups):
        for member_name in members:
            i_spec = species_names.index(member_name)
            species_total_mass[:, i_group] += bins_species_mass[:, i_spec]

    species_mass_sum = species_total_mass.sum(axis = 1, keepdims = True)
    species_mass_ratio = np.divide(species_total_mass, species_mass_sum, out = np.zeros_like(species_total_mass), where = species_mass_sum != 0)
    species_bar = bins_numconc[:, np.newaxis] * species_mass_ratio
    species_total_mass_sum = species_total_mass.sum()
    species_total_mass_ratio = np.divide(
        species_total_mass.sum(axis = 0),
        species_total_mass_sum,
        out = np.zeros(len(groups)),
        where = species_total_mass_sum != 0,
    )
    active_group_indices = np.where(species_total_mass_ratio >= SPECIES_LABEL_MIN_RATIO)[0]
    groups = [groups[i_group] for i_group in active_group_indices]
    species_bar = species_bar[:, active_group_indices]
    species_total_mass_ratio = species_total_mass_ratio[active_group_indices]

    bottom = np.zeros(Nbin)
    width = bin_bar_width(bin_centers)
    for i_group, (group_name, members, color) in enumerate(groups):
        ax.bar(bin_centers + 6, species_bar[:, i_group], bottom = bottom, color = color, label = group_name, alpha = 0.55, width = width)
        bottom += species_bar[:, i_group]

    if groups:
        ax.legend(loc = "upper left")
    ax = mod_xlabel_to_log(ax, dig = 1, isint = False)
    s_x = 0.98
    s_y = 0.98
    d_y = 0.05
    ax.text(s_x, s_y, "Total mass ratio:", va = "top", ha = "right", transform = ax.transAxes)
    for i_group, (group_name, members, color) in enumerate(groups):
        s_y -= d_y
        ax.text(
            s_x,
            s_y,
            "%s: %.1f %%" % (group_name, species_total_mass_ratio[i_group] * 100),
            va = "top",
            ha = "right",
            transform = ax.transAxes,
            color = color,
        )
    return ax


def draw_species_ratio(fig, ax, species_ratio, group_names, group_colors, skip = 1, is_activated = None, is_frozen = None, Dp = None):
    Ns, Np = species_ratio.shape
    if Np == 0:
        return fig, ax
    p_ind = np.argsort(species_ratio[0])[::skip]
    aerosol_index = [str(i) for i in range(1, len(p_ind) + 1)]
    bottom = np.zeros(len(p_ind))
    alpha_list = None

    if Dp is not None and len(Dp) > 0:
        logDp = np.log10(Dp[p_ind])
        min_logDp = np.nanmin(logDp)
        max_logDp = np.nanmax(logDp)
        if max_logDp - min_logDp < 1e-6:
            alpha_list = np.ones_like(logDp)
        else:
            alpha_list = (logDp - min_logDp) / (max_logDp - min_logDp)

    for i_spec in range(Ns):
        bars = ax.bar(
            aerosol_index,
            species_ratio[i_spec, p_ind] * 100,
            bottom = bottom,
            color = group_colors[i_spec],
            label = group_names[i_spec],
            alpha = 1.0,
            width = 0.5,
        )
        if alpha_list is not None:
            for bar, alpha in zip(bars, alpha_list):
                bar.set_alpha(alpha)
        bottom += species_ratio[i_spec, p_ind] * 100

    flag_length = 10
    if is_activated is not None:
        ax.bar(aerosol_index, is_activated[p_ind] * flag_length, bottom = bottom, width = 0.5, color = "green")
        bottom += np.full((len(p_ind)), flag_length)
    if is_frozen is not None:
        ax.bar(aerosol_index, is_frozen[p_ind] * flag_length, bottom = bottom, width = 0.5, color = "skyblue")
    return fig, ax


def draw_TSs(fig, data_exps):
    local_label_fontsize = 16
    local_tick_fontsize = 14
    chis_list = plot_chi_list
    n_cols = len(DISPLAY_VALUES)
    all_axes = []
    twinx_axes = []
    fig.subplots_adjust(bottom = 0.14, wspace = 0.28)

    def plot_ts(ax, time, output, key, color, label = None, scale = 1.0):
        if output.get("is_ensemble", False):
            mean = output[key + "_mean"] * scale
            low = output[key + "_spread_low"] * scale
            high = output[key + "_spread_high"] * scale
            ax.plot(time, mean, color = color, label = label)
            ax.fill_between(time, low, high, color = color, alpha = 0.2, linewidth = 0)
        else:
            ax.plot(time, output[key] * scale, color = color, label = label)

    def plot_display_value(display_value, col):
        ax_TRH = fig.add_subplot(3, n_cols, col + 1)
        axt_TRH = ax_TRH.twinx()
        ax_drop = fig.add_subplot(3, n_cols, n_cols + col + 1)
        ax_ice = fig.add_subplot(3, n_cols, 2 * n_cols + col + 1)
        all_axes.extend([ax_TRH, ax_drop, ax_ice])
        twinx_axes.append(axt_TRH)

        max_RH = -np.inf
        has_data = False
        first_output = None
        for ind, chi in enumerate(chis_list):
            res = data_exps[display_value].get(chi_key(chi))
            if res is None:
                continue
            has_data = True
            if first_output is None:
                first_output = res
            time = res["time"]
            if ind == 0:
                plot_ts(ax_TRH, time, res, "temperature", "red")
            if res.get("is_ensemble", False):
                rh_mean = res["RH_mean"] * 100
                rh_low = res["RH_spread_low"] * 100
                rh_high = res["RH_spread_high"] * 100
                axt_TRH.plot(time, rh_mean, color = iceColor[int(chi * 10)])
                axt_TRH.fill_between(time, rh_low, rh_high, color = iceColor[int(chi * 10)], alpha = 0.2, linewidth = 0)
                max_RH = max(max_RH, rh_high.max())
            else:
                axt_TRH.plot(time, res["RH"] * 100, color = iceColor[int(chi * 10)])
                max_RH = max(max_RH, res["RH"].max() * 100)
            plot_ts(ax_ice, time, res, "ice_numconc", iceColor[int(chi * 10)], label = "$\\chi$=%.0f %%" % (chi * 100))
            plot_ts(ax_drop, time, res, "drop_numconc", dropColor[int(chi * 10)], label = str(chi))

        ax_TRH.grid(linestyle = "dashed", linewidth = 0.2)
        ax_ice.grid(linestyle = "dashed", linewidth = 0.2)
        ax_drop.grid(linestyle = "dashed", linewidth = 0.2)
        if has_data:
            ax_TRH.text(0.98, 0.98, "max RH: %.2f %%" % (max_RH), transform = ax_TRH.transAxes, color = "blue", va = "top", ha = "right", fontsize = local_label_fontsize)
        if has_labeled_artists(ax_ice):
            ax_ice.legend()
        ax_ice.set_xlabel("Time (s)", fontsize = local_label_fontsize)
        ax_TRH.set_title(display_value_label(display_value))
        ax_TRH.tick_params(axis = "x", labelbottom = False)
        ax_drop.tick_params(axis = "x", labelbottom = False)
        axt_TRH.set_ylim([95, 105])
        if col == 0:
            ax_TRH.set_ylabel("Temperature (K)", fontsize = local_label_fontsize)
            ax_drop.set_ylabel("Number conc. ($m^{-3}$)", fontsize = local_label_fontsize)
            ax_ice.set_ylabel("Number conc. ($m^{-3}$)", fontsize = local_label_fontsize)
        if col == n_cols - 1:
            axt_TRH.set_ylabel("RH (%)", fontsize = local_label_fontsize)
        if has_data:
            background(ax_ice, background_file_for_output(first_output, "snow"), alpha = 0.3)
            background(ax_drop, background_file_for_output(first_output, "droplet"), alpha = 0.4)
        return has_data

    for col, display_value in enumerate(DISPLAY_VALUES):
        plot_display_value(display_value, col)

    for ax in all_axes + twinx_axes:
        set_tick_font(ax, local_tick_fontsize)
    add_fixed_params_footer(fig)


def computational_particle_count_text(output):
    counts = output["computational_particle_counts"]
    lines = []
    for group_name in ["INP", "non-INP"]:
        group_counts = counts[group_name]
        lines.append(
            "%s comp.: total=%s, frozen=%s, activated=%s"
            % (
                group_name,
                format(group_counts["total"], ",d"),
                format(group_counts["frozen"], ",d"),
                format(group_counts["activated"], ",d"),
            )
        )
    return "\n".join(lines)


def draw_bin_grid(fig, data_exps, plot_func, show_computational_particle_counts = False):
    n_rows = len(plot_chi_list)
    n_cols = len(DISPLAY_VALUES)
    if show_computational_particle_counts:
        fig.subplots_adjust(bottom = 0.10, wspace = 0.25, hspace = 0.72)
    else:
        fig.subplots_adjust(wspace = 0.25, hspace = 0.18)
    for row, chi in enumerate(plot_chi_list):
        key = chi_key(chi)
        for col, display_value in enumerate(DISPLAY_VALUES):
            ax = fig.add_subplot(n_rows, n_cols, row * n_cols + col + 1)
            output = data_exps[display_value].get(key)
            if row == 0:
                ax.set_title(display_value_label(display_value))
            if output is not None:
                plot_func(ax, output)
                ticks = ax.get_xticks()
                ax.set_xticks(ticks[::2])
                background(ax, background_file_for_output(output, "snow"), alpha = 0.3)
                if show_computational_particle_counts:
                    ax.text(
                        0.5,
                        -0.34,
                        computational_particle_count_text(output),
                        transform = ax.transAxes,
                        ha = "center",
                        va = "top",
                        fontsize = max(8, tick_fontsize - 3),
                        linespacing = 1.25,
                        clip_on = False,
                    )
            set_tick_font(ax, tick_fontsize)
            if col == 0:
                ax.set_ylabel("$\\chi$ = %d %%\nNumber conc. ($m^{-3}$)" % (chi * 100), fontsize = label_fontsize)
            if row == n_rows - 1:
                ax.set_xlabel("Dry diameter ($\\mu m$)", fontsize = label_fontsize)
            else:
                ax.tick_params(axis = "x", labelbottom = False)


def draw_bins(fig, data_exps):
    draw_bin_grid(fig, data_exps, plot_bin, show_computational_particle_counts = True)


def draw_INP_bins_species(fig, data_exps):
    draw_bin_grid(fig, data_exps, plot_bin_species)


def draw_phi_Dp_maps(fig, data_exps):
    fig.subplots_adjust(left = 0.12)
    panel_defs = [
        ("Ice shape parameter $\\ln \\phi$", "counts_ln_phi", "bin_centers_ln_phi", "Blues"),
        ("Ice diameter ($\\mu m$)", "counts_iceDp", "bin_centers_iceDp", "Blues"),
    ]
    for row, display_value in enumerate(DISPLAY_VALUES):
        for col, (xlabel, count_key, center_key, cmap) in enumerate(panel_defs):
            ax = fig.add_subplot(len(DISPLAY_VALUES), 2, row * 2 + col + 1)
            if row == 0:
                ax.set_title(xlabel, fontsize = label_fontsize)
            if col == 0:
                ylabel = "%s\nMixing state index $\\chi$" % display_value_label(display_value)
            else:
                ylabel = None

            bin_map = []
            centers = None
            for chi in chi_list:
                output = data_exps[display_value][chi_key(chi)]
                if output is None:
                    row_values = None
                else:
                    counts = output[count_key].astype(float)
                    counts_sum = counts.sum()
                    row_values = np.divide(counts, counts_sum, out = np.full_like(counts, np.nan, dtype = float), where = counts_sum != 0)
                    centers = output[center_key]
                bin_map.append(row_values)
            if centers is not None:
                bin_map = np.array([row_values if row_values is not None else np.full(len(centers), np.nan) for row_values in bin_map])
                cs = ax.pcolormesh(centers, chi_list, bin_map, cmap = cmap)
                cbar = fig.colorbar(cs, ax = ax)
                cbar.set_label("Fraction of frozen INP number conc.", fontsize = tick_fontsize)
                cbar.ax.tick_params(labelsize = tick_fontsize)
            if count_key == "counts_iceDp":
                ax.set_xlim(ICE_DP_LOG_RANGE)
                mod_xlabel_to_log(ax, dig = 0, isint = False)
            ax.set_xlabel(xlabel, fontsize = label_fontsize)
            if ylabel is not None:
                ax.set_ylabel(ylabel, fontsize = label_fontsize)
            set_tick_font(ax, tick_fontsize)


def scatter_marker_size(particle_count):
    if particle_count <= 0:
        return SCATTER_MARKER_SIZE_MAX
    size = SCATTER_MARKER_SIZE_SCALE / np.sqrt(float(particle_count))
    return float(np.clip(size, SCATTER_MARKER_SIZE_MIN, SCATTER_MARKER_SIZE_MAX))


def scatter_r2_text(x_values, y_values, valid, use_log_x):
    if np.count_nonzero(valid) < 2:
        return "R$^2$ = N/A"

    x_fit = np.asarray(x_values[valid], dtype = float)
    y_fit = np.asarray(y_values[valid], dtype = float)
    if use_log_x:
        x_fit = np.log10(x_fit)

    design = np.column_stack([x_fit, np.ones_like(x_fit)])
    coeffs, _, _, _ = np.linalg.lstsq(design, y_fit, rcond = None)
    predicted = design @ coeffs
    ss_res = np.sum((y_fit - predicted)**2)
    ss_tot = np.sum((y_fit - np.mean(y_fit))**2)
    if ss_tot <= 1.0e-12:
        r2 = 1.0 if ss_res <= 1.0e-12 else np.nan
    else:
        r2 = 1.0 - ss_res / ss_tot
    if not np.isfinite(r2):
        return "R$^2$ = N/A"
    return "R$^2$ = %.3f" % max(0.0, min(1.0, r2))


def draw_multi_particle_scatter_placeholder(fig, display_value, chi, message):
    fig.subplots_adjust(left = 0.08, right = 0.98, top = 0.88, bottom = 0.10)
    title = "Final frozen INP scatter - %s, $\\chi$ = %.0f %%" % (display_value_label(display_value), chi * 100)
    fig.suptitle(title, fontsize = label_fontsize + 2)
    fig.text(0.5, 0.5, message, ha = "center", va = "center", fontsize = label_fontsize)
    return {"particle_count": 0, "plotted_count": 0, "marker_size": SCATTER_MARKER_SIZE_MAX}


def species1_ratio_for_scatter(summary, output):
    species1_name = str(output.get("case_params", {}).get("species1", ""))
    if not species1_name:
        return None, "species1"
    if species1_name not in summary["group_names"]:
        return None, species1_name
    i_group = summary["group_names"].index(species1_name)
    return summary["species_ratio"][i_group, :] * 100.0, species1_name


def draw_multi_particle_scatter_grid(fig, output, display_value, chi):
    if output is None:
        return draw_multi_particle_scatter_placeholder(fig, display_value, chi, "No experiment data for this case.")

    summary = output.get("multi_particle_summary")
    if summary is None or summary["particle_count"] == 0:
        return draw_multi_particle_scatter_placeholder(fig, display_value, chi, "No final frozen INP particles for this case.")

    species1_ratio, species1_name = species1_ratio_for_scatter(summary, output)
    if species1_ratio is None:
        return draw_multi_particle_scatter_placeholder(
            fig,
            display_value,
            chi,
            "No %s ratio is available for final frozen INP particles." % species1_name,
        )

    particle_count = summary["particle_count"]
    marker_size = scatter_marker_size(particle_count)
    title = "Final frozen INP scatter - %s, $\\chi$ = %.0f %%" % (display_value_label(display_value), chi * 100)
    fig.suptitle(title, fontsize = label_fontsize + 2)
    fig.subplots_adjust(left = 0.08, right = 0.985, top = 0.92, bottom = 0.10, wspace = 0.52, hspace = 0.62)

    freezing_delay = summary["frozen_time"] - summary["activation_time"]
    x_defs = [
        ("Initial aerosol Dp ($\\mu m$)", summary["initial_aerosol_Dp_um"], True),
        ("%s mass ratio (%%)" % species1_name, species1_ratio, False),
        ("$t_{\\mathrm{frz}} - t_{\\mathrm{act}}$ (s)", freezing_delay, False),
    ]
    y_defs = [
        ("Activation time (s)", summary["activation_time"]),
        ("Frozen time (s)", summary["frozen_time"]),
        ("Final Dp ($\\mu m$)", summary["final_ice_Dp_um"]),
        ("Final $\\ln \\phi$", summary["final_ln_phi"]),
    ]

    plotted_any = False
    for row, (xlabel, x_values, use_log_x) in enumerate(x_defs):
        for col, (ylabel, y_values) in enumerate(y_defs):
            ax = fig.add_subplot(len(x_defs), 4, row * 4 + col + 1)
            x_values = np.asarray(x_values, dtype = float)
            y_values = np.asarray(y_values, dtype = float)
            valid = np.isfinite(x_values) & np.isfinite(y_values)
            if use_log_x:
                valid = valid & (x_values > 0)
            if np.any(valid):
                ax.scatter(
                    x_values[valid],
                    y_values[valid],
                    s = marker_size,
                    alpha = 0.32,
                    color = "tab:blue",
                    edgecolors = "none",
                    rasterized = True,
                )
                plotted_any = True
            if use_log_x:
                ax.set_xscale("log")
            ax.text(
                0.97,
                0.97,
                scatter_r2_text(x_values, y_values, valid, use_log_x),
                ha = "right",
                va = "top",
                transform = ax.transAxes,
                fontsize = tick_fontsize,
                bbox = {"facecolor": "white", "edgecolor": "none", "alpha": 0.72, "pad": 2.0},
            )
            ax.set_ylabel(ylabel, fontsize = label_fontsize, labelpad = 6)
            ax.set_xlabel(xlabel, fontsize = label_fontsize, labelpad = 4)
            ax.grid(linestyle = "dashed", linewidth = 0.25, alpha = 0.45)
            set_tick_font(ax, tick_fontsize)

    if not plotted_any:
        fig.text(0.5, 0.5, "No finite scatter values for this case.", ha = "center", va = "center", fontsize = label_fontsize)
    fig.text(
        0.985,
        0.02,
        "particles: %d, marker size: %.2f" % (particle_count, marker_size),
        ha = "right",
        va = "bottom",
        fontsize = tick_fontsize,
    )
    return {"particle_count": particle_count, "plotted_count": particle_count if plotted_any else 0, "marker_size": marker_size}


def multi_particle_selection(summary):
    total_count = summary["particle_count"]
    if total_count == 0:
        return np.array([], dtype = int), 1

    sort_ratio = np.nan_to_num(summary["sort_ratio"], nan = -np.inf)
    order = np.argsort(-sort_ratio, kind = "mergesort")
    skip = max(1, int(np.ceil(total_count / float(MULTI_PARTICLE_MAX))))
    return order[::skip], skip


def particle_alpha_from_size(particle_Dp_um):
    alpha_values = np.full(len(particle_Dp_um), 0.6, dtype = float)
    valid = np.isfinite(particle_Dp_um) & (particle_Dp_um > 0)
    if not np.any(valid):
        return alpha_values

    log_size = np.log10(particle_Dp_um[valid])
    min_log_size = np.nanmin(log_size)
    max_log_size = np.nanmax(log_size)
    if max_log_size - min_log_size < 1.0e-12:
        alpha_values[valid] = 1.0
    else:
        normalized = (log_size - min_log_size) / (max_log_size - min_log_size)
        alpha_values[valid] = 0.25 + 0.75 * normalized
    return alpha_values


def style_multi_particle_axes(axes):
    for ax in axes:
        ax.grid(False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        set_tick_font(ax, tick_fontsize)
    for ax in axes[:-1]:
        ax.tick_params(axis = "x", labelbottom = False)
        ax.spines["bottom"].set_visible(False)


def draw_multi_particle_placeholder(fig, display_value, chi, message):
    fig.subplots_adjust(left = 0.08, right = 0.98, top = 0.88, bottom = 0.10)
    title = "Multi-ensemble frozen INP particles - %s, $\\chi$ = %.0f %%" % (display_value_label(display_value), chi * 100)
    fig.suptitle(title, fontsize = label_fontsize + 2)
    fig.text(0.5, 0.5, message, ha = "center", va = "center", fontsize = label_fontsize)
    return {"particle_count": 0, "selected_count": 0, "skip": 1}


def draw_multi_ensemble_particle_summary(fig, output, display_value, chi):
    if output is None:
        return draw_multi_particle_placeholder(fig, display_value, chi, "No experiment data for this case.")

    summary = output.get("multi_particle_summary")
    if summary is None or summary["particle_count"] == 0:
        return draw_multi_particle_placeholder(fig, display_value, chi, "No final frozen INP particles for this case.")

    selected, skip = multi_particle_selection(summary)
    if len(selected) == 0:
        return draw_multi_particle_placeholder(fig, display_value, chi, "No final frozen INP particles selected.")

    x_values = np.arange(1, len(selected) + 1)
    title = (
        "Multi-ensemble frozen INP particles - %s, $\\chi$ = %.0f %%"
        % (display_value_label(display_value), chi * 100)
    )
    fig.suptitle(title, fontsize = label_fontsize + 2)
    gs = gridspec.GridSpec(
        5,
        1,
        height_ratios = [1.0, 1.0, 1.0, 1.6, 2.3],
        hspace = 0.08,
        left = 0.08,
        right = 0.98,
        top = 0.88,
        bottom = 0.10,
    )
    axes = []
    for i_panel in range(5):
        if i_panel == 0:
            axes.append(fig.add_subplot(gs[i_panel, 0]))
        else:
            axes.append(fig.add_subplot(gs[i_panel, 0], sharex = axes[0]))

    metric_defs = [
        ("Final $\\ln \\phi$", summary["final_ln_phi"], "black"),
        ("Final Dp ($\\mu m$)", summary["final_ice_Dp_um"], "tab:blue"),
        ("Initial ice Dp ($\\mu m$)", summary["initial_ice_Dp_um"], "tab:cyan"),
    ]
    for ax, (ylabel, values, color) in zip(axes[:3], metric_defs):
        ax.plot(x_values, values[selected], marker = ".", markersize = 2.0, linewidth = 0.45, color = color)
        ax.set_ylabel(ylabel, fontsize = label_fontsize)

    activation_time = summary["activation_time"][selected]
    frozen_time = summary["frozen_time"][selected]
    valid_time = np.isfinite(activation_time) & np.isfinite(frozen_time)
    axes[3].plot(x_values, activation_time, marker = ".", markersize = 2.0, linewidth = 0.45, color = "darkgreen", label = "activation")
    axes[3].plot(x_values, frozen_time, marker = ".", markersize = 2.0, linewidth = 0.45, color = "lightskyblue", label = "frozen")
    axes[3].fill_between(
        x_values,
        activation_time,
        frozen_time,
        where = valid_time,
        color = "lightgreen",
        alpha = 0.5,
        linewidth = 0,
    )
    axes[3].set_ylabel("Time (s)", fontsize = label_fontsize)
    axes[3].legend(loc = "upper left", fontsize = tick_fontsize)

    bottom = np.zeros(len(selected))
    alpha_values = particle_alpha_from_size(summary["initial_aerosol_Dp_um"][selected])
    species_ratio = summary["species_ratio"][:, selected]
    for i_group, group_name in enumerate(summary["group_names"]):
        bar_kwargs = {
            "bottom": bottom,
            "label": group_name,
            "width": 0.85,
        }
        color = summary["group_colors"][i_group]
        if color is not None:
            bar_kwargs["color"] = color
        bars = axes[4].bar(x_values, species_ratio[i_group, :] * 100, **bar_kwargs)
        for bar, alpha in zip(bars, alpha_values):
            bar.set_alpha(alpha)
        bottom += species_ratio[i_group, :] * 100

    axes[4].set_ylabel("Species mass ratio (%)", fontsize = label_fontsize)
    axes[4].set_xlabel("Final frozen INP particles (#)", fontsize = label_fontsize)
    axes[4].set_ylim(0, 100)
    if summary["group_names"]:
        axes[4].legend(loc = "upper right", fontsize = tick_fontsize, ncol = min(len(summary["group_names"]), 4))

    for ax in axes:
        ax.set_xlim(0.5, len(selected) + 0.5)
    style_multi_particle_axes(axes)
    return {"particle_count": summary["particle_count"], "selected_count": len(selected), "skip": skip}


def draw_chi_species_ratio(display_value, fig, data_exps, page_label = None):
    has_data = False
    for ind, chi in enumerate(plot_chi_list):
        ax = fig.add_subplot(len(plot_chi_list), 1, ind + 1)
        output = data_exps[display_value][chi_key(chi)]
        if output is None:
            continue
        has_data = True
        mass_INP = output["mass_INP"]
        species_names = output["species_names"]
        groups = species_groups_for_dataset(species_names)
        if not groups or mass_INP.shape[1] == 0:
            continue

        species_ratio = np.zeros((len(groups), mass_INP.shape[1]))
        for i_group, (group_name, members, color) in enumerate(groups):
            for member_name in members:
                species_ratio[i_group, :] += mass_INP[species_names.index(member_name), :]
        species_sum = species_ratio.sum(axis = 0, keepdims = True)
        species_ratio = np.divide(species_ratio, species_sum, out = np.zeros_like(species_ratio), where = species_sum != 0)

        draw_species_ratio(
            fig,
            ax,
            species_ratio,
            group_names = [group[0] for group in groups],
            group_colors = [group[2] for group in groups],
            skip = 5,
            is_activated = output["is_activated"],
            is_frozen = output["is_frozen"],
            Dp = output["Dp_INP"][0],
        )
        ax.set_yticks(range(0, 101, 25))
        ax.set_xticklabels([])
        ax.set_ylabel("$\\chi$ = %d %%\n mass ratio (%%)" % (chi * 100))

    ax.set_xlabel("Particles (#)")
    if has_data and has_labeled_artists(ax):
        ax.legend()
    title = display_value_label(display_value)
    if page_label is not None:
        title = "%s - %s" % (title, page_label)
    fig.suptitle(title)


def contiguous_segments(mask):
    mask = np.asarray(mask, dtype = bool)
    if mask.size == 0:
        return
    edges = np.flatnonzero(np.diff(mask.astype(np.int8)) != 0) + 1
    starts = np.r_[0, edges]
    stops = np.r_[edges, mask.size]
    for start, stop in zip(starts, stops):
        if mask[start] and stop > start:
            yield start, stop


def plot_particle_segments(ax, timeList, values, valid_mask, color, linewidth = 0.2):
    for start, stop in contiguous_segments(valid_mask & np.isfinite(values)):
        ax.plot(timeList[start:stop], values[start:stop], color = color, linewidth = linewidth)


def draw_droplet_curve(fig, data_exps, page_label = None):
    n_rows = len(plot_chi_list)
    n_cols = len(DISPLAY_VALUES)
    for col, display_value in enumerate(DISPLAY_VALUES):
        for ind, chi in enumerate(plot_chi_list):
            ax = fig.add_subplot(n_rows, n_cols, (ind * n_cols) + col + 1)
            output = data_exps[display_value][chi_key(chi)]
            if output is None:
                continue
            timeList = output["time"]
            Dp_INP = output["Dp_INP"]
            frozen_INP = output["frozen_INP"]
            present_INP = output["present_INP"]
            frzp_time = []
            frzp_Dp = []
            for i_part in range(Dp_INP.shape[1]):
                Dp_part = Dp_INP[:, i_part]
                frozen = frozen_INP[:, i_part]
                present = present_INP[:, i_part]
                droplet_mask = present & ~frozen
                color = "skyblue" if np.any(frozen & present) else "green"
                plot_particle_segments(ax, timeList, Dp_part * 1e6, droplet_mask, color, linewidth = 0.2)
                transition = np.where(droplet_mask[:-1] & frozen[1:] & present[1:])[0]
                if len(transition) > 0:
                    frzp_time.append(timeList[transition[0]])
                    frzp_Dp.append(Dp_part[transition[0]])
            if len(frzp_time) > 0:
                ax.scatter(np.array(frzp_time), np.array(frzp_Dp) * 1e6, c = "blue", s = 0.5)
            if col == 0:
                ax.set_ylabel("$\\chi$ = %d %%\nDp ($\\mu m$)" % (chi * 100))
            else:
                ax.set_ylabel("Dp ($\\mu m$)")
                ax.yaxis.tick_right()
                ax.yaxis.set_label_position("right")
            if ind == 0:
                ax.set_title(display_value_label(display_value))
            if ind == n_rows - 1:
                ax.set_xlabel("Time (s)")
            ax.grid()
    if page_label is not None:
        fig.suptitle("%s - droplet curves" % page_label)


def draw_ice_Dp_curve(fig, data_exps, page_label = None):
    n_rows = len(plot_chi_list)
    n_cols = len(DISPLAY_VALUES)
    for col, display_value in enumerate(DISPLAY_VALUES):
        for ind, chi in enumerate(plot_chi_list):
            ax = fig.add_subplot(n_rows, n_cols, (ind * n_cols) + col + 1)
            output = data_exps[display_value][chi_key(chi)]
            if output is None:
                continue
            timeList = output["time"]
            Dp_INP = output["Dp_INP"]
            frozen_INP = output["frozen_INP"]
            present_INP = output["present_INP"]
            for i_part in range(Dp_INP.shape[1]):
                valid = present_INP[:, i_part] & frozen_INP[:, i_part]
                plot_particle_segments(ax, timeList, Dp_INP[:, i_part] * 1e6, valid, "skyblue", linewidth = 0.2)
            ax.set_xlim([0, timeList[-1]])
            if col == 0:
                ax.set_ylabel("$\\chi$ = %d %%\nDp ($\\mu m$)" % (chi * 100))
            else:
                ax.set_ylabel("Dp ($\\mu m$)")
                ax.yaxis.tick_right()
                ax.yaxis.set_label_position("right")
            if ind == 0:
                ax.set_title(display_value_label(display_value))
            if ind == n_rows - 1:
                ax.set_xlabel("Time (s)")
            ax.grid()
    if page_label is not None:
        fig.suptitle("%s - ice Dp curves" % page_label)


def draw_ice_phi_curve(fig, data_exps, page_label = None):
    n_rows = len(plot_chi_list)
    n_cols = len(DISPLAY_VALUES)
    for col, display_value in enumerate(DISPLAY_VALUES):
        for ind, chi in enumerate(plot_chi_list):
            ax = fig.add_subplot(n_rows, n_cols, (ind * n_cols) + col + 1)
            output = data_exps[display_value][chi_key(chi)]
            if output is None:
                continue
            timeList = output["time"]
            phi_INP = output["phi_INP"]
            frozen_INP = output["frozen_INP"]
            present_INP = output["present_INP"]
            for i_part in range(phi_INP.shape[1]):
                valid = present_INP[:, i_part] & frozen_INP[:, i_part] & (phi_INP[:, i_part] > 0)
                log_phi = np.full(phi_INP[:, i_part].shape, np.nan, dtype = float)
                log_phi[valid] = np.log(phi_INP[:, i_part][valid])
                plot_particle_segments(ax, timeList, log_phi, valid, "skyblue", linewidth = 0.2)
            ax.set_xlim([0, timeList[-1]])
            if col == 0:
                ax.set_ylabel("$\\chi$ = %d %%\n$\\ln \\phi$" % (chi * 100))
            else:
                ax.set_ylabel("$\\ln \\phi$")
                ax.yaxis.tick_right()
                ax.yaxis.set_label_position("right")
            if ind == 0:
                ax.set_title(display_value_label(display_value))
            if ind == n_rows - 1:
                ax.set_xlabel("Time (s)")
            ax.grid()
    if page_label is not None:
        fig.suptitle("%s - ice phi curves" % page_label)


def main(argv = None):
    apply_cli_overrides(argv)
    configure_experiments()
    summary_width = max(16, 7 * len(DISPLAY_VALUES))
    bin_width = max(16, 5 * len(DISPLAY_VALUES))
    bin_height = max(11, 3.6 * len(plot_chi_list))
    map_height = max(11, 4.5 * len(DISPLAY_VALUES))
    multi_particle_width = 16
    multi_particle_height = 15
    particle_width = max(11, 5 * len(DISPLAY_VALUES))

    print("Reading experiments from %s" % OutDir)
    data_exps, particle_file_maps, particle_members = load_experiments()
    if particle_members:
        print("Particle ensembles selected: %s" % ", ".join(particle_members))
    else:
        print("Warning: no particle ensembles selected.")
    page_titles = build_pdf_page_titles(particle_members)
    page_title_iter = iter(page_titles)
    pdf_path = OutDir / PDF_NAME
    pdf_path.parent.mkdir(parents = True, exist_ok = True)
    objBench = BenchPlotsPDF(save_name = pdf_path)
    try:
        objBench.write_contents(page_titles, metadata_lines = contents_metadata_lines())
        print("Drawing summary pages...", flush = True)
        objBench.change_pageSize((summary_width, 11))
        draw_TSs(fig = objBench.cfig, data_exps = data_exps)
        objBench.next_page(next(page_title_iter))
        objBench.change_pageSize((bin_width, bin_height))
        draw_INP_bins_species(fig = objBench.cfig, data_exps = data_exps)
        objBench.next_page(next(page_title_iter))
        draw_bins(fig = objBench.cfig, data_exps = data_exps)
        objBench.next_page(next(page_title_iter))
        objBench.change_pageSize((16, map_height))
        draw_phi_Dp_maps(fig = objBench.cfig, data_exps = data_exps)
        objBench.next_page(next(page_title_iter))
        print("Drawing final frozen INP scatter and multi-ensemble particle pages...", flush = True)
        objBench.change_pageSize((multi_particle_width, multi_particle_height))
        for display_value in DISPLAY_VALUES:
            for chi in plot_chi_list:
                key = chi_key(chi)
                output = data_exps[display_value].get(key)
                scatter_stats = draw_multi_particle_scatter_grid(
                    fig = objBench.cfig,
                    output = output,
                    display_value = display_value,
                    chi = chi,
                )
                print(
                    "Final frozen INP scatter %s chi=%s: plotted %d particles (marker size=%.2f)."
                    % (
                        display_value_label(display_value),
                        key,
                        scatter_stats["plotted_count"],
                        scatter_stats["marker_size"],
                    ),
                    flush = True,
                )
                objBench.next_page(next(page_title_iter))
                stats = draw_multi_ensemble_particle_summary(
                    fig = objBench.cfig,
                    output = output,
                    display_value = display_value,
                    chi = chi,
                )
                print(
                    "Multi-ensemble frozen INP %s chi=%s: selected %d/%d particles (skip=%d)."
                    % (
                        display_value_label(display_value),
                        key,
                        stats["selected_count"],
                        stats["particle_count"],
                        stats["skip"],
                    ),
                    flush = True,
                )
                objBench.next_page(next(page_title_iter))
        print("Finished final frozen INP scatter and multi-ensemble particle pages.", flush = True)
        print("Finished summary pages.", flush = True)
        objBench.change_pageSize((11, 16))
        n_members = len(particle_members)
        for member_index, member_id in enumerate(particle_members, start = 1):
            member_label = detail_member_label(member_id)
            print("Drawing particle ensemble %s (%d/%d)..." % (member_label, member_index, n_members), flush = True)
            page_label = "particle ensemble %s" % member_label
            member_data_exps = load_particle_experiments(member_id, data_exps, particle_file_maps)
            for display_value in DISPLAY_VALUES:
                draw_chi_species_ratio(display_value = display_value, fig = objBench.cfig, data_exps = member_data_exps, page_label = page_label)
                objBench.next_page(next(page_title_iter))
            objBench.change_pageSize((particle_width, 16))
            draw_droplet_curve(fig = objBench.cfig, data_exps = member_data_exps, page_label = page_label)
            objBench.next_page(next(page_title_iter))
            draw_ice_Dp_curve(fig = objBench.cfig, data_exps = member_data_exps, page_label = page_label)
            objBench.next_page(next(page_title_iter))
            draw_ice_phi_curve(fig = objBench.cfig, data_exps = member_data_exps, page_label = page_label)
            objBench.next_page(next(page_title_iter))
            objBench.change_pageSize((11, 16))
            print("Finished particle ensemble %s (%d/%d)." % (member_label, member_index, n_members), flush = True)
        objBench.validate_page_plan()
    finally:
        objBench.close()
    print("Wrote %s" % objBench.save_path)


if __name__ == "__main__":
    main()
