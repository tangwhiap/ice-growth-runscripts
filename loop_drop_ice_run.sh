#!/bin/bash

set -euo pipefail

ScrDir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SCENARIO_DIR=$(cd "$ScrDir/../.." && pwd)
PARTMC_ROOT=$(cd "$ScrDir/../../../.." && pwd)
SetDir="$ScrDir/settings"
PARTMC_BIN="$PARTMC_ROOT/build/partmc"
ConfigTool="$ScrDir/experiment_config_tools.py"
PlotScript="$ScrDir/BenchPlots.py"

# RunMode controls which workflow stages are executed. Simulation modes run a
# bound per-case pipeline: PartMC run -> postprocess -> verify -> raw deletion
# (the deletion step only when run_options.delete_raw is T). Ncore bounds how
# many case pipelines run concurrently, so with delete_raw=T at most ~Ncore
# cases of raw output exist on disk at any time.
#
# initial:
#   Build cases from the shell parameter arrays above, write/update
#   experiment_config.json (recording delete_raw in run_options), then run the
#   bound pipeline for every selected case and plot at the end.
# restart:
#   Keep experiment_config.json unchanged; its run_options (n_ensemble,
#   n_part, delete_raw, ...) are authoritative. Classify every configured case
#   and act per state:
#     RUN_INCOMPLETE      -> delete the case dir, rerun the full pipeline
#     POSTPROC_INCOMPLETE -> finish postprocess, verify, then delete raw
#                            (raw set must be complete; otherwise the case is
#                            classified RUN_INCOMPLETE)
#     RAW_REMAINING       -> resume raw deletion only (delete_raw=T)
#     DONE                -> skip
# param_update:
#   Rebuild the active experiment_config.json cases from the JSON parameters
#   list first (run_options, including delete_raw, are preserved). Added
#   combinations become pipeline candidates; removed combinations leave their
#   old output directories untouched but no longer participate. Candidates run
#   the full pipeline; already-successful cases are ignored even if raw PartMC
#   output files have been deleted after postprocess.
# postproc:
#   Bulk postprocess of every configured case. Only available when
#   run_options.delete_raw is F (hard error otherwise): with delete_raw=T the
#   raw files are gone after each verified per-case postprocess, so bulk
#   re-postprocessing (e.g. after postprocess code updates) is impossible and
#   interrupted work must be resumed with RunMode=restart instead.
# postproc_restart:
#   Postprocess only cases with incomplete postprocess outputs. Same
#   delete_raw=F restriction as postproc.
# plot_only:
#   Skip case loading entirely and run only the plot_list commands.
RunMode=${RunMode:-plot_only}
ExpName=${ExpName:-base1_varBack}
# SpreadMode selects how BenchPlots draws the shaded variance band:
#   ensemble: spread across the n_ensemble members of one repeat (legacy behavior)
#   repeat:   mean over each repeat's members first, then spread across repeats
#             (requires n_repeat not to be the display_param)
# A plot_list entry may override this with its own --spread_mode flag.
SpreadMode=${SpreadMode:-repeat}
OutDir=${OutDir:-/data/keeling/a/wenhant2/e/modeldata2/partmc_cases2/drop_ice/${ExpName}}
Ncore=${Ncore:-12}
PROCESS_ENSEMBLE_CORES=${PROCESS_ENSEMBLE_CORES:-1}

do_plot=True
plot_list=(
    #"--display_param BackType --Dp 100e-9"
    #"--display_param BackType --Dp 200e-9"
    #"--display_param BackType --Dp 500e-9"
    #"--display_param BackType --Dp 1000e-9"
    #"--display_param Dp --BackType highCCN"
    #"--display_param Dp --BackType lowCCN"

    "--display_param BackType --n_repeat 2 --A_ratio 0.1"
    #"--display_param BackType --A_ratio 0.5"
    #"--display_param BackType --A_ratio 0.9"
    #"--display_param A_ratio --BackType highCCN"
    #"--display_param A_ratio --BackType lowCCN"

    #"--display_param n_repeat --BackType highCCN --A_ratio 0.1"

    # Pooled across repeats: per-repeat member means, band = std across repeats
    #"--display_param BackType --A_ratio 0.1 --spread_mode repeat"
)

species1_list=(NaCl)
species2_list=(Fe2O3)
Dp_list=(200e-9)
log10sigma_list=(0.217147)
#log10sigma_list=(0.0)
Nconc_list=(0.001e6)
A_ratio_list=(0.1)
# BackType accepts exact defaults such as lowCCN/highCCN, target-total
# variants such as lowCCN_100e6/highCCN_1000e6, and scale variants
# such as lowCCN_x0.3/highCCN_X10.6.
#BackType_list=("lowCCN_x0.2" "lowCCN" "lowCCN_x5" "highCCN_x0.5" "highCCN" "highCCN_x10")
BackType_list=("lowCCN" "lowCCN_x5" "highCCN" "highCCN_x10")
chi_list=(0.0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0)

vertical_w_list=(0.3)
P_surface_list=(80000)
T_surface_list=(268.15)
dt_list=(20)
total_time_list=(7200)
RH_init_list=(0.9)
repeat_list=(1 2 3 4 5)  # case-name suffix only; not PartMC n_repeat
# Initial-mode defaults. restart and param_update replace the run_options
# values below with the authoritative run_options stored in
# experiment_config.json.
n_ensemble=${n_ensemble:-5}  # writes PartMC n_repeat in run_part.spec
n_part=${n_part:-3000}  # particle count accuracy/cost knob; not a sweep variable
# delete_raw=T deletes each case's raw freezing_part output (keeping the first
# frame of every ensemble as a metadata safety net) immediately after that
# case's postprocess has been verified. Only read here in initial mode; the
# value recorded in experiment_config.json run_options is authoritative
# afterwards. With delete_raw=T the postproc and postproc_restart modes are
# disabled (use restart), because raw files no longer exist to re-postprocess.
delete_raw=${delete_raw:-F}

isbin=T
isSRJD=F
modes_pattern=INP

EffectiveRunMode=$RunMode
run_case_records=()
postprocess_case_names=()
pipeline_state_records=()
running_jobs=0
parallel_failure=0
postprocess_running_jobs=0
postprocess_failure=0
plot_running_jobs=0
plot_failure=0

usage() {
    echo "Usage: $0 [initial|restart|param_update|postproc|postproc_restart|plot_only] [Ncore]"
    echo "       $0 [Ncore]"
    echo "       If no mode is passed, the script RunMode variable is used: $RunMode"
    echo "       Ncore controls concurrent per-case pipelines (run -> postprocess ->"
    echo "       verify -> raw deletion), postprocess-only case concurrency, and the"
    echo "       per-plot data-loading workers (--jobs). Plots run one at a time."
    echo "       PROCESS_ENSEMBLE_CORES controls per-case ensemble concurrency."
}

is_run_mode() {
    case "$1" in
        initial|restart|param_update|postproc|postproc_restart|plot_only) return 0 ;;
        *) return 1 ;;
    esac
}

is_simulation_mode() {
    case "$1" in
        initial|restart|param_update) return 0 ;;
        *) return 1 ;;
    esac
}

is_positive_int() {
    [[ "$1" =~ ^[0-9]+$ ]] && (( "$1" >= 1 ))
}

is_positive_number() {
    python - "$1" <<'PY'
import math
import sys

try:
    value = float(sys.argv[1])
except ValueError:
    raise SystemExit(1)

raise SystemExit(0 if math.isfinite(value) and value > 0 else 1)
PY
}

is_truthy() {
    case "$1" in
        True|true|T|t|1|yes|Yes|YES) return 0 ;;
        *) return 1 ;;
    esac
}

parse_args() {
    EffectiveRunMode=$RunMode

    if (( $# == 0 )); then
        return
    fi

    if is_run_mode "$1"; then
        EffectiveRunMode=$1
        shift
        if (( $# > 1 )); then
            usage
            exit 2
        fi
        if (( $# == 1 )); then
            Ncore=$1
        fi
        return
    fi

    if [[ "$1" =~ ^[0-9]+$ ]]; then
        if (( $# != 1 )); then
            usage
            exit 2
        fi
        Ncore=$1
        return
    fi

    usage
    exit 2
}

validate_config() {
    if ! is_run_mode "$EffectiveRunMode"; then
        echo "ERROR: RunMode must be one of initial, restart, param_update, postproc, postproc_restart, plot_only; got: $EffectiveRunMode" >&2
        exit 2
    fi
    if ! is_positive_int "$Ncore"; then
        echo "ERROR: Ncore must be a positive integer." >&2
        exit 2
    fi
    if ! is_positive_int "$PROCESS_ENSEMBLE_CORES"; then
        echo "ERROR: PROCESS_ENSEMBLE_CORES must be a positive integer." >&2
        exit 2
    fi
    if is_simulation_mode "$EffectiveRunMode"; then
        if ! is_positive_int "$n_ensemble"; then
            echo "ERROR: n_ensemble must be a positive integer." >&2
            exit 2
        fi
        if ! is_positive_number "$n_part"; then
            echo "ERROR: n_part must be a positive number." >&2
            exit 2
        fi
    fi
    if [[ "$delete_raw" != "T" && "$delete_raw" != "F" ]]; then
        echo "ERROR: delete_raw must be T or F; got: $delete_raw" >&2
        exit 2
    fi
    if [[ -n "${SLURM_NTASKS:-}" && "$Ncore" =~ ^[0-9]+$ && "$SLURM_NTASKS" =~ ^[0-9]+$ && "$Ncore" -gt "$SLURM_NTASKS" ]]; then
        echo "WARNING: Ncore=$Ncore is greater than SLURM_NTASKS=$SLURM_NTASKS; processes may oversubscribe allocated CPUs." >&2
    fi
    if [[ "$EffectiveRunMode" != "postproc" && "$EffectiveRunMode" != "postproc_restart" && "$EffectiveRunMode" != "plot_only" ]]; then
        if [[ "${DRY_RUN:-0}" != "1" && ! -x "$PARTMC_BIN" ]]; then
            echo "ERROR: PARTMC executable not found: $PARTMC_BIN" >&2
            exit 1
        fi
        if [[ ! -d "$SetDir" ]]; then
            echo "ERROR: settings directory not found: $SetDir" >&2
            exit 1
        fi
    fi
    if [[ "$EffectiveRunMode" != "plot_only" && ! -f "$ConfigTool" ]]; then
        echo "ERROR: config helper not found: $ConfigTool" >&2
        exit 1
    fi
    if is_truthy "$do_plot" && [[ ! -f "$PlotScript" ]]; then
        echo "ERROR: plot script not found: $PlotScript" >&2
        exit 1
    fi
}

slug() {
    local value=$1
    printf "%s" "$value" | tr -c "A-Za-z0-9._=-" "_"
}

chi_kind() {
    python "$ConfigTool" chi-kind "$1"
}

build_case_name() {
    local species1=$1
    local species2=$2
    local Dp=$3
    local log10sigma=$4
    local Nconc=$5
    local A_ratio=$6
    local BackType=$7
    local chi=$8
    local vertical_w=$9
    local repeat=${10}

    slug "chis_${chi}_${BackType}_${species1}_${species2}_Dp${Dp}_sigma${log10sigma}_N${Nconc}_A${A_ratio}_w${vertical_w}_repeat${repeat}"
}

emit_case_records_for_initial() {
    python "$ConfigTool" emit-initial-case-records "$OutDir" "$ExpName" "$isbin" "$isSRJD" "$modes_pattern" "$n_ensemble" "$n_part" "$delete_raw" \
        --species1 "${species1_list[@]}" \
        --species2 "${species2_list[@]}" \
        --Dp "${Dp_list[@]}" \
        --log10sigma "${log10sigma_list[@]}" \
        --Nconc "${Nconc_list[@]}" \
        --A_ratio "${A_ratio_list[@]}" \
        --BackType "${BackType_list[@]}" \
        --chi "${chi_list[@]}" \
        --vertical_w "${vertical_w_list[@]}" \
        --P_surface "${P_surface_list[@]}" \
        --T_surface "${T_surface_list[@]}" \
        --dt "${dt_list[@]}" \
        --total_time "${total_time_list[@]}" \
        --RH_init "${RH_init_list[@]}" \
        --n_repeat "${repeat_list[@]}"
}

emit_all_config_case_records() {
    python "$ConfigTool" emit-all-config-case-records "$OutDir/experiment_config.json"
}

emit_failed_config_case_records() {
    python "$ConfigTool" emit-failed-config-case-records "$OutDir" "$OutDir/experiment_config.json"
}

sync_config_cases_from_parameters() {
    python "$ConfigTool" sync-config-cases "$OutDir/experiment_config.json"
}

emit_incomplete_postprocess_case_records() {
    python "$ConfigTool" emit-incomplete-postprocess-case-records "$OutDir" "$OutDir/experiment_config.json"
}

load_run_options_from_config() {
    local config_path="$OutDir/experiment_config.json"
    local emit_run_options_status=0
    local key
    local tmp_records
    local value

    tmp_records=$(mktemp)
    emit_run_options_status=0
    python "$ConfigTool" emit-run-options "$config_path" > "$tmp_records" || emit_run_options_status=$?
    if (( emit_run_options_status != 0 )); then
        /bin/rm -f -- "$tmp_records"
        return "$emit_run_options_status"
    fi

    while IFS=$'\t' read -r key value; do
        case "$key" in
            n_ensemble) n_ensemble=$value ;;
            n_part) n_part=$value ;;
            isbin) isbin=$value ;;
            isSRJD) isSRJD=$value ;;
            modes_pattern) modes_pattern=$value ;;
            delete_raw) delete_raw=$value ;;
        esac
    done < "$tmp_records"

    /bin/rm -f -- "$tmp_records"
}

append_run_record() {
    local record=$1
    run_case_records+=("$record")
}

append_postprocess_record() {
    local record=$1
    local caseName
    IFS=$'\t' read -r caseName _ <<< "$record"
    postprocess_case_names+=("$caseName")
}

append_run_and_postprocess_record() {
    local record=$1
    append_run_record "$record"
    append_postprocess_record "$record"
}

load_initial_case_records() {
    local record
    local tmp_records

    tmp_records=$(mktemp)
    emit_case_records_for_initial > "$tmp_records"
    while IFS= read -r record; do
        append_run_and_postprocess_record "$record"
    done < "$tmp_records"
    /bin/rm -f -- "$tmp_records"
}

load_all_postprocess_case_records() {
    local record
    local tmp_records

    tmp_records=$(mktemp)
    emit_all_config_case_records > "$tmp_records"
    while IFS= read -r record; do
        append_postprocess_record "$record"
    done < "$tmp_records"
    /bin/rm -f -- "$tmp_records"
}

load_incomplete_postprocess_case_records() {
    local record
    local tmp_records

    tmp_records=$(mktemp)
    emit_incomplete_postprocess_case_records > "$tmp_records"
    while IFS= read -r record; do
        append_postprocess_record "$record"
    done < "$tmp_records"
    /bin/rm -f -- "$tmp_records"
}

load_partmc_restart_case_records() {
    local record
    local tmp_records

    tmp_records=$(mktemp)
    emit_failed_config_case_records > "$tmp_records"
    while IFS= read -r record; do
        append_run_record "$record"
    done < "$tmp_records"
    /bin/rm -f -- "$tmp_records"
}

load_pipeline_state_records() {
    local line
    local tmp_records

    tmp_records=$(mktemp)
    python "$ConfigTool" emit-case-pipeline-states "$OutDir" "$OutDir/experiment_config.json" > "$tmp_records"
    while IFS= read -r line; do
        pipeline_state_records+=("$line")
    done < "$tmp_records"
    /bin/rm -f -- "$tmp_records"
}

resolve_case_dir() {
    local caseName=$1

    python "$ConfigTool" resolve-case-dir "$OutDir" "$caseName"
}

safe_delete_case_dir() {
    local caseName=$1
    local RunDir

    RunDir=$(resolve_case_dir "$caseName")
    if [[ ! -d "$RunDir" ]]; then
        echo "No existing case directory to delete: $RunDir"
        return
    fi

    if [[ "${DRY_RUN:-0}" == "1" ]]; then
        echo "[dry-run] Would delete failed case directory: $RunDir"
        return
    fi

    echo "Deleting failed case directory: $RunDir"
    /bin/rm -rf -- "$RunDir"
}

count_case_raw_files() {
    # Deletable raw files: keep in sync with the find pattern in
    # delete_case_raw, with RAW_DELETE_GLOB/RAW_KEEP_GLOB in
    # process_iceGrowth.py, and with delete_raw_partmc_nc.sh.
    find "$1" -maxdepth 1 -type f -name 'freezing_part_0*_00*.nc' \
        ! -name 'freezing_part_*_00000001.nc' -print | wc -l
}

delete_case_raw() {
    local caseName=$1
    local RunDir
    local RealOut
    local RealRun
    local base
    local n_before
    local n_after

    RunDir=$(resolve_case_dir "$caseName") || return 1
    if [[ -L "$RunDir" ]]; then
        echo "ERROR: refusing to delete raw files in symlinked case directory: $RunDir" >&2
        return 1
    fi
    if [[ ! -d "$RunDir" ]]; then
        echo "ERROR: case directory not found for raw deletion: $RunDir" >&2
        return 1
    fi
    RealOut=$(realpath "$OutDir") || return 1
    RealRun=$(realpath "$RunDir") || return 1
    case "$RealRun" in
        "$RealOut"/*) ;;
        *)
            echo "ERROR: resolved case directory is outside OutDir; refusing to delete: $RealRun" >&2
            return 1
            ;;
    esac
    base=$(basename "$RealRun")
    if [[ "$base" != "$caseName" && "$base" != "out_$caseName" ]]; then
        echo "ERROR: case directory basename $base does not match case $caseName; refusing to delete." >&2
        return 1
    fi

    n_before=$(count_case_raw_files "$RealRun")
    if [[ "${DRY_RUN:-0}" == "1" ]]; then
        echo "[dry-run] Would delete $n_before raw file(s) in $RealRun"
        return 0
    fi

    echo "Deleting $n_before raw file(s) for $caseName"
    # The deletion target is a literal pattern (never a shell variable); the
    # first output frame of each ensemble is kept as a metadata safety net.
    (
        cd "$RealRun" || exit 1
        find . -maxdepth 1 -type f -name 'freezing_part_0*_00*.nc' \
            ! -name 'freezing_part_*_00000001.nc' -delete
    ) || {
        echo "ERROR: raw deletion command failed in $RealRun" >&2
        return 1
    }

    n_after=$(count_case_raw_files "$RealRun")
    echo "RAW_DELETE at $(date): removed $((n_before - n_after)) file(s), $n_after deletable remaining" >> "$RealRun/cleanup.log"
    if (( n_after != 0 )); then
        echo "ERROR: $n_after deletable raw file(s) remain in $RealRun after deletion." >&2
        return 1
    fi
    echo "RAW_DELETE_SUCCESS at $(date)" >> "$RealRun/cleanup.log"
    echo "Finished raw deletion for $caseName"
}

verify_postprocess_case() {
    local caseName=$1
    local RunDir
    local log_file

    RunDir=$(resolve_case_dir "$caseName")
    log_file="$RunDir/process.log"

    echo "Verifying postprocess outputs for $caseName"
    if ! python "$ScrDir/process_iceGrowth.py" --verify "$caseName" "$OutDir" >> "$log_file" 2>&1; then
        echo "Failed postprocess verification for $caseName (log: $log_file)" >&2
        return 1
    fi
}

prepare_run_dir() {
    local caseName=$1
    local RunDir=$2

    if [[ -d "$RunDir" ]]; then
        if [[ "${OVERWRITE:-0}" == "1" ]]; then
            safe_delete_case_dir "$caseName"
        elif [[ -n "$(find "$RunDir" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
            echo "ERROR: RunDir already exists and is not empty: $RunDir" >&2
            echo "Set OVERWRITE=1 to replace it, or change OutDir/case parameters." >&2
            return 1
        fi
    fi

    mkdir -p "$RunDir"
}

copy_static_inputs() {
    local RunDir=$1

    find "$SetDir" -maxdepth 1 -type f -exec cp -p {} "$RunDir"/ \;
}

write_generated_inputs() {
    local RunDir=$1
    local species1=$2
    local species2=$3
    local Dp=$4
    local log10sigma=$5
    local Nconc=$6
    local A_ratio=$7
    local init_mixing_state=$8
    local BackType=$9
    local vertical_w=${10}
    local P_surface=${11}
    local T_surface=${12}
    local dt=${13}
    local total_time=${14}

    python "$ScrDir/make_profile.py" "$vertical_w" "$P_surface" "$T_surface" "$dt" "$total_time" "$RunDir"
    python "$ScrDir/make_init_dist_comp.py" "$species1" "$species2" "$Dp" "$log10sigma" "$Nconc" "$A_ratio" "$init_mixing_state" "$BackType" "$RunDir"
}

set_spec_line() {
    local spec_file=$1
    local key=$2
    local value=$3
    local comment=${4:-}
    local line="$key $value"

    if [[ -n "$comment" ]]; then
        line="$line $comment"
    fi

    if grep -Eq "^#?${key}[[:space:]]" "$spec_file"; then
        sed -i -E "s|^#?${key}[[:space:]].*|${line}|" "$spec_file"
    else
        printf "%s\n" "$line" >> "$spec_file"
    fi
}

comment_spec_key() {
    local spec_file=$1
    local key=$2

    sed -i -E "/^${key}[[:space:]]/s/^/#/" "$spec_file"
}

comment_for_restart() {
    local spec_file=$1

    comment_spec_key "$spec_file" gas_data
    comment_spec_key "$spec_file" gas_init
    comment_spec_key "$spec_file" aerosol_data
    comment_spec_key "$spec_file" do_fractal
    comment_spec_key "$spec_file" aerosol_init
    comment_spec_key "$spec_file" do_select_weighting
    comment_spec_key "$spec_file" weight_type
}

configure_common_spec() {
    local RunDir=$1
    local total_time=$2
    local RH_init=$3
    local spec_file="$RunDir/run_part.spec"

    set_spec_line "$spec_file" output_prefix "freezing_part" "# prefix of output files"
    set_spec_line "$spec_file" n_repeat "$n_ensemble" "# number of Monte Carlo repeats"
    set_spec_line "$spec_file" n_part "$n_part" "# total number of particles"
    set_spec_line "$spec_file" t_max "$total_time" "# total simulation time (s)"
    set_spec_line "$spec_file" rel_humidity "$RH_init" "# initial relative humidity (1)"
    set_spec_line "$spec_file" restart "no" "# whether to restart from saved state (yes/no)"
    comment_spec_key "$spec_file" restart_file
}

run_partmc() {
    local RunDir=$1

    (
        cd "$RunDir"
        "$PARTMC_BIN" run_part.spec
    )
}

postprocess_case() {
    local caseName=$1
    local RunDir="$OutDir/$caseName"
    local log_file="$RunDir/process.log"
    local status

    if [[ "${DRY_RUN:-0}" == "1" ]]; then
        echo "[dry-run] Would postprocess $caseName (log: $log_file)"
        return
    fi

    echo "Postprocessing $caseName"
    set +e
    (
        set -e
        echo "caseName=$caseName"
        echo "RunDir=$RunDir"
        echo "LogFile=$log_file"
        echo "PostprocessCaseConcurrency=$Ncore"
        echo "PROCESS_ENSEMBLE_CORES=$PROCESS_ENSEMBLE_CORES"
        echo "PROCESS_OVERWRITE=${PROCESS_OVERWRITE:-0}"
        echo "Started at $(date)"

        PROCESS_ENSEMBLE_CORES="$PROCESS_ENSEMBLE_CORES" \
            python "$ScrDir/process_iceGrowth.py" "$caseName" "$OutDir"

        echo "Finished at $(date)"
        echo "POSTPROCESS_SUCCESS at $(date)"
    ) > "$log_file" 2>&1
    status=$?
    set -e

    if (( status != 0 )); then
        {
            echo
            echo "ERROR: postprocess failed with exit status $status at $(date)"
        } >> "$log_file"
        echo "Failed postprocess $caseName (status $status; log: $log_file)" >&2
        return "$status"
    fi

    echo "Finished postprocess $caseName (log: $log_file)"
}

run_endpoint_case() {
    local RunDir=$1
    local caseName=$2
    local total_time=$3
    local RH_init=$4

    configure_common_spec "$RunDir" "$total_time" "$RH_init"
    run_partmc "$RunDir"
}

run_intermediate_chi_case() {
    local RunDir=$1
    local caseName=$2
    local chi=$3
    local total_time=$4
    local RH_init=$5
    local spec_file="$RunDir/run_part.spec"
    local init_file="$RunDir/freezing_part_0001_00000001.nc"

    configure_common_spec "$RunDir" 0 "$RH_init"
    run_partmc "$RunDir"

    if [[ ! -f "$init_file" ]]; then
        echo "ERROR: initial chi input file not found: $init_file" >&2
        return 1
    fi

    PYTHONPATH="$ScrDir/aero_init_tools${PYTHONPATH:+:$PYTHONPATH}" \
        python "$ScrDir/aero_init_tools/run_setchi.py" "$chi" "$init_file" "$isbin" "$isSRJD" "$modes_pattern"

    if [[ ! -f "$RunDir/restart.nc" ]]; then
        echo "ERROR: restart file was not created: $RunDir/restart.nc" >&2
        return 1
    fi

    configure_common_spec "$RunDir" "$total_time" "$RH_init"
    set_spec_line "$spec_file" restart "yes" "# whether to restart from saved state (yes/no)"
    set_spec_line "$spec_file" restart_file "restart.nc"
    comment_for_restart "$spec_file"

    run_partmc "$RunDir"
}

run_case() {
    local species1=$1
    local species2=$2
    local Dp=$3
    local log10sigma=$4
    local Nconc=$5
    local A_ratio=$6
    local BackType=$7
    local chi=$8
    local vertical_w=$9
    local P_surface=${10}
    local T_surface=${11}
    local dt=${12}
    local total_time=${13}
    local RH_init=${14}
    local repeat=${15}
    local kind
    local init_mixing_state
    local caseName
    local RunDir
    local log_file
    local status

    kind=$(chi_kind "$chi")
    caseName=$(build_case_name "$species1" "$species2" "$Dp" "$log10sigma" "$Nconc" "$A_ratio" "$BackType" "$chi" "$vertical_w" "$repeat")
    RunDir="$OutDir/$caseName"

    if [[ "${DRY_RUN:-0}" == "1" ]]; then
        echo "[dry-run] Would run $caseName"
        echo "          RunDir=$RunDir"
        echo "          chi=$chi kind=$kind BackType=$BackType repeat=$repeat"
        return 0
    fi

    echo "Starting $caseName"
    prepare_run_dir "$caseName" "$RunDir"
    log_file="$RunDir/run.log"

    if [[ "$kind" == "internal" ]]; then
        init_mixing_state=internal
    else
        init_mixing_state=external
    fi

    set +e
    (
        set -e
        echo "caseName=$caseName"
        echo "RunDir=$RunDir"
        echo "LogFile=$log_file"
        echo "chi=$chi"
        echo "chi_kind=$kind"
        echo "BackType=$BackType"
        echo "repeat=$repeat"
        echo "n_ensemble=$n_ensemble"
        echo "n_part=$n_part"
        echo "Started at $(date)"

        copy_static_inputs "$RunDir"

        write_generated_inputs "$RunDir" "$species1" "$species2" "$Dp" "$log10sigma" "$Nconc" "$A_ratio" "$init_mixing_state" "$BackType" "$vertical_w" "$P_surface" "$T_surface" "$dt" "$total_time"

        if [[ "$kind" == "partial" ]]; then
            run_intermediate_chi_case "$RunDir" "$caseName" "$chi" "$total_time" "$RH_init"
        else
            run_endpoint_case "$RunDir" "$caseName" "$total_time" "$RH_init"
        fi

        echo "Finished at $(date)"
        echo "PARTMC_CASE_SUCCESS at $(date)"
    ) > "$log_file" 2>&1
    status=$?
    set -e

    if (( status != 0 )); then
        {
            echo
            echo "ERROR: case failed with exit status $status at $(date)"
        } >> "$log_file"
        echo "Failed $caseName (status $status; log: $log_file)" >&2
        return "$status"
    fi

    echo "Finished $caseName (log: $log_file)"
}

run_case_from_record() {
    local record=$1
    local caseName
    local species1
    local species2
    local Dp
    local log10sigma
    local Nconc
    local A_ratio
    local BackType
    local chi
    local vertical_w
    local P_surface
    local T_surface
    local dt
    local total_time
    local RH_init
    local repeat

    IFS=$'\t' read -r caseName species1 species2 Dp log10sigma Nconc A_ratio BackType chi vertical_w P_surface T_surface dt total_time RH_init repeat <<< "$record"
    run_case "$species1" "$species2" "$Dp" "$log10sigma" "$Nconc" "$A_ratio" \
        "$BackType" "$chi" "$vertical_w" "$P_surface" "$T_surface" "$dt" \
        "$total_time" "$RH_init" "$repeat"
}

# One bound per-case pipeline: (run ->) postprocess -> verify -> raw deletion.
# stages selects the entry point:
#   run_full      fresh run (case dir must be empty/absent)
#   rerun_full    delete the case dir first, then run (restart/param_update)
#   postproc_only run already succeeded; (re)do postprocess
#   delete_only   postprocess already verified; only resume raw deletion
# Verification always runs before deletion; deletion only when delete_raw=T.
run_case_pipeline() {
    local stages=$1
    local record=$2
    local caseName

    IFS=$'\t' read -r caseName _ <<< "$record"

    case "$stages" in
        run_full)
            run_case_from_record "$record" || return $?
            postprocess_case "$caseName" || return $?
            ;;
        rerun_full)
            safe_delete_case_dir "$caseName" || return $?
            run_case_from_record "$record" || return $?
            postprocess_case "$caseName" || return $?
            ;;
        postproc_only)
            postprocess_case "$caseName" || return $?
            ;;
        delete_only)
            ;;
        *)
            echo "ERROR: unknown pipeline stages: $stages" >&2
            return 2
            ;;
    esac

    if [[ "${DRY_RUN:-0}" == "1" ]]; then
        echo "[dry-run] Would verify postprocess outputs for $caseName"
        if is_truthy "$delete_raw"; then
            echo "[dry-run] Would delete raw files for $caseName after verification"
        fi
        return 0
    fi

    verify_postprocess_case "$caseName" || return $?
    if is_truthy "$delete_raw"; then
        delete_case_raw "$caseName" || return $?
    fi
}

queue_or_run_pipeline() {
    if (( Ncore == 1 )); then
        if ! run_case_pipeline "$@"; then
            parallel_failure=1
        fi
        return
    fi

    run_case_pipeline "$@" &
    running_jobs=$((running_jobs + 1))

    if (( running_jobs >= Ncore )); then
        if ! wait -n; then
            parallel_failure=1
        fi
        running_jobs=$((running_jobs - 1))
    fi
}

wait_for_pipelines() {
    while (( running_jobs > 0 )); do
        if ! wait -n; then
            parallel_failure=1
        fi
        running_jobs=$((running_jobs - 1))
    done

    if (( parallel_failure != 0 )); then
        echo "ERROR: one or more case pipelines failed; rerun with RunMode=restart after fixing the cause." >&2
        exit 1
    fi
}

queue_or_postprocess_case() {
    if (( Ncore == 1 )); then
        postprocess_case "$1"
        return
    fi

    postprocess_case "$1" &
    postprocess_running_jobs=$((postprocess_running_jobs + 1))

    if (( postprocess_running_jobs >= Ncore )); then
        if ! wait -n; then
            postprocess_failure=1
        fi
        postprocess_running_jobs=$((postprocess_running_jobs - 1))
    fi
}

wait_for_postprocess_cases() {
    if (( Ncore == 1 )); then
        return
    fi

    while (( postprocess_running_jobs > 0 )); do
        if ! wait -n; then
            postprocess_failure=1
        fi
        postprocess_running_jobs=$((postprocess_running_jobs - 1))
    done

    if (( postprocess_failure != 0 )); then
        echo "ERROR: one or more postprocess jobs failed." >&2
        exit 1
    fi
}

run_plot_command() {
    local plot_index=$1
    local plot_spec=$2
    local log_file
    local status
    local -a plot_args=()

    read -r -a plot_args <<< "$plot_spec"
    log_file=$(printf "%s/plot_%03d.log" "$OutDir" "$plot_index")

    if [[ "${DRY_RUN:-0}" == "1" ]]; then
        echo "[dry-run] Would plot command $plot_index: EXPERIMENT_CONFIG_PATH=$OutDir/experiment_config.json MPLBACKEND=${MPLBACKEND:-Agg} python $PlotScript $ExpName --spread_mode $SpreadMode --jobs $Ncore $plot_spec"
        echo "          log: $log_file"
        return
    fi

    mkdir -p "$OutDir"
    echo "Starting plot command $plot_index: $plot_spec"
    set +e
    (
        set -e
        echo "PlotIndex=$plot_index"
        echo "ExpName=$ExpName"
        echo "OutDir=$OutDir"
        echo "PlotSpec=$plot_spec"
        echo "LogFile=$log_file"
        echo "Command=EXPERIMENT_CONFIG_PATH=$OutDir/experiment_config.json MPLBACKEND=${MPLBACKEND:-Agg} python $PlotScript $ExpName --spread_mode $SpreadMode --jobs $Ncore $plot_spec"
        echo "Started at $(date)"

        # Global SpreadMode and --jobs (Ncore load workers) go first so a
        # per-entry override in plot_list wins (argparse keeps the last
        # occurrence). Plot commands run serially; Ncore parallelizes the
        # data-loading phase within each single plot instead.
        # EXPERIMENT_CONFIG_PATH keeps BenchPlots reading from this driver's
        # OutDir even when OutDir is overridden away from the default root.
        EXPERIMENT_CONFIG_PATH="$OutDir/experiment_config.json" \
            MPLBACKEND="${MPLBACKEND:-Agg}" python "$PlotScript" "$ExpName" --spread_mode "$SpreadMode" --jobs "$Ncore" "${plot_args[@]}"

        echo "Finished at $(date)"
        echo "PLOT_SUCCESS at $(date)"
    ) > "$log_file" 2>&1
    status=$?
    set -e

    if (( status != 0 )); then
        {
            echo
            echo "ERROR: plot command failed with exit status $status at $(date)"
        } >> "$log_file"
        echo "Failed plot command $plot_index (status $status; log: $log_file)" >&2
        return "$status"
    fi

    echo "Finished plot command $plot_index (log: $log_file)"
}

queue_or_plot_command() {
    # Plot commands always run one at a time. Ncore is instead passed to
    # BenchPlots.py as --jobs to parallelize the data-loading phase within each
    # single plot (see run_plot_command).
    run_plot_command "$@"
}

wait_for_plot_commands() {
    # Plots run serially, so there is nothing to wait for.
    return
}

run_plot_commands() {
    local plot_index=0
    local plot_spec

    if ! is_truthy "$do_plot"; then
        echo "Plot stage disabled: do_plot=$do_plot"
        return
    fi

    if (( ${#plot_list[@]} == 0 )); then
        echo "No plot commands selected."
        return
    fi

    echo "Starting plot stage"
    echo "Plot commands run serially; per-plot load workers (--jobs)=$Ncore"

    for plot_spec in "${plot_list[@]}"; do
        plot_index=$((plot_index + 1))
        queue_or_plot_command "$plot_index" "$plot_spec"
    done

    wait_for_plot_commands
}

run_case_pipelines() {
    local stages=$1
    local record
    local case_count=0

    if (( ${#run_case_records[@]} == 0 )); then
        echo "No cases selected for simulation."
        return
    fi

    for record in "${run_case_records[@]}"; do
        case_count=$((case_count + 1))
        queue_or_run_pipeline "$stages" "$record"
    done

    wait_for_pipelines
    echo "Case pipelines attempted: $case_count"
}

run_state_machine_pipelines() {
    local line
    local state
    local record
    local caseName
    local attempted=0
    local skipped=0

    if (( ${#pipeline_state_records[@]} == 0 )); then
        echo "No cases found in experiment_config.json."
        return
    fi

    for line in "${pipeline_state_records[@]}"; do
        state=${line%%$'\t'*}
        record=${line#*$'\t'}
        caseName=${record%%$'\t'*}

        case "$state" in
            RUN_INCOMPLETE)
                echo "Case $caseName: $state -> full rerun"
                queue_or_run_pipeline rerun_full "$record"
                attempted=$((attempted + 1))
                ;;
            POSTPROC_INCOMPLETE)
                echo "Case $caseName: $state -> postprocess"
                queue_or_run_pipeline postproc_only "$record"
                attempted=$((attempted + 1))
                ;;
            RAW_REMAINING)
                if is_truthy "$delete_raw"; then
                    echo "Case $caseName: $state -> resume raw deletion"
                    queue_or_run_pipeline delete_only "$record"
                    attempted=$((attempted + 1))
                else
                    skipped=$((skipped + 1))
                fi
                ;;
            DONE)
                skipped=$((skipped + 1))
                ;;
            *)
                echo "ERROR: unknown pipeline state '$state' for case $caseName" >&2
                exit 1
                ;;
        esac
    done

    wait_for_pipelines
    echo "Restart pipelines attempted: $attempted (complete cases skipped: $skipped)"
}

enforce_delete_raw_mode_gate() {
    case "$EffectiveRunMode" in
        postproc|postproc_restart) ;;
        *) return ;;
    esac

    if is_truthy "$delete_raw"; then
        echo "ERROR: run_options.delete_raw=T in $OutDir/experiment_config.json." >&2
        echo "       postproc and postproc_restart are disabled for delete_raw experiments because" >&2
        echo "       raw files are deleted after each verified per-case postprocess. Use" >&2
        echo "       RunMode=restart instead: it reruns missing cases, finishes incomplete" >&2
        echo "       postprocesses, and resumes raw deletion." >&2
        exit 2
    fi
}

run_postprocess_cases() {
    local caseName

    if (( ${#postprocess_case_names[@]} == 0 )); then
        echo "No cases selected for postprocess."
        return
    fi

    echo "Starting postprocess stage"
    echo "Postprocess case concurrency=$Ncore"
    echo "Per-case ensemble concurrency=$PROCESS_ENSEMBLE_CORES"

    for caseName in "${postprocess_case_names[@]}"; do
        queue_or_postprocess_case "$caseName"
    done

    wait_for_postprocess_cases
}

print_run_header() {
    echo "RunMode=$EffectiveRunMode"
    echo "OutDir=$OutDir"
    echo "Ncore=$Ncore"
    echo "Postprocess case concurrency=$Ncore"
    echo "PROCESS_ENSEMBLE_CORES=$PROCESS_ENSEMBLE_CORES"
    if is_simulation_mode "$EffectiveRunMode"; then
        echo "n_ensemble=$n_ensemble"
        echo "n_part=$n_part"
        echo "isbin=$isbin"
        echo "isSRJD=$isSRJD"
        echo "modes_pattern=$modes_pattern"
    fi
    if [[ "$EffectiveRunMode" == "initial" ]]; then
        echo "delete_raw=$delete_raw (from shell parameter; will be recorded in experiment_config.json)"
    else
        echo "delete_raw=$delete_raw (authoritative value from experiment_config.json where loaded)"
    fi
    echo "do_plot=$do_plot"
    echo "SpreadMode=$SpreadMode"
    if is_truthy "$do_plot"; then
        echo "Plot command count=${#plot_list[@]}"
        echo "Plot commands run serially; per-plot load workers (--jobs)=$Ncore"
    else
        echo "Plot command count=0"
        echo "Plot commands run serially; per-plot load workers (--jobs)=0"
    fi
    echo "DRY_RUN=${DRY_RUN:-0}"
    if (( Ncore == 1 )); then
        echo "Execution mode=serial simulation queue"
    else
        echo "Execution mode=parallel simulation queue, max_jobs=$Ncore"
    fi
}

main() {
    parse_args "$@"
    case "$EffectiveRunMode" in
        restart|param_update|postproc|postproc_restart)
            load_run_options_from_config
            ;;
    esac
    validate_config
    enforce_delete_raw_mode_gate
    print_run_header

    case "$EffectiveRunMode" in
        initial)
            load_initial_case_records
            run_case_pipelines run_full
            ;;
        restart)
            load_pipeline_state_records
            run_state_machine_pipelines
            ;;
        param_update)
            sync_config_cases_from_parameters
            load_partmc_restart_case_records
            run_case_pipelines rerun_full
            ;;
        postproc)
            load_all_postprocess_case_records
            run_postprocess_cases
            ;;
        postproc_restart)
            load_incomplete_postprocess_case_records
            run_postprocess_cases
            ;;
        plot_only)
            ;;
    esac

    run_plot_commands

    echo "Selected case pipelines: ${#run_case_records[@]}"
    echo "Selected state-machine cases: ${#pipeline_state_records[@]}"
    echo "Selected postprocess-only cases: ${#postprocess_case_names[@]}"
    if is_truthy "$do_plot"; then
        echo "Selected plot commands: ${#plot_list[@]}"
    else
        echo "Selected plot commands: 0"
    fi
}

main "$@"
