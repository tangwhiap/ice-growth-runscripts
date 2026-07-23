#!/bin/bash

set -euo pipefail

OutRoot="/data/keeling/a/wenhant2/e/modeldata2/partmc_cases2/drop_ice"
ExpName=${ExpName:-default_ens10}
Execute=0
positional_count=0
positional_exp_name=

usage() {
    echo "Usage: $0 EXP_NAME [--execute]"
    echo "       ExpName=EXP_NAME $0 [--execute]"
    echo
    echo "Default mode is preview only. Add --execute to delete matching files."
    echo "Only files named freezing_part_0*_00*.nc in one-level case directories are targeted."
    echo "The first output frame of each ensemble (freezing_part_*_00000001.nc) is kept"
    echo "as a metadata safety net."
}

die() {
    echo "ERROR: $*" >&2
    exit 2
}

for arg in "$@"; do
    case "$arg" in
        --execute)
            Execute=1
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --*)
            die "unknown option: $arg"
            ;;
        *)
            positional_count=$((positional_count + 1))
            positional_exp_name=$arg
            ;;
    esac
done

if (( positional_count > 1 )); then
    usage >&2
    die "pass at most one EXP_NAME argument"
fi

if (( positional_count == 1 )); then
    ExpName=$positional_exp_name
fi

if [[ -z "$ExpName" ]]; then
    usage >&2
    die "ExpName must be set by argument or environment variable"
fi

if [[ "$ExpName" == "." || "$ExpName" == ".." ]]; then
    die "unsafe ExpName: $ExpName"
fi

if [[ ! "$ExpName" =~ ^[A-Za-z0-9._=-]+$ ]]; then
    die "unsafe ExpName: only A-Za-z0-9._=- are allowed"
fi

if [[ ! -d "$OutRoot" ]]; then
    die "output root does not exist: $OutRoot"
fi

OutDir="$OutRoot/$ExpName"
if [[ ! -d "$OutDir" ]]; then
    die "experiment output directory does not exist: $OutDir"
fi

OutRootReal=$(realpath "$OutRoot")
OutDirReal=$(realpath "$OutDir")
case "$OutDirReal" in
    "$OutRootReal"/*)
        ;;
    *)
        die "resolved OutDir is outside OutRoot: $OutDirReal"
        ;;
esac

echo "ExpName=$ExpName"
echo "OutDir=$OutDirReal"
if (( Execute == 1 )); then
    echo "Mode=execute"
else
    echo "Mode=preview"
fi

case_count=0
matching_case_count=0
total_files=0

while IFS= read -r -d '' case_dir; do
    if [[ -L "$case_dir" ]]; then
        echo "Skipping symlink case directory: $case_dir" >&2
        continue
    fi
    if [[ ! -d "$case_dir" ]]; then
        continue
    fi

    case_count=$((case_count + 1))
    matches=()
    # Deletable raw files; keep this pattern in sync with delete_case_raw in
    # loop_drop_ice_run.sh and RAW_DELETE_GLOB/RAW_KEEP_GLOB in
    # process_iceGrowth.py. The first frame of each ensemble is kept.
    while IFS= read -r -d '' file_name; do
        matches+=("$file_name")
    done < <(find "$case_dir" -maxdepth 1 -type f -name 'freezing_part_0*_00*.nc' \
        ! -name 'freezing_part_*_00000001.nc' -print0 | sort -z)

    file_count=${#matches[@]}
    if (( file_count > 0 )); then
        matching_case_count=$((matching_case_count + 1))
        total_files=$((total_files + file_count))
        printf "Case: %s (%d file(s))\n" "$case_dir" "$file_count"
        for file_name in "${matches[@]}"; do
            printf "  %s\n" "$file_name"
        done

        if (( Execute == 1 )); then
            (
                cd "$case_dir"
                find . -maxdepth 1 -type f -name 'freezing_part_0*_00*.nc' \
                    ! -name 'freezing_part_*_00000001.nc' -delete
            )
        fi
    fi
done < <(find "$OutDirReal" -mindepth 1 -maxdepth 1 -print0 | sort -z)

echo "Scanned case directories: $case_count"
echo "Case directories with matching raw PartMC files: $matching_case_count"
echo "Matching raw PartMC files: $total_files"

if (( Execute == 1 )); then
    echo "Deleted matching files."
else
    echo "Preview only; rerun with --execute to delete matching files."
fi
