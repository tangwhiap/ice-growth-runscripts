#!/usr/bin/env python
"""Small helpers for loop_drop_ice_run.sh.

The shell script owns job orchestration.  This helper owns JSON config
generation, per-case record emission, log success detection, and safe path
resolution so the shell script does not need large inline Python blocks.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import string
import sys
from pathlib import Path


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
NON_REPEAT_ORDER = [name for name in PARAMETER_ORDER if name != "n_repeat"]
RUN_OPTION_ORDER = ["n_ensemble", "n_part", "isbin", "isSRJD", "modes_pattern", "delete_raw"]
# delete_raw is optional in stored configs (older experiments predate it) and
# defaults to "F"; every other run option must be present.
REQUIRED_RUN_OPTIONS = [name for name in RUN_OPTION_ORDER if name != "delete_raw"]
PIPELINE_STATES = ["RUN_INCOMPLETE", "POSTPROC_INCOMPLETE", "RAW_REMAINING", "DONE"]
CASE_NAME_TEMPLATE = (
    "chis_{chi}_{BackType}_{species1}_{species2}_Dp{Dp}_sigma{log10sigma}_"
    "N{Nconc}_A{A_ratio}_w{vertical_w}_repeat{n_repeat}"
)


def slug(value: object) -> str:
    allowed = set(string.ascii_letters + string.digits + "._=-")
    return "".join(ch if ch in allowed else "_" for ch in str(value))


def build_cases(parameters: dict[str, list[str]]) -> list[dict[str, object]]:
    cases = []
    for values in itertools.product(*(parameters[name] for name in PARAMETER_ORDER)):
        case_parameters = dict(zip(PARAMETER_ORDER, values))
        case_name = slug(CASE_NAME_TEMPLATE.format(**case_parameters))
        cases.append({"case_name": case_name, "parameters": case_parameters})
    return cases


def emit_cases(cases: list[dict[str, object]]) -> None:
    for case in cases:
        params = case["parameters"]
        values = [case["case_name"]] + [str(params[name]) for name in PARAMETER_ORDER]
        print("\t".join(values))


def write_config(config_path: Path, config: dict[str, object]) -> None:
    tmp_path = config_path.with_suffix(config_path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8") as handle:
        json.dump(config, handle, indent=2)
        handle.write("\n")
    tmp_path.replace(config_path)


def read_config(config_path: Path) -> dict[str, object]:
    if not config_path.exists():
        raise SystemExit(f"ERROR: experiment_config.json not found: {config_path}")
    with config_path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def parameters_from_args(args: argparse.Namespace) -> dict[str, list[str]]:
    parameters = {name: list(getattr(args, name)) for name in PARAMETER_ORDER}
    for name in PARAMETER_ORDER:
        if len(parameters[name]) == 0:
            raise SystemExit(f"ERROR: missing parameter list: {name}")
    return parameters


def parameters_from_config(config: dict[str, object]) -> dict[str, list[str]]:
    raw_parameters = config.get("parameters")
    if not isinstance(raw_parameters, dict):
        raise SystemExit("ERROR: experiment_config is missing parameters")

    parameters: dict[str, list[str]] = {}
    for name in PARAMETER_ORDER:
        values = raw_parameters.get(name)
        if not isinstance(values, list):
            raise SystemExit("ERROR: experiment_config parameter %s must be a list" % name)
        if len(values) == 0:
            raise SystemExit("ERROR: experiment_config parameter %s is empty" % name)
        parameters[name] = [str(value) for value in values]
    return parameters


def validate_case_record(case: object) -> tuple[str, dict[str, str]]:
    if not isinstance(case, dict):
        raise SystemExit("ERROR: experiment_config cases must contain objects")

    case_name = case.get("case_name")
    params = case.get("parameters")
    if not isinstance(case_name, str) or not case_name:
        raise SystemExit("ERROR: experiment_config case is missing case_name")
    if not isinstance(params, dict):
        raise SystemExit("ERROR: case %r is missing parameters" % case_name)

    case_parameters: dict[str, str] = {}
    for name in PARAMETER_ORDER:
        if name not in params:
            raise SystemExit("ERROR: case %r is missing parameter %s" % (case_name, name))
        case_parameters[name] = str(params[name])
    return case_name, case_parameters


def validate_run_options(config: dict[str, object]) -> dict[str, object]:
    raw_options = config.get("run_options")
    if not isinstance(raw_options, dict):
        raise SystemExit("ERROR: experiment_config is missing run_options")

    missing = [name for name in REQUIRED_RUN_OPTIONS if name not in raw_options]
    if missing:
        raise SystemExit(
            "ERROR: experiment_config run_options is missing required field(s): %s"
            % ", ".join(missing)
        )

    n_ensemble = raw_options["n_ensemble"]
    if isinstance(n_ensemble, bool) or not isinstance(n_ensemble, int) or n_ensemble < 1:
        raise SystemExit("ERROR: experiment_config run_options.n_ensemble must be a positive integer")

    n_part = raw_options["n_part"]
    if (
        isinstance(n_part, bool)
        or not isinstance(n_part, (int, float))
        or not math.isfinite(n_part)
        or n_part <= 0
    ):
        raise SystemExit("ERROR: experiment_config run_options.n_part must be a positive number")

    for name in ("isbin", "isSRJD"):
        if raw_options[name] not in ("T", "F"):
            raise SystemExit(
                "ERROR: experiment_config run_options.%s must be either 'T' or 'F'" % name
            )

    modes_pattern = raw_options["modes_pattern"]
    if not isinstance(modes_pattern, str) or not modes_pattern.strip():
        raise SystemExit("ERROR: experiment_config run_options.modes_pattern must be a non-empty string")
    if "\t" in modes_pattern or "\n" in modes_pattern or "\r" in modes_pattern:
        raise SystemExit(
            "ERROR: experiment_config run_options.modes_pattern must not contain tabs or newlines"
        )

    delete_raw = raw_options.get("delete_raw", "F")
    if delete_raw not in ("T", "F"):
        raise SystemExit("ERROR: experiment_config run_options.delete_raw must be either 'T' or 'F'")

    options = {name: raw_options[name] for name in REQUIRED_RUN_OPTIONS}
    options["delete_raw"] = delete_raw
    return options


def command_chi_kind(args: argparse.Namespace) -> None:
    chi = float(args.chi)
    eps = 1.0e-12
    if abs(chi) <= eps:
        print("external")
    elif abs(chi - 1.0) <= eps:
        print("internal")
    elif 0.0 < chi < 1.0:
        print("partial")
    else:
        raise SystemExit(f"chi must satisfy 0.0 <= chi <= 1.0, got {args.chi}")


def command_emit_initial_case_records(args: argparse.Namespace) -> None:
    out_dir = Path(args.out_dir)
    run_options = {
        "n_ensemble": args.n_ensemble,
        "n_part": args.n_part,
        "isbin": args.isbin,
        "isSRJD": args.isSRJD,
        "modes_pattern": args.modes_pattern,
        "delete_raw": args.delete_raw,
    }
    run_options = validate_run_options({"run_options": run_options})
    parameters = parameters_from_args(args)

    if len(set(parameters["n_repeat"])) != len(parameters["n_repeat"]):
        raise SystemExit(f"ERROR: repeat_list contains duplicate values: {parameters['n_repeat']}")

    config_path = out_dir / "experiment_config.json"
    new_cases: list[dict[str, object]]

    if config_path.exists():
        config = read_config(config_path)

        if config.get("exp_name") != args.exp_name:
            raise SystemExit(
                "ERROR: existing experiment_config exp_name=%r does not match ExpName=%r"
                % (config.get("exp_name"), args.exp_name)
            )
        if config.get("case_name_template") != CASE_NAME_TEMPLATE:
            raise SystemExit("ERROR: existing experiment_config case_name_template does not match this script")

        existing_parameters = config.get("parameters")
        if not isinstance(existing_parameters, dict):
            raise SystemExit("ERROR: existing experiment_config is missing parameters")

        for name in NON_REPEAT_ORDER:
            if existing_parameters.get(name) != parameters[name]:
                raise SystemExit(
                    "ERROR: existing experiment_config parameter %s differs: existing=%r requested=%r"
                    % (name, existing_parameters.get(name), parameters[name])
                )

        existing_options = validate_run_options(config)
        if existing_options != run_options:
            raise SystemExit(
                "ERROR: existing experiment_config run_options differ: existing=%r requested=%r"
                % (existing_options, run_options)
            )

        existing_repeats = list(existing_parameters.get("n_repeat", []))
        duplicate_repeats = [repeat for repeat in parameters["n_repeat"] if repeat in existing_repeats]
        if duplicate_repeats:
            raise SystemExit(
                "ERROR: requested repeat value(s) already exist in experiment_config: %s"
                % ", ".join(duplicate_repeats)
            )

        new_parameters = {name: list(parameters[name]) for name in NON_REPEAT_ORDER}
        new_parameters["n_repeat"] = list(parameters["n_repeat"])
        new_cases = build_cases(new_parameters)
        existing_names = {case.get("case_name") for case in config.get("cases", [])}
        collisions = [case["case_name"] for case in new_cases if case["case_name"] in existing_names]
        if collisions:
            raise SystemExit("ERROR: new repeat case name(s) already exist: %s" % ", ".join(collisions))

        existing_parameters["n_repeat"] = existing_repeats + list(parameters["n_repeat"])
        config["parameters"] = {name: existing_parameters[name] for name in PARAMETER_ORDER}
        config["run_options"] = run_options
        config.setdefault("cases", []).extend(new_cases)
        write_config(config_path, config)
        print(
            "Updated experiment config: %s (added %d cases; repeats now %s)"
            % (config_path, len(new_cases), config["parameters"]["n_repeat"]),
            file=sys.stderr,
        )
    elif out_dir.exists():
        raise SystemExit(f"ERROR: OutDir exists but experiment_config.json was not found: {out_dir}")
    else:
        out_dir.mkdir(parents=True, exist_ok=False)
        new_cases = build_cases(parameters)
        config = {
            "schema_version": 1,
            "exp_name": args.exp_name,
            "out_dir": str(out_dir),
            "case_name_template": CASE_NAME_TEMPLATE,
            "parameters": {name: parameters[name] for name in PARAMETER_ORDER},
            "run_options": run_options,
            "cases": new_cases,
        }
        write_config(config_path, config)
        print("Wrote experiment config: %s (%d cases)" % (config_path, len(new_cases)), file=sys.stderr)

    emit_cases(new_cases)


def command_emit_all_config_case_records(args: argparse.Namespace) -> None:
    config = read_config(Path(args.config_path))
    for case in config.get("cases", []):
        params = case.get("parameters", {})
        values = [case.get("case_name", "")]
        for name in PARAMETER_ORDER:
            if name not in params:
                raise SystemExit("ERROR: case %r is missing parameter %s" % (case.get("case_name"), name))
            values.append(str(params[name]))
        print("\t".join(values))


def command_sync_config_cases(args: argparse.Namespace) -> None:
    config_path = Path(args.config_path)
    config = read_config(config_path)

    if config.get("case_name_template") not in (None, CASE_NAME_TEMPLATE):
        raise SystemExit("ERROR: existing experiment_config case_name_template does not match this script")

    parameters = parameters_from_config(config)
    expected_cases = build_cases(parameters)
    expected_by_name: dict[str, dict[str, str]] = {}
    for case in expected_cases:
        case_name, case_parameters = validate_case_record(case)
        if case_name in expected_by_name:
            raise SystemExit("ERROR: generated duplicate case name: %s" % case_name)
        expected_by_name[case_name] = case_parameters

    raw_cases = config.get("cases")
    if raw_cases is None:
        raw_cases = []
    if not isinstance(raw_cases, list):
        raise SystemExit("ERROR: experiment_config cases must be a list")

    existing_names: set[str] = set()
    for case in raw_cases:
        case_name, case_parameters = validate_case_record(case)
        if case_name in existing_names:
            raise SystemExit("ERROR: existing duplicate case name: %s" % case_name)
        existing_names.add(case_name)

        expected_parameters = expected_by_name.get(case_name)
        if expected_parameters is not None and case_parameters != expected_parameters:
            raise SystemExit(
                "ERROR: existing case %s parameters do not match its generated case name" % case_name
            )

    expected_names = set(expected_by_name)
    added_count = len(expected_names - existing_names)
    removed_count = len(existing_names - expected_names)

    if added_count == 0 and removed_count == 0 and raw_cases == expected_cases:
        print(
            "Experiment config cases already up to date: %s (cases %d)"
            % (config_path, len(expected_cases)),
            file=sys.stderr,
        )
        return

    config["cases"] = expected_cases
    write_config(config_path, config)
    print(
        "Synced experiment config cases: %s (added %d cases; removed %d cases; total cases %d)"
        % (config_path, added_count, removed_count, len(expected_cases)),
        file=sys.stderr,
    )


def last_meaningful_line(path: Path) -> str:
    chunk_size = 8192
    data = b""
    with path.open("rb") as handle:
        handle.seek(0, os.SEEK_END)
        pos = handle.tell()
        while pos > 0:
            read_size = min(chunk_size, pos)
            pos -= read_size
            handle.seek(pos)
            data = handle.read(read_size) + data
            for raw_line in reversed(data.splitlines()):
                line = raw_line.decode("utf-8", errors="replace").strip()
                if line:
                    return line
    return ""


def success_line(line: str) -> bool:
    return line.startswith("Finished at ") or line.startswith("PARTMC_CASE_SUCCESS ")


def command_emit_failed_config_case_records(args: argparse.Namespace) -> None:
    out_dir = Path(args.out_dir)
    config = read_config(Path(args.config_path))

    failed_count = 0
    for case in config.get("cases", []):
        case_name = case.get("case_name", "")
        params = case.get("parameters", {})
        log_path = out_dir / case_name / "run.log"

        if not log_path.exists():
            reason = "missing run.log"
        else:
            final_line = last_meaningful_line(log_path)
            if success_line(final_line):
                continue
            reason = "final run.log line is not a success marker: %r" % final_line

        failed_count += 1
        print("Restart candidate: %s (%s)" % (case_name, reason), file=sys.stderr)
        values = [case_name]
        for name in PARAMETER_ORDER:
            if name not in params:
                raise SystemExit("ERROR: case %r is missing parameter %s" % (case_name, name))
            values.append(str(params[name]))
        print("\t".join(values))

    print("Restart candidates found: %d" % failed_count, file=sys.stderr)


def command_emit_incomplete_postprocess_case_records(args: argparse.Namespace) -> None:
    from process_iceGrowth import postprocess_output_status

    out_dir = Path(args.out_dir)
    config = read_config(Path(args.config_path))

    incomplete_count = 0
    for case in config.get("cases", []):
        case_name = case.get("case_name", "")
        params = case.get("parameters", {})
        status = postprocess_output_status(case_name, str(out_dir))
        if status.get("complete"):
            continue

        incomplete_count += 1
        print(
            "Postprocess restart candidate: %s (%s)"
            % (case_name, status.get("reason", "incomplete postprocess output")),
            file=sys.stderr,
        )
        values = [case_name]
        for name in PARAMETER_ORDER:
            if name not in params:
                raise SystemExit("ERROR: case %r is missing parameter %s" % (case_name, name))
            values.append(str(params[name]))
        print("\t".join(values))

    print("Postprocess restart candidates found: %d" % incomplete_count, file=sys.stderr)


def command_emit_case_pipeline_states(args: argparse.Namespace) -> None:
    """Classify every configured case for the driver's restart state machine.

    Emits one line per case: STATE<TAB>case_name<TAB>param1<TAB>...
    States: RUN_INCOMPLETE (rerun from scratch), POSTPROC_INCOMPLETE (raw is
    complete, redo/finish postprocess), RAW_REMAINING (postprocess verified,
    deletable raw files remain), DONE (nothing to do).
    """
    from process_iceGrowth import postprocess_output_status, raw_pipeline_status

    out_dir = Path(args.out_dir)
    config = read_config(Path(args.config_path))

    state_counts = {state: 0 for state in PIPELINE_STATES}
    for case in config.get("cases", []):
        case_name, case_parameters = validate_case_record(case)
        log_path = out_dir / case_name / "run.log"

        if not log_path.exists() or not success_line(last_meaningful_line(log_path)):
            state = "RUN_INCOMPLETE"
        else:
            status = postprocess_output_status(case_name, str(out_dir))
            try:
                raw = raw_pipeline_status(case_name, str(out_dir))
            except Exception:
                raw = {"raw_complete_for_postprocess": False, "n_deletable": 0}

            if status.get("complete"):
                state = "RAW_REMAINING" if raw["n_deletable"] > 0 else "DONE"
            elif raw["raw_complete_for_postprocess"]:
                state = "POSTPROC_INCOMPLETE"
            else:
                # Run marked successful but the raw set cannot support a
                # (re)postprocess and outputs are incomplete: unrecoverable
                # without a full rerun.
                state = "RUN_INCOMPLETE"

        state_counts[state] += 1
        values = [state, case_name] + [case_parameters[name] for name in PARAMETER_ORDER]
        print("\t".join(values))

    summary = ", ".join("%s=%d" % (state, state_counts[state]) for state in PIPELINE_STATES)
    print("Pipeline states: %s" % summary, file=sys.stderr)


def command_emit_run_options(args: argparse.Namespace) -> None:
    config = read_config(Path(args.config_path))
    run_options = validate_run_options(config)
    for key in RUN_OPTION_ORDER:
        value = run_options[key]
        print(f"{key}\t{value}")


def command_resolve_case_dir(args: argparse.Namespace) -> None:
    out_dir = Path(args.out_dir).expanduser().resolve(strict=False)
    case_name = args.case_name

    if not case_name or "/" in case_name or case_name in {".", ".."}:
        raise SystemExit("ERROR: unsafe case name: %r" % case_name)

    target = (out_dir / case_name).resolve(strict=False)
    if target.parent != out_dir:
        raise SystemExit(f"ERROR: unsafe case path outside OutDir: {target}")

    print(target)


def add_parameter_list_args(parser: argparse.ArgumentParser) -> None:
    for name in PARAMETER_ORDER:
        parser.add_argument(f"--{name}", nargs="+", required=True)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    chi_kind = subparsers.add_parser("chi-kind")
    chi_kind.add_argument("chi")
    chi_kind.set_defaults(func=command_chi_kind)

    initial = subparsers.add_parser("emit-initial-case-records")
    initial.add_argument("out_dir")
    initial.add_argument("exp_name")
    initial.add_argument("isbin")
    initial.add_argument("isSRJD")
    initial.add_argument("modes_pattern")
    initial.add_argument("n_ensemble", type=int)
    initial.add_argument("n_part", type=float)
    initial.add_argument("delete_raw", choices=["T", "F"])
    add_parameter_list_args(initial)
    initial.set_defaults(func=command_emit_initial_case_records)

    all_cases = subparsers.add_parser("emit-all-config-case-records")
    all_cases.add_argument("config_path")
    all_cases.set_defaults(func=command_emit_all_config_case_records)

    sync_cases = subparsers.add_parser("sync-config-cases")
    sync_cases.add_argument("config_path")
    sync_cases.set_defaults(func=command_sync_config_cases)

    failed_cases = subparsers.add_parser("emit-failed-config-case-records")
    failed_cases.add_argument("out_dir")
    failed_cases.add_argument("config_path")
    failed_cases.set_defaults(func=command_emit_failed_config_case_records)

    incomplete_postprocess = subparsers.add_parser("emit-incomplete-postprocess-case-records")
    incomplete_postprocess.add_argument("out_dir")
    incomplete_postprocess.add_argument("config_path")
    incomplete_postprocess.set_defaults(func=command_emit_incomplete_postprocess_case_records)

    pipeline_states = subparsers.add_parser("emit-case-pipeline-states")
    pipeline_states.add_argument("out_dir")
    pipeline_states.add_argument("config_path")
    pipeline_states.set_defaults(func=command_emit_case_pipeline_states)

    run_options = subparsers.add_parser("emit-run-options")
    run_options.add_argument("config_path")
    run_options.set_defaults(func=command_emit_run_options)

    resolve_case = subparsers.add_parser("resolve-case-dir")
    resolve_case.add_argument("out_dir")
    resolve_case.add_argument("case_name")
    resolve_case.set_defaults(func=command_resolve_case_dir)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
