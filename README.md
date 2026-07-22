# ice-growth-runscripts

Batch-run automation and post-processing for my PartMC ice-growth
experiments (the `5_drop_ice` scenario). These scripts drive
[PartMC](https://github.com/compdyn/partmc) — run orchestration,
scenario/config generation, and analysis/plotting — but are **not**
part of PartMC itself and are versioned separately here.

They live inside a PartMC checkout at
`scenarios/9_ice_growth/run_scripts/5_drop_ice/` and are excluded from
that repo's tracking (via `.git/info/exclude`), so PartMC's own history
stays clean and nothing here can leak into a `compdyn/partmc` merge.

## Layout

| Path | Purpose |
|------|---------|
| `loop_drop_ice_run.sh` | Main batch-run driver over the experiment matrix |
| `partmc_submit.sh` | SLURM submission wrapper |
| `experiment_config_tools.py` | Generate per-case PartMC configs |
| `make_init_dist_comp.py`, `make_profile.py` | Build initial size/composition and T/p profiles |
| `aero_init_tools/` | Aerosol initial-condition helpers (e.g. mixing-state `chi`) |
| `settings/` | Scenario input decks (`*.dat`, `run_part.spec`) |
| `process_iceGrowth.py`, `BenchPlots.py` | Post-processing and figures |
| `delete_raw_partmc_nc.sh` | Clean up bulky raw NetCDF output |
| `docs/` | Notes and upgrade plans |

## Notes

- `output/` is a machine-specific symlink to the run-data store and is
  not tracked.
- Run logs (`slurm-*.out`), `__pycache__/`, and one-off diagnostics are
  git-ignored — see `.gitignore`.
