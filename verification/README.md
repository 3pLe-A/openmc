# Verification material for `dynamic-mc`

**All results here come from an unreviewed research prototype.** They were made by one team on one workstation, and nobody else has
repeated them. Recalculations, corrections and suggestions are very welcome: please open an issue in this repository.

Scripts, notebooks, small result files, plots and reports. Start with `PRERELEASE_TESTS.md`.

| Folder or file | Content |
|---|---|
| `PRERELEASE_TESTS.md` | all pre-release tests, sections A to J, with failures and corrections |
| `IMPLEMENTATION_NOTES.md` | design, equations and first results (13 December 2026) |
| `basic/` | infinite medium, AZURV1, two-group slab, pin cell |
| `benchmarks_validation/` | unchanged eigenvalues, speed, Rossi-alpha, stationarity, precise k |
| `demo/` | result of a short pin-cell example |
| `prerelease/taskA/` | fix of the analog fission tallies |
| `prerelease/depletion_to_transient/`, `transient_to_depletion/` | chains with depletion (B, C) |
| `prerelease/feedback/` | two-way coupling with a finite-volume program and COMSOL 6.2 (D, F, G) |
| `prerelease/prompt_jump/` | first milliseconds after a step (E) |
| `prerelease/c5g7_td/` | C5G7-TD benchmark (H) |
| `prerelease/full_core_feedback/` | BEAVRS full core with fuel-temperature feedback (I) |
| `prerelease/full_core_early_gap/` | why that case differs from point kinetics (J) |

## Looking at the results

Start Jupyter in the folder that holds the notebook. H, I and J read only the small result files and run in seconds; they need
`numpy` and `matplotlib`. The other notebooks hold the full scripts and need this branch of OpenMC to run.

## Repeating the runs

Build this branch, then set the paths that the scripts use:

```bash
export OPENMC_SRC=/path/to/this/repository
export OPENMC_TD_ROOT=$OPENMC_SRC/verification
export OPENMC_DATA=/path/to/cross/sections   # holds endfb-viii.0-hdf5/, endfb-vii.1-hdf5/ and chains/
export BEAVRS_XML=/path/to/beavrs.xml        # only for the full core
```

Python scripts and notebooks run from their own folder. The scripts assume a conda environment named `openmc-td`; the COMSOL
cases also need COMSOL 6.2, a licence and an environment `comsol-mph` with the MPh package.

## Not included

Statepoints, particle banks and logs (size); nuclear data; the BEAVRS model file (part of the OpenMC performance benchmarks);
the C5G7-TD data and reference curves (`prerelease/c5g7_td/README.md`); job-queue scripts. The `sha256` values in stamp
files belong to the original files; public copies with neutral paths can differ.
