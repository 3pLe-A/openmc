# Pre-release tests of the `dynamic-mc` branch

Workstation (Ryzen 9 7900X, 24 threads, 128 GB), conda env
`openmc-td`, branch `dynamic-mc` (base: OpenMC develop `18473d279`).
All times UTC, 2026-12-21/22. Each task's scripts are Jupyter-readable
notebooks (`*.ipynb`, generated from the `# %%` scripts next to them);
numbers below are copied from the JSON results files in each folder.

The workstation was shared during these runs, so wall times are indicative only.

**This is a research prototype. The code has not been independently reviewed, and nobody else has repeated these results.**
Some sections were corrected later: see "Correction" for error estimates, and section J for the full-core case in section I.

This is a public copy: paths and machine names are neutral, and some run files named below are not included.
`$OPENMC_TD_ROOT` is the folder that holds this file. Private links were removed from the messages of the last two commits, so their public
ids differ from those in the text (same source): `3c155cccf` is `82343840e` and `2023e7a94` is `97df9ab1f`.

---------------------------------------------------------------------------

## A. Analog fission tallies: delayed sites stored as precursors

**Timeline:** 20:53:07 start · 20:54:35 failing test reproduced (segfault)
· 20:56 fix · 20:57:28 rebuilt · 21:11:28–21:14 single-thread bitwise runs
· 21:15:37 commit.

### Defect
In `create_fission_sites` (`src/physics.cpp`, `src/physics_mg.cpp`) a
delayed site whose emission time lies beyond the time cutoff executed
`continue` *after* the loop counter had counted it. `n_bank` and
`wgt_bank` therefore included the site, but no `NuBank` entry was written
and `n_delayed_bank` was not incremented. Consequences:

* `score_fission_eout` loops `i < n_bank` over `nu_bank` → reads past the
  end of the vector. Reproduced as a **segmentation fault** (gdb:
  `score_fission_eout ← score_general_mg ← score_analog_tally_mg`).
* analog `prompt-nu-fission` without EnergyoutFilter uses
  `1 − n_delayed/n_bank` → delayed sites scored as prompt;
* analog `delayed-nu-fission` misses those sites.

In dynamic mode this affects **every delayed site that becomes a
precursor**. The same mismatch exists **upstream** (develop `18473d279`) in
a plain fixed-source run with a neutron time cutoff: the time-cutoff test
case segfaults with the unpatched library too (positive control below).

### Fix (commit `3c155cccf`)
Every counted site gets its `nu_bank` entry (weight, energy, delayed
group) and is counted in `n_delayed_bank`; it is only not transported
(dynamic mode: `bank_precursor`, which appends to an unbounded vector and
cannot fail). The case "site cannot be stored" exists only for the shared
eigenvalue fission bank: the loop still `break`s before the site is
counted, so `n_bank == nu_bank.size()` in all cases. Parent/progeny ids
are assigned only to transported sites, as before. Eigenvalue mode has no
time cutoff, so its code path and random-number sequence are unchanged.

### Tests added (`tests/unit_tests/test_dynamic.py`)
Tallies `nu-fission`, `prompt-nu-fission`, `delayed-nu-fission`, analog
vs track-length, without filter, with `DelayedGroupFilter`, with
`EnergyoutFilter`, and with both:

| case | model | comparisons | max \|z\| | delayed fraction (analog) |
|---|---|---|---|---|
| `mg[dynamic]` | 2-group infinite medium, 2 DG (λ = 0.05 and 500 /s), prompt χ fast / delayed χ thermal | 10 | 0.71 | 0.0503 (exact 0.05) |
| `mg[time-cutoff]` | same, no dynamic mode, `time_neutron` cutoff | 10 | 0.16 | 0.0501 (exact 0.05) |
| `ce` | U-235/H2O infinite medium, dynamic, 6 DG, ENDF/B-VII.1 | 18 | 1.96 | 0.00649 |

In the MG model the thermal EnergyoutFilter bin of analog `nu-fission` is
exactly the delayed production, and it is checked against the
track-length `delayed-nu-fission`. *Caveat:* analog and track-length
estimates come from the same histories and are positively correlated, so
z computed with independent errors is conservative (small).

### Results of existing tests
* Dynamic tests (3 old + 4 new unit tests + `dynamic_mg` regression):
  **7/7 pass** (the parametrized MG test counts twice).
* 28 regression directories and 7 unit-test files touching fission/delayed
  tallies, time cutoff, IFP, MGXS, eigenvalue (`pytest -n 10`): 98 passed,
  58 failed, 3 skipped. The failures also fail before the fix, with the
  same status, because the references were generated with the NNDC data
  and a strict-FP build (here: ENDF/B-VII.1 from openmc.org, no strict
  FP). Exception: 5 `test_lib` mesh/property tests flipped
  pass→fail under xdist; `test_lib.py` passes 59/59 when run serially
  (known parallel flakiness, already noted in IMPLEMENTATION_NOTES).

### Bitwise check of eigenvalue results
Three eigenvalue cases with six analog/track-length fission tallies each
(EnergyoutFilter, DelayedGroupFilter): CE PWR pin cell (5000 × 30),
CE PWR assembly (5000 × 25), MG 2-group (20000 × 30).

| comparison | result |
|---|---|
| old vs new library, **1 thread** | k_generation, k_combined and all tally results **bitwise identical** in all three cases |
| old vs new library, 24 threads | max relative difference 8.6e-15 |
| new vs new (same binary twice), 24 threads | max relative difference 2.7e-14 |

So the 24-thread differences are OpenMP summation order, not the change.
Pitfall found while doing this: a build-tree `openmc` executable has a
DT_RPATH that lists the *installed* `libopenmc.so` first, so
`LD_LIBRARY_PATH` cannot select the old library; `LD_PRELOAD` was used and
checked with `ldd`. Positive control: the old library still segfaults on
the time-cutoff case (exit 139), the new one exits 0.

Formatting: clang-format 18.1.8 (pip wheel in a temporary venv); it also
re-ordered one include and re-wrapped one line from the earlier
dynamic-mc commits.

---------------------------------------------------------------------------

## Patch and merge with upstream

* `dynamic-mc.patch`: `git format-patch 18473d279..HEAD` (6 commits: the
  4 dynamic-mc commits, the Task A fix `3c155cccf` and the docstring commit
  `2023e7a94` documenting `DynamicResults.times`). The `git am` check below
  was done with the first 5; the 6th changes only a docstring.
  Applied with `git am` to a clean checkout of `18473d279` it reproduces
  the branch exactly (tree `550909adf…` identical).
* Merge with upstream develop `687f630f8` (10 commits ahead of the base),
  done in a throw-away `git clone --shared` (main branch not rebased):
  **one conflict**, `openmc/lib/__init__.py`, both sides append one import
  (`from .dynamic import *` / `from .deplete import cram_solve`) → keep
  both. `include/openmc/capi.h` and `openmc/settings.py` merge
  automatically.
* Relevant upstream change: #4182 removes a double application of filter
  weights for `delayed-nu-fission` with EnergyoutFilter +
  DelayedGroupFilter in `score_fission_eout` — the same function the Task
  A fix feeds. The two changes are independent (weights vs. bank
  bookkeeping); the Task A tests use unit filter weights.
* Merged tree built (Release, MPI, DAGMC; not installed) and tested
  21:58–22:04 with `test_dynamic.py`, `dynamic_mg`, `mg_basic_delayed`
  (whose reference upstream regenerated in #4182) and `time_cutoff`:
  **9 passed**. A first attempt failed one dynamic test with a
  `double free` at exit: my test harness loaded two copies of
  `libopenmc.so` (an `LD_PRELOAD` of the build library plus a *copy* of
  it in the package folder, opened by ctypes), which split the C++ global
  state. With a symlink instead of a copy the test passes. Not a merge
  problem, but worth knowing when testing build trees side by side.

---------------------------------------------------------------------------

## B. Depletion → eigenvalue → transient

**Timeline:** 21:17:01 depletion start (direct tallies) · 21:21:20
aborted (too slow) · 21:21:59–23:45:26 depletion (8606 s) · 23:45–23:54
export (three restarts for bugs in my export code) · 23:54:42 burned IFP
start · 00:22:36 aborted (slow λ tally) and restarted · 00:57:09 burned
IFP done (2071 s) · 01:00:15 fresh IFP done · 01:00–02:14 boron worth and
k1 runs · 02:14:00–04:39:23 transients null/plus/minus · 04:39:25
missing-nuclide check · 04:40:44 results_B.json (complete data; regenerated
after the plateau-error correction).

### Depletion
Pin cell of V4 (UO2 3.1 %, 10.3 g/cm³, Zr clad, 0.74 g/cm³ water with
1000 ppm boron, all 294 K, reflective, 20 cm), ENDF/B-VIII.0. **Chain:
`chain_endfb80_pwr.xml`, the full ENDF/B-VIII.0 chain (3820 nuclides, PWR
yields)** — the simplified CASL chain was not available locally. CECM,
38 W/gHM, 13 steps (0.1 … 5 MWd/kg) to **35.000 MWd/kgHM** (921.05 d),
20k × 120 per transport.

* Direct reaction-rate tallies for the 557 transport nuclides ran at
  ~4e3 histories/s (first attempt, aborted). Used instead:
  `reaction_rate_mode='flux'` (SHEM-361 spectrum collapse) with direct
  fission and (n,γ) tallies for U-234…238, Np-237, Pu-238…242, Am-241,
  Xe-135, Sm-149. *Approximation:* the other nuclides' rates come from
  the 361-group collapse.
* k(1000 ppm): 1.227 fresh → 0.877 at 35 MWd/kg (boron held constant).

### Export and nuclide handling
`Results.export_to_materials(-1, nuc_with_data=…)` keeps the 551 nuclides
with cross sections. **1356 nuclides with nonzero inventory have no
cross sections** (largest: Zr-97, C-14, Y-93, Sr-91, Tc-99m, Sb-127,
La-141 …); together 3.9e-6 of the fuel atoms; they are dropped from
transport (the coupled operator also excludes them). HM mass 95.707 g;
Xe-135 at the end 7.4e-9 atoms/b-cm. API pitfalls hit: `export_to_materials`
needs a `materials.xml` path even when `nuc_with_data` is given, and
`nuc_with_data` must be a sequence, not a set.

**IC with nuclides absent from the model:** burned IC + fresh-fuel model
→ `ERROR: Nuclide Pu241 of the dynamic initial condition is not present
in the model.` after 2.2 s (exit 255). Clean failure, no crash.

### Kinetics (IFP, 10 generations)
| | burned (35 MWd/kg) | fresh |
|---|---|---|
| run | 100k × 250 (50 inactive), 2071 s | 100k × 300, 185 s |
| k0 | 0.87692 ± 0.00020 | 1.23113 ± 0.00018 |
| β_eff | **0.004572 ± 0.000059** | **0.006870 ± 0.000052** |
| Λ_IFP / Λ_dyn | 22.07 / 19.35 ± 0.02 µs | 17.73 / 21.82 µs |

**Burnup lowers β_eff by 0.00230 ± 0.00008 (−33.5 %, ~29 σ).** The fresh
values reproduce V4 (0.006888, 21.8 µs). *Flag:* before the run I had
noted 0.0052–0.0056 as the expected burned value; the result is lower
than that estimate and than typical end-of-cycle core values (~0.005).
Not explained here (infinite pin, constant 1000 ppm, ENDF/B-VIII.0 Pu
data are candidates); the transients below are consistent with it.

*Performance finding:* active IFP batches in the burned fuel ran ~13×
slower than inactive ones because a track-length λ tally
(`delayed-nu-fission`, `decay-rate` × 8 groups, material total) evaluates
the delayed data of all 551 nuclides on every track. The analog estimator
removes the cost. Burned fuel transports at ~1.3e4 particles/s (~15×
slower than the fresh pin), which forced smaller transient runs.

### Reactivities
Boron worth runs (±50 ppm, 30k × 100) and precise k1 runs (100k × 220) at
982.9 and 1028.6 ppm. ρ_dyn from a weighted straight-line fit of k(ppm)
through all five independent k runs (χ² = 5.1 for 3 dof), with
ρ = 1 − k0_stored / k_fit(ppm) because the transient is normalised by the
k0 stored in the IC file:

| case | ppm | ρ_dyn | ρ/β_burned | direct 1 − k0/k1 |
|---|---|---|---|---|
| null | 1000 | −15 ± 13 pcm | −0.03 ± 0.03 | — |
| plus | 982.9 | +100 ± 17 pcm | **+0.22 ± 0.04** (target ~0.3; noisy worth runs) | +80 ± 32 pcm |
| minus | 1028.6 | −208 ± 17 pcm | **−0.46 ± 0.04** | −193 ± 31 pcm |

### Transients vs point kinetics
0–20 ms, 16 steps, N = 2000, 6 replicas (~55 min per case on the shared
machine). Plateau = mean of the last five steps **within each replica**,
error from the replica spread (t with 5 dof); PK band from σ(ρ).

| case | MC plateau | PK burned | PK fresh | z burned (incl. ρ) | z fresh (incl. ρ) |
|---|---|---|---|---|---|
| null | 1.008 ± 0.030 | 0.969 | 0.979 | +1.01 | +0.86 |
| plus | 1.272 ± 0.118 | 1.254 | 1.165 | +0.14 | +0.88 |
| minus | 0.671 ± 0.037 | 0.692 | 0.769 | −0.49 | **−2.45** (t −2.64, p = 0.046) |

* The null transient is flat within statistics (per-step error 6.7 %).
* The transients **favour the burned kinetics parameters over the fresh
  ones at ~2.5 σ (minus case)**; the plus case does not discriminate.
  (An earlier version of this result quoted 4 σ, using a plateau error
  that treated correlated steps as independent — see the correction
  section.)
* Per-step: in the minus case one step (8.75 ms) has z = −9.8 because its
  6-replica σ is 3–5× smaller than its neighbours' (a 5-dof σ estimate);
  with a neighbour σ it is ≈ −2.5. The first four minus steps lie ~1.4 σ
  below PK (faster prompt drop) — the prompt-jump question of test E.

---------------------------------------------------------------------------

## C. Transient → depletion

**Timeline:** 02:26:07 1 s transient start · 03:22:18 end (3371 s) ·
03:27:43 first depletion launch fails (bug, below) · 03:28–03:38 F0
eigenvalue run · 03:38–03:46 coupled history hand-over · 03:46–03:50
coupled state hand-over · 03:50–03:58 one-group cross sections and the two
frozen-cross-section runs · 03:58 analysis.

### The ~1 s transient — a hand-over test only (cheap configuration, cost stated)

**2 replicas of 300 particles cannot verify kinetics.** This transient only
supplies a realistic-looking power history and end state for the
hand-over mechanics; its kinetics are not compared with anything.

Burned state of B (35 MWd/kgHM, initial condition from B's IFP run),
boron 1000 → 982.9 ppm (ρ_dyn = +0.22 ± 0.04 β_eff, from B), 0–1.0 s, 17
census steps, **N = 300 neutrons/precursors, 2 replicas**: 3371 s on 24
threads of the shared machine. The burned fuel transports at ~1.3e4
particles/s (551 nuclides), so the configuration of B (N = 2000, 6
replicas) would have taken ~13 h for 1 s.

Consequences, stated plainly: the step powers scatter between 0.2 and
3 P0 with error bars that include zero (plot `C_transient_depletion.png`),
and with 2 replicas the standard deviations themselves have one degree of
freedom. The power history is good enough to exercise the hand-over, not
to verify kinetics. The energy integral averages much of the noise:

* F0 (steady fission rate per unit neutron population): eigenvalue run with
  fission/inverse-velocity tallies, 21584 /s ± 0.10 %; cross-check: mean of
  B's null transient 22343 ± 5.3 % (0.7 σ).
* **E = P0 Σ (F_k/F0) Δt_k = 5255 ± 1000 J = (1.44 ± 0.27) P0·s**,
  P0 = 38 W/g × 95.707 g = 3636.86 W. Expectation from PK with the burned
  kinetics data: ≈ 1.3 P0·s (prompt jump β/(β−ρ) ≈ 1.28, slow rise after) —
  consistent.
* Burnup increment of the transient: **6.36e-7 MWd/kgHM** (total burnup
  35.000 MWd/kgHM, i.e. 1.8e-8 relative).

### Hand-over 1: state (CoupledOperator, `prev_results`)
Post-transient model (982.9 ppm) continued from B's `depletion_results.h5`
(predictor, 1 s + 1 h at P0, 10k × 60 per transport): the new results file
contains B's 14 states plus the new ones; time continues at
921.052632 d; U-235, Pu-239, Xe-135, Cs-137 atoms of the first new state
equal B's last state exactly (relative difference 0).

### Hand-over 2: power history (CoupledOperator, per-bin power)
The MC power history rebinned energy-preservingly into 4 depletion steps
(0–0.01, 0.01–0.1, 0.1–0.5, 0.5–1.0 s; powers 4607, 9631, 2869,
6389 W), then 1 h at P0. Energy of the four steps from the depletion
results (power × Δt) vs the independent integral of the MC curve:
**relative difference 1.5e-8** (the bin widths are stored as rounded
floats). Same continuity as above.

### Inventory effect (frozen cross sections, noise-free)
`IndependentOperator` with one set of one-group cross sections and flux
(SHEM-361 collapse of one transport solution of the burned state), for
both runs: *history* (the 17 MC bins with their powers, then 10 s … 20 h
at P0) and *reference* (same grid, constant P0). Excess energy in the
first second: 1617.94 J in the depletion results = 1617.94 J from the hand
calculation.

| nuclide | N_hist/N_ref − 1 at t = 1 s | at 60 s | at 1 h | at 24 h |
|---|---|---|---|---|
| U-235 | −1.06e-8 | −1.06e-8 | −1.06e-8 | −1.06e-8 |
| U-238 | −2.7e-10 | −2.7e-10 | −2.7e-10 | −2.7e-10 |
| Pu-239 | −2.5e-8 | −2.5e-8 | −2.4e-8 | −1.6e-8 |
| Cs-137, Nd-148 | 3e-10, 5e-11 | 1e-9, 7e-10 | 5.8e-9, 5.6e-9 | 5.8e-9, 5.6e-9 |
| I-131 | 2.5e-10 | 1.3e-9 | 2.0e-7 | 3.7e-7 |
| I-135 | +7.1e-6 | +1.26e-5 | +1.20e-5 | +1.0e-6 |
| **Xe-135** | **−3.65e-5** | −3.61e-5 | −1.99e-5 | +1.3e-6 |
| Sm-149 | −9.7e-7 | −9.7e-7 | −9.6e-7 | −5.8e-7 |
| Br-87, Br-88, I-137, I-138, Kr-90, Kr-91, Xe-140, Cs-141, Nb-100 | **+0.43 … +0.45** | 6e-5 … 5e-3 | ~1e-9 | ~5e-9 |
| Rb-94, Y-98, Sr-98 | +0.45 … +0.51 | ≤3e-8 | ~1e-9 | ~6e-9 |

Reading: the transient released 0.44 P0·s more than the reference
(4.4e-1 of one second, 5e-6 of a day). Long-lived inventories change by
1e-8 — far below anything a depletion calculation resolves. I-135 rises
and **Xe-135 falls** (more burn-out in the higher flux) by 1e-5…4e-5
relative and relax over hours. Short-lived fission products of the
delayed-neutron-precursor type follow the power of the last ~0.1 s
(P/P0 = 1.44 in the last step → +44 %) and return to the reference within
1–10 minutes. Note that these inventory numbers inherit the large
uncertainty of the cheap power history (±19 % on the excess energy, much
more on the last-step power); the *method* is exact, the *input* is noisy.

### Bugs found in C (fixed)
* `DynamicResults.times` holds the N step end times, not the N+1 census
  times; my first energy integral used `np.diff` on it (shape mismatch,
  run stopped). Census times are now taken from `t_start`/`t_end`.

---------------------------------------------------------------------------

## D. Two-way coupling with a separate thermal program

**Status:** done with two second programs: the finite-volume reference
program (`thermal_fd.py`, below) and **COMSOL 6.2** (section "D
(continued)" further down).
The four verifications pass with both.

**Timeline:** 21:32 eigenvalue runs start (nice 19; paused 21:48–22:45 to
give B the CPU) · 23:58 eigen stage done · 00:05–00:10 first coupled run
fails (protocol bug, below) · 00:10 restart · 01:50 case-naming bug found
(below) · 03:07 all coupled runs done · 03:12 analysis.

### Setup
* Fresh UO2 pin cell (same geometry as V4/B), ENDF/B-VIII.0, fuel 956.0 K,
  clad/water 565 K, `temperature = {'method': 'interpolation', 'range':
  (250, 2500)}` (data at 250/294/600/900/1200/2500 K; **no windowed
  multipole data available**).
* Thermal model (identical in all thermal programs): pellet r = 0.4096 cm,
  k = 3 W/m/K, ρc_p = 10300·300 J/m³/K **× 0.2**; gap to 0.418 cm with
  conductance 1e4 W/m²/K (conductive layer, no heat capacity); Zircaloy clad
  to 0.475 cm (k = 16); film h = 3e4 W/m²/K to 565 K; 200 W/cm.
* **Case chosen so that Doppler feedback is visible above statistics:**
  boron dilution 1000 → 943.1 ppm, ρ_ext = 511 ± 16 pcm = 0.73 β_eff, and
  the fuel heat capacity scaled by 0.2. With the nominal heat capacity the
  feedback changes n(50 ms) by only ~9 % (PK estimate), which is about two
  standard deviations of the affordable MC runs. The initial temperature
  profile is unchanged by the scaling.
* Exchange (`exchange.py`): one JSON request/reply per message, written to a
  temporary name and renamed (atomic), per-session file names. `after_step`:
  q(t) = q0 · F_step/F0 with F0 = fission/inverse-velocity from the IC
  eigenvalue run (29008 /s, ±0.03 %) → `advance(t0, t1, q)`.
  `before_step`: returned volume-averaged T_f → `cells[1].set_temperature`.
  `before_replica`: `reset(q0)` (steady state), boron and T reset. Only
  rank 0 talks to the server; T is broadcast (`mpi4py`); runs used 1 rank
  × 24 threads, so the MPI path was not exercised with >1 rank.
* Kinetics/feedback data (separate eigenvalue runs, 150k × 350):
  k0 = 1.20393 ± 0.00014, β_eff = 0.006999 ± 0.000043,
  Λ_dyn = 21.61 ± 0.01 µs; Doppler: k at 806/956/1106 K →
  ρ_dyn = +395 ± 17, 0, −344 ± 16 pcm → **α_D = −2.46 ± 0.08 pcm/K**
  (outer points). The response is mildly non-linear (curvature
  +52 ± 23 pcm over ±150 K, consistent with the usual √T shape); the
  transient spans only 47 K.
* MC: 8 replicas × N = 8000 neutrons/precursors, 28 steps to 50 ms.

### Verification 1 — thermal program with fixed power
| check | result |
|---|---|
| steady profile at q0 vs analytic (40 pellet cells) | max \|ΔT\| = 0.41 K; T̄_f 956.02 vs 955.74 K; centre 1221.3 vs 1221.0 K |
| mesh convergence (10/40/160 cells) | max error 5.39 / 0.41 / 0.031 K (2nd order) |
| power step 2·q0 on the census grid vs fine reference (160 cells, CN) | max \|ΔT̄_f\| = 0.27 K |
| 60 s at 2·q0 → new steady state vs analytic | T̄_f 1347.03 vs 1346.48 K, profile max error 0.83 K |

### Verification 2 — coupled null transient
n/n0 over 28 steps: mean 1.013, rms z = 1.24, max |z| = 3.05 (one step);
T̄_f stays within 954.6–957.6 K. The k0 normalization itself is uncertain
by ±14 pcm (±0.02 β), i.e. ±2 % on a prompt-jump plateau, which is the
size of the observed offset.

### Verification 3 — feedback transient vs PK + the same thermal model
PK (6 groups, measured β_i, λ_i, Λ_dyn) coupled to the FD pin model with
ρ = ρ_ext + α_D (T̄_f − T̄_f0), continuous coupling (operator splitting,
h = 20 µs):

| quantity | MC (coupled) | PK + thermal | PK, no feedback |
|---|---|---|---|
| n(48.8 ms) | 2.598 ± 0.089 | 2.554 | 3.796 |
| peak n | 3.15 ± 0.11 (26 ms) | 3.00 (23 ms) | — |
| T̄_f(50 ms) | 1002.7 K (replica σ 3.9 K) | 1002.1 K | — |

rms z = 1.25 (MC statistics only), 0.84 including the PK band from
σ(ρ_ext) and σ(α_D); max |z| = 2.51. **Observation:** between 3 and 19 ms
all MC points lie 0.3–2.5 σ *below* the PK curve (a run of 14 negative
z), after the peak they lie above. Correlated census populations make
consecutive z dependent, so this is less significant than it looks, but it
is the same prompt-jump region where V3/V4 showed 1.5–4 σ deviations (there
in the other direction). Not resolved here; more replicas would be needed.

**Coupling time step.** The MC driver lags the temperature by one census
step. PK run with the same lag on the MC grid differs from the continuous
reference by at most 1.17 %; on a 2× finer grid by 0.57 % (first order in
Δt). Both are below the MC error per step (2.5–4 %).

### Verification 4 — feedback off
Coupled run with feedback off (temperatures exchanged, not applied) vs a
plain transient without coupling, same seeds, 2 replicas: all bank, weight
and population columns **bitwise identical**; the three track-length step
integrals (OpenMP reductions, see IMPLEMENTATION_NOTES §3.2) differ by
≤ 4.7e-16 relative. The no-feedback run itself agrees with PK without
feedback: rms z = 1.04, n(48.8 ms) = 3.755 ± 0.147 vs 3.796.

### Cost
Exchange round trip 1.3 ms (FD solve 0.6 ms) per step; 224 exchanges per
run. Coupling overhead is negligible next to the transport (8 replicas:
1830–2400 s at nice 19 on a shared machine).

### Bugs found while building D (fixed)
1. Exchange: a new client session restarted its sequence numbers at 1
   while the server continued counting → first transient request never
   served (timeout). Fixed by per-session file names.
2. Driver: the boron step was suppressed only for a case named exactly
   `null`; the run named `null_fd` therefore applied it. That run (correct
   feedback input) was kept as the feedback case, the null case rerun.
3. Analysis: empty delayed-group bins 7–8 (λ = 0) made the PK equilibrium
   0/0. Filtered.
The timeline also contains two `analyze FAILED` entries; both come from
superseded wrapper scripts that continued after their transport child was
stopped, not from the final analysis.

### Limits of the coupling as built
* Only the **total** power goes out and only **one** volume-averaged fuel
  temperature comes back. A real pin has a radial temperature profile
  (centre 1221 K vs surface 690 K here); one effective Doppler temperature
  is an approximation (the volume average is not the Doppler-weighted
  average). Spatial tallies would only be available at the end of a replica
  in the current driver, not per step; per-step mesh power (e.g. a mesh
  tally reset per step via `openmc.lib`) would be needed for 2-D/3-D
  feedback.
* Explicit (lagged) coupling: first-order error in the census step;
  acceptable here (≤1.2 %) but a predictor–corrector iteration would be
  needed for fast feedback.
* Coolant density/temperature were not fed back.

### What COMSOL needs on top of this interface
The protocol is solver-agnostic (scalars over files). For COMSOL the
backend has to keep the solution between exchanges: `comsol_backend.py`
alternates two time-dependent studies, each initialised from the other's
last solution (or from the stationary study after a reset), with the power
as a global parameter. For spatial coupling the interface would have to
carry fields (power density on a mesh → COMSOL interpolation function;
temperature field → OpenMC cell/mesh temperatures), i.e. a mesh-mapping
step on both sides; LiveLink/MPh (Java API) can import such data, but the
current scalar protocol cannot.

---------------------------------------------------------------------------

## D (continued). COMSOL 6.2 as the second program

COMSOL 6.2 on the workstation, driven
through MPh 1.4.0 (Java API) from the new conda env `comsol-mph`; heat
transfer in solids; LiveLink for MATLAB was not needed.

**Checks run interactively (07:33–07:47 UTC):**

| check | result |
|---|---|
| trivial: 2-D axisymmetric cylinder, uniform source, fixed surface T | max error vs analytic 1.4e-11 K over 12 076 nodes (start 7 s, solve 3.3 s) |
| fuel-pin model (1-D axisymmetric pellet/gap/clad, script-generated, saved as `.mph`) — steady vs analytic | T̄_f 955.73979011 vs 955.73979013 K; max error 5.3e-5 K (40 quadratic pellet elements) |
| mesh: 20 / 40 / 80 quadratic elements | max steady error 2.7e-4 / 5.3e-5 / 5.3e-5 K |
| element order: linear (40) | 0.31 K — quadratic needed |
| time integration: default vs rtol 1e-4 | identical to 1e-12 K |
| prescribed 2·q0 history on the census grid vs fine FD (320 cells, CN) | max 4.5 mK (the FD reference's own steady offset) |
| state hand-over between exchanges | each advance starts from the other study's last solution (A/B alternation); verified: study A at t = 0 equals the stationary solution |
| wall time per exchange | median 1.3–1.7 s, max 2.2 s |
| coupled smoke test (1 replica, 5 steps) | passed; server answered every step (1.5–2.3 s), saved its `.mph`, exited on `quit`; no COMSOL process left |

COMSOL's steady T̄_f (955.740 K) is 0.28 K below the 40-cell FD value used
for the initial condition (956.016 K): a −0.7 pcm reactivity step at t = 0,
negligible. MPh pitfalls found: one MPh client per Python process (reuse
it); `Interp` results are (points × stored times) and `EvalGlobal` (1 ×
times) — take the last column; existing numerical features are reached
with `result().numerical(tag)`.

**Coupled runs through the detached queue** (acceptance test
`feedback/ACCEPTANCE_D_COMSOL.md`, stamped 07:47:26 before the runs;
queue started 09:30:36 after a first attempt failed at 09:25 on a bug in my
queue script — `set -u` with a conda activation hook — whose trap stopped
the COMSOL server cleanly). 8 replicas × N = 8000 per case, same seeds and
census grid as the FD runs; 09:33–10:52:57; server quit at 10:52:59, its
process group empty.

| check (through the exchange) | result |
|---|---|
| steady vs analytic | max 5.3e-5 K; T̄_f and centre exact to 1e-8 K |
| 2·q0 step vs 160-cell FD reference | max 18 mK |
| 60 s at 2·q0 vs analytic steady state | T̄_f exact to 2e-6 K, profile max 1e-4 K |

| case (replica level, t with 7 dof) | result | pass |
|---|---|---|
| null vs 1 | mean offset **−1.79 ± 0.64 % (t = −2.80, p ≈ 0.03)**; n(48.8 ms) 1.018 ± 0.027 | yes, but close to the limit (see below) |
| feedback vs PK + thermal (same lag) | −1.8 ± 1.9 % (z −0.46 incl. ρ/α_D band 3.5 %); n(48.8 ms) 2.718 ± 0.118 vs 2.571 (no-feedback PK 3.796); T̄_f(50 ms) 1001.44 ± 1.36 vs 1002.71 K (z −0.94) | yes |
| feedback off vs uncoupled | all exact columns bitwise equal; reduced integrals ≤ 5.3e-16 | yes |
| COMSOL vs FD (feedback case) | offset difference −0.9 ± 2.1 % (t −0.42); T̄_f(50 ms) difference −1.2 ± 1.9 K | yes |

**Null case, flagged:** the −1.8 % offset is within the pre-registered
criterion but has p ≈ 0.03 for 8 replicas. The −0.28 K initial temperature
step (COMSOL's exact steady T̄_f vs the FD value in the IC) adds +0.7 pcm
and would raise n, so it does not explain a negative offset; the FD null
gave +1.28 ± 1.12 % (difference t ≈ −2.4). Read as a 2.5–3 σ fluctuation of
8 replicas, not shown; a 64-replica COMSOL null (~2.5 h) would settle it.

**Cost:** 1.69 s median, 2.3 s max per exchange (COMSOL solve; the file
round trip adds ~0.01 s); 224 exchanges per case, ~6 of ~25 min wall.

---------------------------------------------------------------------------

## E. The prompt-jump region (recurring 1–2.5 σ runs)

**Timeline:** 04:44:28 acceptance test written and stamped
(`prompt_jump/ACCEPTANCE.md`, sha256 `18405dce…`, *before any run*) ·
04:45 and 04:48 two launches failed within 2 s each (my bugs: the child
called `openmc.lib` before `init`, then ran in the wrong directory; no
transport ran) · 04:51:46–05:19:42 null · –05:46:46 m50 · –06:12:42 p50 ·
–06:41:58 m50_half · 06:41:58–07:13:52 m50_lowN · 07:14 analysis.

### Runs
Fresh CE pin cell of V4 (ENDF/B-VIII.0), V4 initial condition, normalised
with the precise k0 = 1.2312538 ± 2.4 pcm; boron change at t = 0;
0–5 ms. New seeds. ρ_dyn from the precise k (2.4 pcm each):

| case | ppm | ρ_dyn | ρ/β | Δt | N | R | wall |
|---|---|---|---|---|---|---|---|
| null | 1000 | 0 ± 1.9 pcm | 0 | 0.25 ms (20 steps) | 20000 | 64 | 1676 s |
| m50 | 950 | +440.6 ± 2.7 pcm | +0.640 | 0.25 ms | 20000 | 64 | 1624 s |
| p50 | 1050 | −440.6 ± 2.8 pcm | −0.640 | 0.25 ms | 20000 | 64 | 1556 s |
| m50_half | 950 | +440.6 | +0.640 | 0.125 ms (40 steps) | 20000 | 64 | 1756 s |
| m50_lowN | 950 | +440.6 | +0.640 | 0.25 ms | 5000 | 256 | 1913 s |

Per-step relative error achieved: median 0.51–0.59 %, maximum 0.55–0.77 %
(aim was ≤ 0.5 %; slightly missed). PK reference: V4 IFP data
(β_eff = 0.006888 ± 0.000101, Λ_dyn = 21.802 ± 0.004 µs, 6 groups); its
parameter uncertainty (ρ, β scale, Λ) enters the covariance.

### Pre-registered tests (full replica covariance)
| test | T² (K) | p(Hotelling) | GLS mean z̄ | pass (p ≥ 0.01, \|z̄\| < 3) |
|---|---|---|---|---|
| null vs 1 | 35.4 (20) | 0.27 | −1.10 | yes |
| m50 vs PK | 17.6 (20) | 0.88 | −0.30 | yes |
| p50 vs PK | 37.0 (20) | 0.23 | −0.62 | yes |
| m50_half vs PK | 124.3 (40) | 0.34 | −0.03 | yes |
| m50 vs m50_half (step size / combing frequency) | 19.0 (20) | 0.84 | −0.39 | yes |
| m50_lowN vs PK | 20.5 (20) | 0.53 | +1.85 | yes |
| m50 vs m50_lowN (combing at N = 5000 vs 20000) | 23.7 (20) | 0.67 | −1.71 | yes |

Supplementary (not pre-registered; per-replica mean relative deviation
over the window, t with 63 dof): null +0.53 ± 0.37 % (t +1.45);
m50 −0.43 ± 0.43 % (t −0.99); p50 −0.01 ± 0.37 % (t −0.03);
m50_half +0.65 ± 0.42 % (t +1.56); m50_lowN +0.49 ± 0.43 % (t +1.14). Note: with strongly correlated steps
the GLS mean can have the opposite sign to the plain mean (null: diagonal
mean z +0.97, GLS −1.10); both are small.

**Few replicas (item 6):** of the disjoint 8- and 10-replica subsets of
the m50 run, 63 % / 50 % show an rms z ≥ 1.12 and 50 % / 50 % a
|mean z| ≥ 0.81 — the values seen in the 10-replica V4/precise-k runs.

### Verdict (against the interpretation written in advance)
* `null` passes → no initial-condition or method bias at early times
  (bound: mean offset +0.5 ± 0.4 %).
* Step size and combing frequency: Δt and Δt/2 agree (p = 0.84);
  population size for combing: N = 5000 (256 replicas) and N = 20000 agree
  (p = 0.67, z̄ −1.71) → no step-size or combing bias detected. (For the
  two-sample tests R_eff = min(R₁, R₂) was used — conservative.)
* `m50` and `p50` pass against point kinetics at ±0.64 β with 0.5 %
  per-step errors.
* **Conclusion: the recurring 1–2.5 σ runs were statistical
  fluctuations read with naive per-step errors from 6–10 replicas and
  with correlated steps treated as independent** (see the correction
  section: every earlier claim drops to |t| < 2 at replica level). No
  defect found; no fix needed.
* **Limit of this test:** point kinetics and the transient agree to
  about ±1 % (95 %) in the 0–5 ms window at ±0.64 β. A spectral or
  spatial relaxation effect smaller than that is not excluded. The m50
  run shows a dip to −1.2 % at 2.5–3 ms that is within statistics and
  absent in the Δt/2 run's mean offset (+0.65 %). As the (b)
  non-point-kinetics estimate only the half-step run was done; no
  fission-matrix or α-mode calculation.

---------------------------------------------------------------------------

## F. Decisive rerun of the feedback case (FD thermal stand-in)

**Question:** is the −4.4 ± 1.5 % offset seen *post hoc* in the 3–19 ms
window of D's 8-replica feedback transient real?

**Timeline:** 07:18:43 acceptance test written and stamped
(`feedback/taskF/ACCEPTANCE_F.md`, sha256 `aa9ba073…`) · 07:19:28–09:25:33
main run (64 replicas, seed 6007, 7564 s) · 09:25:33–12:52:18 half-step
run (64 replicas, seed 6011, Δt/2, 12405 s) · 12:53:15 analysis.

Reference: PK + the same FD thermal model with **the same one-step lag**
as the coupling; parameter covariance from ρ_ext, α_D, β scale, Λ.

| test (Bonferroni, each needs p ≥ 0.005) | main (Δt) | half (Δt/2) |
|---|---|---|
| window 3–19 ms: per-replica mean offset | −1.66 ± 0.96 % (ref. ±3.35 %) → z −0.48, **p 0.63** | −2.07 ± 0.87 % (ref. ±3.23 %) → z −0.62, **p 0.54** |
| whole transient, Hotelling | T² 54.4 (K = 28) → **p 0.38** | T² 992 (K = 56) → **p 0.11** (only 8 dof left: low power) |
| main vs half (step size) | Hotelling p 0.49; max single-step difference 4 % | |

**Verdict:** both pre-registered tests pass. The D window value is not
reproduced at its size (64 replicas: −1.7 ± 1.0 %).

**Qualifications.**
* The window test is dominated by the reference uncertainty (±3.4 % from
  σ(ρ_ext) = 16 pcm and σ(α_D)). Against the central reference only, both
  runs lie low (t −1.7 and −2.4). A common −2 % corresponds to well under
  1 σ of ρ_ext, so it does not point at the coupling; resolving < 2 %
  needs ρ_ext to ~2 pcm (precise k as in E).
* The GLS mean z̄ (pre-registered as information only) came out −4.4
  (main) and +16.7 (half): artefacts of near-singular covariances (rank-4
  reference covariance; 8 dof for K = 56), not deviations. GLS means
  should not be used in this setting.
* The coupling lag itself: lagged vs continuous PK differ by ≤ 1.17 %
  (Δt) and 0.57 % (Δt/2).

**Side check (`taskF/settemp_check/`):** re-setting a cell temperature to
its current value leaves the stored sqrtkT and all transient results
bitwise unchanged; the fb/no-fb runs of D diverge only from step 1, when
feedback first changes the temperature (see the addendum).

---------------------------------------------------------------------------

## G. COMSOL-coupled null transient, 64 replicas (settles D's marginal case)

**Timeline:** 10:55:35 acceptance test written and stamped
(`feedback/taskG/ACCEPTANCE_G.md`, sha256 `8e1b2ac5…`) · 10:56:26–13:48:23
run (64 replicas × N = 8000, seed 7001, same grid; own COMSOL
server) · 13:48:25 server closed ·
13:48:27 analysis.

**Prediction (written before the run):** COMSOL's steady T̄_f is 0.2763 K
below the IC value, i.e. δρ = α_D·ΔT = +0.68 pcm = +0.001 β → expected
offset +0.08 % (sign positive, so it cannot cause the −1.8 % seen with 8
replicas).

| test (64 new replicas only; Bonferroni, each needs p ≥ 0.005) | result |
|---|---|
| per-replica mean offset vs prediction, incl. k0-normalization uncertainty (σ = 11.4 pcm → 1.3 %) | +0.74 ± 0.39 %, z = +0.53, **p = 0.60** (MC only: z = +1.91) |
| Hotelling over 28 steps, full covariance | T² = 26.3, **p = 0.95** |
| *information:* first 8 replicas | −1.87 ± 0.64 % (MC-only z −2.93) |
| *information:* pooled 72 replicas | +0.45 ± 0.36 % (z +0.32), Hotelling p 0.75 |

**Verdict:** both tests pass; the 8-replica −1.8 % was a fluctuation (the
new replicas lie on the other side of the prediction). The k0
normalization of the IC run (±11 pcm → ±1.3 % on n) is the largest
uncertainty in any null comparison here; a precise k0 (as in E) would be
needed to go below ~1 %. COMSOL cost: 1792 exchanges, 1.36 s median,
2.57 s max.

---------------------------------------------------------------------------

## Correction: multi-step significances treated census steps as independent

Census steps of one replica are strongly positively correlated (each
census inherits the previous population). Several earlier analyses
nevertheless combined steps as if independent:

* a late-time **plateau** as inverse-variance weighted mean of the late
  steps with σ = 1/√Σ(1/σ_k²) (`verification/analyze_all.py`,
  `precise_k/scripts/pincell_precise.py`, and test B in this report);
* **mean z / rms z over steps** read as if the steps were independent.

Recomputed from the saved per-replica data (`dynamic.h5` of every run; no
new simulation), script `prompt_jump/recheck_correlated.py`, results
`prompt_jump/recheck_correlated.json`. Replica-level replacements: the
plateau is averaged *within each replica* and its error is the replica
spread (t with R−1 dof); the "mean z" is replaced by the per-replica mean
relative deviation over all steps, D_r = mean_k(n_rk/y_k − 1), with its
replica spread. A full-covariance (Hotelling) test is impossible for these
runs (R − 1 ≤ K: 8–10 replicas, 16–48 steps). Per-step z values are
correct marginally and are unchanged.

| run | quantity | old | new (replica level) | conclusion |
|---|---|---|---|---|
| V1 MG infinite, 1 DG and 6 DG, ±ρ, 10 replicas | mean z over 48 steps | −0.16 … +0.77 | mean offset −0.21 … +2.06 %, \|t\| ≤ 1.97 (largest: 6 DG −0.5β, +0.54 ± 0.27 %, p = 0.08) | unchanged: no bias detected. (No plateau was quoted for V1.) |
| V3 slab +0.295β (8 replicas) | late plateau | 1.4438 ± 0.0129 (z −0.82) | 1.4442 ± 0.0147 (σ ×1.13; t −0.69; −0.17 incl. ρ band) vs PK 1.4543 | unchanged |
| V3 slab −0.637β | late plateau | 0.6035 ± 0.0048 (z +1.58) | 0.6005 ± 0.0060 (σ ×1.23; t +0.78) vs 0.5959 | slightly weaker deviation |
| V3 "3–11 ms points 2–4σ above PK" (IMPLEMENTATION_NOTES) | run of consecutive steps | read as several 2–4σ points | mean offset over all steps +0.99 ± 0.90 %, t = +1.10 (p = 0.31) | **weaker**: one correlated fluctuation, not several independent 2–4σ points |
| V4 CE pin −50 ppm (ρ_dyn analysis, 10 replicas) | late plateau | 2.5072 ± 0.0270 (z +1.45) | 2.5044 ± 0.0553 (σ ×2.05; t +0.66; +0.11 incl. ρ band) vs 2.4681 | weaker |
| V4 +50 ppm | late plateau | 0.5965 ± 0.0034 (z −1.61) | 0.5973 ± 0.0054 (σ ×1.58; t −0.86) vs 0.6020 | weaker |
| V4 "+50 ppm 3–5 ms points 1.5–2σ above PK" | run of steps | — | mean offset +1.43 ± 0.87 %, t = +1.65 (p = 0.13) | not significant |
| precise-k pin −50 ppm (10 replicas) | plateau | **2.614 ± 0.052** (z −0.52) | 2.648 ± 0.115 (σ ×2.21; t +0.06) vs 2.641 | unchanged |
| precise-k pin +50 ppm | plateau | **0.596 ± 0.004** (z −3.27 vs PK 0.6077) | 0.5975 ± 0.0052 (σ ×1.49; t −1.95, p = 0.08; −1.87 incl. ρ band) | **the largest earlier discrepancy drops below 2σ** |
| precise-k pin −50 ppm "mean z −0.81" | over 20 steps | −0.81 | mean offset −1.69 ± 2.37 %, t −0.71 (p = 0.49) | not significant |
| B (this report) null / plus / minus, 6 replicas | plateau | σ 0.025 / 0.066 / 0.024 | σ 0.030 / 0.118 / 0.037 | **minus vs fresh β: −4.0σ → −2.45σ incl. ρ (t −2.64, 5 dof, p = 0.046)** |
| Rossi-α, 5 assemblies, 24 replicas | α_dyn | per-replica fits of ln n on 2–8 τ | recomputed from dynamic.h5: identical | method already replica level; unchanged |
| Stationarity, 7 cases × (neutron, precursor) + 2 k0-estimate cases, 8 replicas | slopes | per-replica LS slopes | recomputed: identical | already replica level; unchanged. Read z as t with 7 dof (largest regular \|z\| = 2.20 → p = 0.06); the k0-estimate precursor slope −6.41 is the intended demonstration of a k0 error |
| V2 AZURV1 | rms z over x bins | 1.44 / 0.99 / 1.15 | **cannot be recomputed**: tallies (statepoint sum/sum² per bin) keep no per-replica record of φ(x,t); the correlation between x bins is unknown | not checked |

Statements in the older reports that need this correction (those files
were not edited): IMPLEMENTATION_NOTES.md §5 remarks on V3 (3–11 ms,
2–4σ) and V4 (3–5 ms, 1.5–2σ); `benchmarks_validation/precise_k/
PRECISE_K.md`, pin-cell plateaus 2.614 ± 0.052 and 0.596 ± 0.004 and the
quoted maximum 2.3σ; any figure quoting a weighted plateau σ.

---------------------------------------------------------------------------

## Summary

| task | result |
|---|---|
| A | Defect reproduced (segfault, also upstream with a plain time cutoff), fixed in CE and MG (`3c155cccf`), 4 new tests; eigenvalue results bitwise unchanged (1 thread). |
| B | 35 MWd/kgHM depletion (full ENDF/B-VIII.0 chain, hybrid flux mode); β_eff 0.00457 ± 0.00006 burned vs 0.00687 ± 0.00005 fresh (−33.5 %, below my prior estimate); transients favour burned over fresh kinetics at ~2.5 σ; missing-nuclide IC fails cleanly. |
| C | State and history hand-over from a transient into depletion work exactly (energy 1.5e-8, continuity exact); a 1 s transient changes long-lived inventories by ~1e-8, Xe-135 by −3.6e-5, short-lived precursor-type FPs by +44 % for ~1 min. The 1 s transient itself is a hand-over test only. |
| D | Two-process coupling works with the finite-volume thermal program and with COMSOL 6.2: null flat, feedback transient agrees with PK + thermal, feedback-off bitwise equal to uncoupled; COMSOL ~1.7 s per exchange. The 8-replica COMSOL null was marginal (t −2.80) → settled by G. |
| E | Pre-registered: all 7 tests pass (null, ±0.64 β, Δt/2, N/4) at 0.5 % per step with 64–256 replicas. The recurring 1–2.5 σ runs were statistics read with naive errors. |
| F | Pre-registered 64-replica rerun of the feedback case: window and whole-transient tests pass; the post-hoc −4.4 % of D is not reproduced (−1.7 ± 1.0 %). |
| G | COMSOL-coupled null with 64 new replicas passes (+0.74 ± 0.39 %, Hotelling p 0.95): the marginal 8-replica result was a fluctuation. COMSOL server closed. |
| corrections | Multi-step significances treated correlated steps as independent; replica-level recomputation weakens every earlier prompt-jump deviation to \|t\| < 2 (none strengthens). |
| merge | Upstream develop `687f630f8`: one trivial conflict; merged tree passes the 9 dynamic-related tests. |

Scripts and results: `prerelease/`; large outputs (statepoints, banks) are not included.

---------------------------------------------------------------------------

## Addendum (07:20 UTC): provenance and D at replica level

**Commit hashes.** `e6252ef04` (21:15:37) was amended 7 s later into
`3c155cccf` to change only the attribution trailer; the trees are identical
(`550909adf…`). Final branch, oldest first: `3f2a72b34` core · `4e0e26292`
hooks · `69066dc14` Python API · `7ee136d13` tests · `3c155cccf` Task A fix
· `2023e7a94` docstring. The 6-commit patch (not included) applied with `git am` to
a clean `18473d279` reproduces the branch tree `b1463a0d…` exactly.

**D (FD stand-in) at replica level** (8 replicas; per-replica mean relative
offset over the 28 steps, t with 7 dof):

| case | offset vs reference | n(48.8 ms) | T̄_f(50 ms) |
|---|---|---|---|
| null vs 1 | +1.28 ± 1.12 % (t +1.14) | 1.012 ± 0.026 | 956.58 ± 0.32 K |
| feedback vs PK + thermal | −0.37 ± 1.07 % (t −0.35; −0.10 incl. ρ/α_D band) | 2.598 ± 0.089 vs 2.554 | 1002.66 ± 1.38 K vs 1002.10 K |
| feedback off vs PK | +1.01 ± 1.88 % (t +0.54) | 3.755 ± 0.147 vs 3.796 | (not applied) |

*Post-hoc observation, not a test:* in the feedback run the 3–19 ms window,
chosen after seeing the data, gives −4.4 ± 1.5 % (nominal t −3.0); the
same window in the no-feedback run gives +1.4 ± 3.1 %. Because the window
was selected from the data this has no valid significance; a pre-registered
rerun with ~64 replicas (as in E) would settle it. The fb and no-fb runs
use the same seeds; they are identical at step 0 in every exact column and
first diverge at step 1, when feedback first changes the fuel temperature
(956.016 → 956.018 K); replica correlation 1.00 / 0.98 / 0.65 / ~0 at
steps 0 / 1 / 2 / 3 — ordinary decorrelation after a real cross-section
change. *Correction:* an earlier version of this addendum claimed that
`set_temperature` with an unchanged value perturbs the random sequence. A
direct test (`feedback/taskF/settemp_check/`) disproves it: XML and
`set_temperature` both store sqrtkT = √(k_B T); re-setting the same value
before every step leaves the stored temperature and all transient results
bitwise unchanged. The earlier claim came from comparing an OpenMP-reduced
column (`neutron_density`, ~1e-16 differences) instead of exact columns. The single-step peak quoted earlier (3.15) is one step; a
mean of per-replica maxima is biased upward and is not used.


---------------------------------------------------------------------------

## H. C5G7-TD benchmark (22–25 Dec 2026)

The specification numbers and digitised curves are not included here; see `prerelease/c5g7_td/README.md`. Acceptance: `ACCEPTANCE_H.md` (stamped 22 Dec 17:49:56Z) and
`ACCEPTANCE_H_TD4.md` (windows of TD4-1, stamped 23 Dec 17:27:04Z, before any TD4-1 job existed).
200 neutrons, 2000 precursors, 25 ms steps, 240 independent replicas per case (2D null: 120), one thread each;
the second 3D runs used 2000 neutrons.
Reference curves: nTRACER (Ryu et al., M&C 2017), read off figures; one participant's result, **not** the official
solution (NEA package USCD1246, not obtained).

**Result: null and the four 2D cases pass. The 3D case TD4-1 FAILED in 2 of 4 windows in its first run; the cause was
found (k0) and a separate second run with a stricter, pre-stamped test passed in all windows. Both are kept.**

| case | OpenMC / nTRACER per window | verdict |
|---|---|---|
| null 2D, 0–3 s | mean 0.9927 ± 0.0045 (replicas) ± 0.0055 (k0) / 1 | pass |
| TD0-1 | .1264±.0003/.1277, .1736±.0006/.1736, .716±.005/.719 | pass |
| TD1-1 | .693±.004/.700, .652±.004/.655, .913±.006/.904 | pass |
| TD2-1 | .2067±.0008/.2071, .1707±.0006/.1721, .741±.005/.752 | pass |
| TD3-4 | .1949±.0008/.1944, .1598±.0006/.1594, .760±.006/.754 | pass |
| TD4-1 (3D), first run | .764±.005/.757, .388±.002/.384, **.605±.004/.589, .787±.005/.763** | **2 pass, 2 fail** |

TD4-1: the last two windows are +2.8 % and +3.2 % (limits 2.5 % and 2.4 %). Point kinetics from static
OpenMC states passes its 10 % limit in every case (2D within 1.6 %; TD4-1: −2.2, −3.3, −2.2, +2.5 %).
No failed jobs. McCARD line readings lie up to 0.010 below OpenMC on the rising ramp of TD3-4;
unresolved, not a criterion.

### Why the first TD4-1 run failed
Predictions were written and stamped before each step (`PREDICTIONS_TD4.md`, `PREDICTION_K0B.md`, `../PREDICTIONS_CONFIRM.md`).

1. *3D null, added after the failure* (there was none in the plan: a gap). 240 replicas, nothing moves: 1.014, 1.012, 1.018,
   1.025, 1.028 per second. The late windows are 4–5 statistical errors from 1, but 2.0–2.2 with the k0 error included.
2. *Mistake in my analysis:* `analyze_td4.py` left out the k0 error where the rods are out (0.09 % instead of 0.89 % in the
   last window). The last window was 2.7 combined errors off, not about 5.
3. *k0.* Five independent 3D runs: 1.165229(38), 1.165383(28), 1.165258(63), 1.165516(65), 1.165405(67). chi2 = 20.7 for
   4 degrees of freedom (chance 0.04 %): the stated errors are about 2.3 times too small. All five had settled and batch
   correlation gives only about 10 %; **the reason is not known**. Combined, with the error from the scatter:
   **1.165349 ± 0.000044**. The value used first was 10 pcm lower, which makes the power drift up.
4. *Not the cause:* rod depth, speed, heights and timing match the specification. Point kinetics with the rod worth
   at four depths instead of two gives 1.005, 0.951, 1.004, 1.029 (OpenMC / PK). The step length was not tested.

### Second run (`ACCEPTANCE_RERUN.md`, stamped 24 Dec 16:08:11Z, before the last three k0 values existed)
Combined k0, new starting state with 300 settling batches (before: 60), new seeds, 2 × 240 replicas, no failed job.
**Mistake:** these runs used 2000 neutrons per step, the first ones 200. The stamped test says N = 2000, so run and test
agree, but its sentence "Nothing else changes" is wrong. The stamped file was left as it is.
The limit is 2 % + 0.003 only; the first test also allowed 3 errors, which this one does not.

| window | nothing moving (first run) | | window | TD4-1 / nTRACER − 1 (first run) | limit | errors |
|---|---|---|---|---|---|---|
| 0–1 s | 0.999 (1.014) | | 0.2–1.0 s | −0.7 % (+1.0 %) | 2.4 % | 0.8 |
| 1–2 s | 0.994 (1.012) | | 1.0–1.9 s | −0.2 % (+1.2 %) | 2.8 % | 0.3 |
| 2–3 s | 0.988 (1.018) | | 3.1–3.9 s | −0.2 % (**+2.8 %**) | 2.5 % | 0.3 |
| 3–4 s | 0.999 (1.025) | | 4.1–4.9 s | −0.4 % (**+3.2 %**) | 2.4 % | 0.4 |
| 4–5 s | 0.996 (1.028) | | | | | |

All pass (null within 1.0 combined error everywhere). OpenMC / point kinetics: 1.000, 0.951, 1.001, 1.001.
Three inputs changed together (k0, starting state, number of neutrons), so the rerun alone does not separate them. A check
made afterwards does point to k0: the *first* runs, corrected with point kinetics only for the 10.4 pcm change of k0, give
−0.7, 0.0, +0.7, +0.3 % against nTRACER and 0.992, 0.986, 0.987, 0.991, 0.991 for the null (`pk5.py`).
The k0 error alone is 0.8–1.3 % in the null, so the test cannot show agreement better than about 1–2 %.
**Advice for users:** for long transients near critical, take k0 from several independent seeds, not from one long run.

*Lost particles* at lattice boundaries: 2D null 5, TD1-1 4, TD4-1 2, 3D null 2, second runs 5 and 4, others 0; about
2–5 in 10^8 histories, an estimated effect of about 1e-5 on the power.
*Other k0 values:* the 2D k0 has one seed only. Even with 2.3 times its error the 2D null passes, and
the 2D curve comparisons (at most 1.5 %) pass on the 2 % allowance alone.

Limits: IFP tallies give NaN without a warning in multigroup mode, so beta_eff comes from
prompt-only k and the generation time from a 1/v absorber. The optional four-phase case with the
Zenodo data was left out for lack of time.

## I. Fuel-temperature feedback on a full core (BEAVRS + COMSOL 6.2)

193 assemblies, continuous energy, 1544 regions (assembly × 8 layers), 407 616 pin segments; two
bank-D rods on one side withdrawn at t = 0, 0–0.3 s, 32 steps. Rod worth 590 ± 8 pcm = 0.84 β
(planned 0.5–0.8 β). Acceptance: `full_core_feedback/ACCEPTANCE_I.md` (stamped 22 Dec 17:49:56Z).

| # | criterion | result | verdict |
|---|---|---|---|
| 1 | region powers = driver total | 8.8e-13 | pass |
| 2 | null = 1 within 3 SE | 0.980±.014, 1.014±.009, 0.997±.011 | pass |
| 3 | no feedback vs PK (0.1–0.2, 0.2–0.3 s) | 6.6±.4 / 8.2±.7; 9.9±.9 / 10.3±1.1 | pass as judged; **would fail** with settled values (section J) |
| 4 | regional feedback vs PK + pins | 3.11±.11 / 2.78±.07; 2.50±.07 / 2.27±.06 (2.5 and 2.6 σ) | pass, narrow |
| 5 | reactivity with final temperatures: static vs point model | +362 vs +301 pcm (4.2 σ) | **FAIL** |
| 6 | heat balance within 1 % | FD replay exact; COMSOL fuel heat = 0.9985 × FD | pass, indirect |
| 7 | regional / core-average temperature (reported only) | 0.83 ± 0.05 at 0.2–0.3 s | – |

Replicas: null 10, regional 18, no feedback 10, core-average 8.

### Why criterion 5 failed (found afterwards; the verdict stays FAIL)
Two static runs, the rods-out reference and the +100 K run that sets the feedback strength, were started from the rods-in
source with only 40 settling batches. Both were low in their first quarter (−62 and −116 pcm, 3.3 and 3.8 errors). The dynamic
runs start from another calculation and are not affected. Repeats from a settled source landed where predicted
(0.98770(9) and 0.98551(9)). Feedback at the final temperatures, power² weighting as planned:

| strength from | point model | static run |
|---|---|---|
| unsettled runs (as judged) | 289 pcm | 228 ± 8 pcm |
| settled +100 K run | 280 pcm | 248 ± 11 pcm (1.7 errors) |
| +200 K run | 254 pcm | 248 ± 11 pcm (0.4 errors) |

Weighting with power instead of power² does worse with settled references (1.8–3.9 errors); an earlier note that it explains
the gap was wrong. The two feedback strengths differ by about 1.5 errors, and these k errors may be too small as in section H.
The point-kinetics values in the table above use the unsettled inputs and were not recomputed. **Still unexplained:** in
0–0.1 s OpenMC (3.41 ± 0.13) is about 14 % below point kinetics scaled to the old static feedback (3.94); that window had no
criterion. (Explained in section J: a spatial effect; 18 % with settled values.) Item 6: the balance was not extracted from COMSOL itself.

Noise: regional share ~22 % per step and replica (200 strongest regions); core-average temperature
rise 76 ± 2 K at 0.3 s with 9 K spread between replicas; 50 hottest regions 207 K, spread 25 K.
**Added 29 Dec:** row 3 passed only with the unsettled rod worth; with settled values it would fail, see section J.
Not verified: transient power shape, coolant feedback, conduction between pins.
Forecast that was wrong: regional against core-average temperature was expected to differ by ~2.5 %; it is 17 ± 5 %.
One stray call without arguments failed in `queue_i.sh` (a shell function named `tr` shadowed the
Unix command in the clean-up line); no case was affected.

## Summary of H and I (added 25 Dec 2026)

| task | result |
|---|---|
| H | C5G7-TD: 2D null and four 2D cases pass. 3D TD4-1 failed 2 of 4 windows in its first run because k0 was 10 pcm low; second run under a stricter pre-stamped test passes all windows, as does the 3D null. |
| I | BEAVRS with COMSOL: null, regional feedback (narrowly) and heat balance (indirect) pass; no-feedback passed as judged but would fail with settled values (section J). The reactivity balance failed as judged, because two static reference runs had not settled; repeats agree within 1.7 errors. The early 14 % gap was unexplained at this point; see section J. |

Nothing was changed in the OpenMC source for H and I, and nothing had been published at that time.

## Time log (H and I)
From `timeline.json` and the queue logs, UTC:

| stage | start | end |
|---|---|---|
| TD4-1, first run | 23 Dec 18:07:48 | 23 Dec 22:30:25 |
| 3D null, first run | 24 Dec 05:41:15 | 24 Dec 11:47:08 |
| k0 repeat, two rod depths | 24 Dec 11:47:13 | 24 Dec 14:37:43 |
| three full-core static runs | 24 Dec 14:37:43 | 24 Dec 16:02:52 |
| two full-core repeats | 24 Dec 16:05:39 | 24 Dec 16:47:39 |
| three more k0 runs | 24 Dec 16:47:39 | 24 Dec 17:52:06 |
| new starting state | 24 Dec 17:56:43 | 24 Dec 18:10:21 |
| 3D null, second run | 24 Dec 18:10:22 | 25 Dec 04:27:44 |
| TD4-1, second run | 25 Dec 04:27:45 | 25 Dec 11:40:51 |

A trial of the launcher on 24 Dec 17:57 briefly corrupted `c5g7_td/timeline.json`; it was repaired, only the trial's own
entries were lost.

## J. The early gap in the full-core case (28–29 Dec 2026)

**Question:** why does OpenMC lie about 14 % below point kinetics in 0–0.1 s of test I?

**Answer:** it is a real spatial effect of withdrawing two rods on one side, not a fault found in OpenMC. The precursors
present at the start sit where the rods-in core put them. The core without the rods values those places less: its
starting precursors are worth about 0.75 of what point kinetics assumes. Close to prompt critical (0.86 β) this lowers the
whole prompt jump. A model built only from static runs gives the same power loss. It does **not** fully give the power tilt;
that difference is unexplained. The matrix model was run without feedback only, so extending the cause to the feedback cases
is an inference. All times UTC.

Folder: `full_core_early_gap/`. Predictions `PREDICTIONS_J.md`, stamped 28 Dec 11:45:05Z before the production runs, with
amendments at 11:47:37Z and 21:24:18Z (after the first results, before the runs they describe).
Errors: scatter between replicas; k from 4 seeds per state. "Gap" = OpenMC / point kinetics − 1, feedback off.

### Size of the gap with settled reference values
k = 0.98172(4) rods in and 0.98768(6) rods out. The transients and the reference both divide by the older k0 = 0.98168.

| case | 0–5 ms | 0–20 ms (A) | 20–50 ms | 50–100 ms | 0–100 ms (B) |
|---|---|---|---|---|---|
| uniform step, 48 replicas | +2.7±2.0 % | −3.7±3.1 % | −3.0±5.9 % | +1.4±6.3 % | −0.3±5.2 % |
| rods, 48 replicas | −14.8±1.5 % | −20.3±2.9 % | −22.3±4.8 % | −26.6±5.3 % | −24.9±4.5 % |
| rods, finest matrix model | −11.8 % | −18.6 % | −22.1 % | −23.1 % | −22.4 % |

The uniform step has nearly the same reactivity (590 pcm) but cannot change the power shape. The regional-feedback runs of
test I are 18 ± 3 % low in 0–0.1 s with settled values (k error not included), not 14 %.

### Tests against the predictions

| # | hypothesis | result |
|---|---|---|
| 1 | spatial effect | (a) uniform gap zero: −1.2 and −0.1 errors, **pass**. (b) rods differ from uniform by > 3 errors: −3.9 (A), −3.6 (B), **pass** |
| 2 | static matrix model gives the rod case | (c) assembly-size regions: −2.3 (A), −1.9 (B) errors, **pass**, but 0–5 ms power (−3.6) and tilt disagreed. 5×5 regions per assembly: power 0–5 ms −2.0, A −0.6, B −0.6 errors, **pass**; tilt 0–5 ms −3.2 errors, limit 2.5, **FAIL** |
| 3 | 4× neutrons and precursors per step (12 replicas) | 0–5 ms +2.4±2.2 %, A +0.6±4.2 %, B −1.6±5.6 %: no effect seen; the predicted < 3 % cannot be confirmed in A and B |
| 4 | half time step (24 replicas) | 0–5 ms +4.7±3.7 %, A +6.5±5.9 %, B +6.2±7.2 %: no effect seen; the predicted < 2 % cannot be confirmed |
| 5 | reference parameters | +10 pcm moves point kinetics by 2.4 % (A) and 7.8 % (B); +2 % in Λ by about −1 %, +2 % in β by −0.3 to −9 % depending on the window (more than the < 2 % predicted). The k error is included above |
| 6 | starting file tilted away from the rods | about −1 % in the matrix model (predicted −1.6 %) |

Closing the gap would need +25 % (A) or +33 % (B). Neither 3 nor 4 can supply that.

### What is not explained: the tilt
Share of the power in the core half with the rods (rods in 0.467, rods out 0.708 when settled):

| | 0–5 ms | A | 20–50 ms | 50–100 ms | B |
|---|---|---|---|---|---|
| OpenMC, 48 replicas | 0.550±.004 | 0.621±.005 | 0.665±.004 | 0.673±.003 | 0.666±.003 |
| 5×5 matrix model | 0.563 | 0.636 | 0.675 | 0.685 | 0.678 |

Averaging all 84 rod replicas (not planned in advance) leaves 0.005–0.009, or 2.2–5.0 errors. My first estimate averaged
the shares of the replicas; the ratio of mean powers, used here, is what the model predicts. It leaves the first window at −3.0
errors: still a fail. Possible reasons, none tested: remaining region size, delayed neutrons spreading like prompt ones,
exponential lifetimes. An error of this size in OpenMC is not excluded.

### Consequence for test I
Criterion 3 (no feedback against point kinetics) passed with the unsettled rod worth of 590 pcm. With settled values it would
**fail** in 0.1–0.2 s:

| window | OpenMC (10 replicas) | PK as judged | PK settled (608 pcm) | matrix model, 3×3 |
|---|---|---|---|---|
| 0.1–0.2 s | 6.6±0.4 | 8.2±0.5 | 10.0±0.9 (−34 %, 3.6 errors) | 7.7±0.7 (1.5 errors) |
| 0.2–0.3 s | 9.9±0.9 | 10.3±0.8 | 13.3±1.5 (−26 %, 1.9 errors) | 10.2±1.2 (0.2 errors) |

So that pass came partly from two errors that cancelled: a rod worth that was too low and a reference without spatial effects.
Point kinetics is not a valid reference for this case; the matrix model is the better one, and OpenMC agrees with it.
This comparison was made after all results were known. The regional-feedback row is not affected in this way: with settled
values it differs by +1 % in both windows (spread ±4 % and ±3 %, k error not included).

### The matrix model and its limits
Static tallies of where neutrons born in region j cause fission in region i, turned into time-dependent equations (`fmk.py`).
Regions have flat importance inside, neutron lifetimes are exponential, delayed neutrons spread like prompt ones, group
fractions are the same everywhere, and lifetimes and delayed emission are scaled to the IFP values. With the spatial effect
switched off it returns point kinetics within 1 %. Finer regions lower the power steadily: B = 5.07, 4.78, 4.71, 4.67 for
1, 2×2, 3×3 and 5×5 regions per assembly (OpenMC 4.52 ± 0.19).

### Errors made on the way
* The first matrix lifetimes measured time to removal (26 µs), not to the next fission (29.5 µs). Corrected in amendment 1,
  before any production result was analysed.
* Condition (c) was first printed as FAIL because `fmk.py` shared a cache between seeds and gave model errors of zero. Found
  and fixed after seeing the failure; central values did not change.

No OpenMC source was changed and nothing had been published at that time.

### Time log (J)
From `timeline.jsonl` and the queue logs:

| stage | start | end | duration |
|---|---|---|---|
| uniform step, 48 replicas | 28 Dec 11:45:05 | 14:51:25 | 3:06:20 |
| eight static matrix runs | 28 Dec 14:51:25 | 18:24:52 | 3:33:27 |
| rods, 48 replicas | 28 Dec 18:24:52 | 21:18:51 | 2:53:59 |
| two fine matrix runs | 28 Dec 21:24:19 | 22:14:10 | 0:49:51 |
| 4× population, 12 replicas | 28 Dec 22:14:10 | 29 Dec 01:04:23 | 2:50:13 |
| half time step, 24 replicas | 29 Dec 01:04:23 | 02:38:44 | 1:34:21 |
