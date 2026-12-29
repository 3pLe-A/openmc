# Dynamic (direct time-dependent) Monte Carlo in OpenMC — prototype notes

> Written on 13 December 2026 for the first four commits. The code is an unreviewed research prototype. Later fixes, tests and corrected error estimates are in `PRERELEASE_TESTS.md`.

Branch `dynamic-mc` on the workstation (`$OPENMC_SRC`), 4 commits on top of
OpenMC develop `18473d279cd4a4547875e22e801ac75201100911` (2026-12-11).
Head: `7ee136d134b37eedc8222b8f4520b2b80c0a0eb4`. Patch: `dynamic-mc.patch`
(`git am dynamic-mc.patch` on that develop commit). Built in conda env
`openmc-td` (a clone of `openmc-env`, OpenMC 0.16.0, GCC 15.3, MPICH 5.0.2,
parallel HDF5 1.14.6, DAGMC 3.2.4); `openmc-env` was not modified.

## 1. Why this approach

Alternatives to time-dependent Monte Carlo that were considered (issue
[openmc-dev/openmc#2897](https://github.com/openmc-dev/openmc/issues/2897)
and the literature):

| Method | Codes | Comment |
|---|---|---|
| Direct dynamic MC with precursors (Sjenitzer & Hoogenboom 2013) | TRIPOLI-4, Serpent 2, MCNP-DMC branch, MC/DC | No shape-function assumption; expensive but exact in the limit. **Implemented here.** |
| Quasi-static / improved quasi-static (MC shape + PK amplitude) | Serpent+solver, RMC | Cheaper; relies on factorization assumption — explicitly rejected in #2897. |
| Predictor–corrector / transient fission matrix | Serpent, research | Needs precomputed response matrices. |
| Analog time-dependent MC with delayed emission times | OpenMC (PR #2898/#2992, merged) | Correct but impractical for reactor transients: precursors decay on 0.01–50 s scales, so almost no delayed neutrons are seen. |
| Moving surfaces (PR #3491, open) | — | Complementary (control rod motion); not merged, not used here. |

The prototype builds directly on what OpenMC already has: delayed-neutron
emission times (#2898), the time cutoff, uniform combing in
`synchronize_bank` (#2992), `TimeFilter` tallies, and `openmc.lib` for
changing the model between steps.

## 2. Usage

```python
# 1) Initial condition from a critical(ish) eigenvalue run
settings.run_mode = 'eigenvalue'           # needs >= 1 inactive batch
settings.dynamic = {'particles': 200_000,  # neutrons written
                    'precursors': 200_000} # precursor sites written
# -> initial_condition.h5

# 2) Transient (each batch = one independent replica)
settings.run_mode = 'fixed source'
settings.batches = 10                      # replicas
settings.dynamic = {'times': [0, 1e-3, ...],          # census times t_0..t_N
                    'particles': 20_000,              # neutrons per census
                    'precursors': 20_000,             # precursor sites
                    'initial_condition': 'initial_condition.h5',
                    # 'keff': ...  default: keff stored in the IC file
                   }
openmc.lib.init()
res = openmc.lib.run_dynamic(before_step=lambda n, t0, t1: ...)  # change model
openmc.lib.finalize()          # dynamic.h5 + statepoint with tallies
```

* Plain `openmc` also works (no model changes between steps).
* Without `initial_condition`, a transient starts from `particles` neutrons
  sampled from `settings.source` at t_0 and no precursors (pulse problems).
* Tallies with `TimeFilter` work as usual; they are normalized **per unit
  initial neutron weight W0** of the replica (not per source particle).
* `dynamic.h5` / `openmc.lib.dynamic_results()` give per step and replica:
  `t_start t_end n_source source_weight delayed_weight neutron_weight
  precursor_weight fission_rate nu_fission_rate neutron_density n_census
  n_precursors wall_time delayed_source_rate precursor_weight_1..8`
  (all weights/rates divided by W0; `neutron_weight` is n(t_end)/n(0),
  `neutron_density` is the step average of n/n(0), `fission_rate` is the step
  average track-length fission rate per initial neutron).

## 3. Algorithm and equations

### 3.1 Initial condition (eigenvalue mode)

In a k-eigenvalue calculation each batch starts `N_b` fission-source neutrons.
Interpret one batch as the births during a unit time interval (τ = 1 s) of a
stationary system whose fission yields are divided by k. Then, per batch:

* neutron population: n = Σ_tracks w·Δt (time each history spends in flight,
  i.e. ∫∫ φ/v). Neutrons are sampled **along tracks** with expected number
  m = c_n·w·Δt per segment (stochastic rounding), uniformly in position on the
  segment, with the segment's energy and direction — this samples φ/v exactly.
* precursor production rate in delayed group g, collision estimator with the
  analog nuclide sampling of OpenMC (nuclide picked with prob. Σ_t,nuc/Σ_t):

  P_g = w/k · (νσ_f/σ_t)_nuc · ν_d,g(E)/ν_t(E)    (CE, ν_d,g = yield of group g of the sampled fission reaction)

  P_g = w/k · νΣ_f,d,g/Σ_t                           (MG, delayed-nu-fission)

  At equilibrium C_g = P_g/λ_g. At each fissionable collision n ~ c_p·ΣP_g
  sites are banked, group sampled ∝ P_g, each with weight 1/λ_g. Hence every
  precursor site emits the same expected weight per unit time (w·λ = const),
  which minimizes the variance of the delayed source.
* c_n, c_p are chosen from the last inactive batch so that ≈ `particles` /
  `precursors` sites are written over the active batches; when the file is
  written the weights are divided by c·n_active:
  w_n = 1/(c_n n_active), w_C = 1/(c_p n_active λ_g).
* The sampler uses its own counter-based RNG (SplitMix64 keyed by particle id
  and event number) so the eigenvalue calculation (k, tallies, fission bank)
  is bit-identical with and without IC writing.
* The file stores nuclide names (CE) / material IDs (MG) and MT numbers, so it
  can be read by a model with different nuclide ordering. `keff` stored is the
  combined estimator.

On reading, both banks are combed to the requested sizes and multiplied by the
same factor s = N/Σw_n (so every initial neutron has weight 1 and W0 = N).
Uniform scaling preserves the n/C ratio.

**Check:** infinite 1-group medium, C/n = β/(λΛ) = 84.78 (exact) vs 85.04
(MC). The 0.3% difference is consistent with the 1/k̂ (k̂ ≈ 0.999 per
generation) normalization and statistics. Unit test asserts 3%.

### 3.2 One time step [t_n, t_{n+1}] (fixed-source mode)

1. **Forced decay.** Precursor j (weight w_j at t_n, decay constant λ_j)
   emits exactly one neutron in the step. The emission time is sampled from
   the truncated exponential on [t_n, t_{n+1}]:

   τ = −ln(1 − ξ(1 − e^{−λΔt}))/λ, weight w_e = w_j (1 − e^{−λΔt}),

   and the precursor keeps w_j e^{−λΔt}. Unbiasedness: the physical emission
   density is w λ e^{−λτ}; sampling τ from λe^{−λτ}/(1−e^{−λΔt}) with weight
   w(1−e^{−λΔt}) reproduces it, with **zero weight variance** from the time
   sampling (better than Sjenitzer's uniform-time sampling, which is needed
   only for *combined* precursors, see 3.5). Energy: the delayed spectrum of
   the stored group (CE: `rx.products_[g].sample(E_in)` of the stored
   nuclide/MT/incident energy; MG: χ_d,g(g_in → g)); direction isotropic.
2. **Source** = census neutrons from the previous step + forced-decay neutrons,
   load-balanced over MPI ranks (Alltoallv) and transported history-based.
3. **Transport to t_{n+1}.** The existing time-cutoff path is reused:
   `time_cutoff = t_{n+1}`. A neutron reaching it is stored in the census bank
   (position, direction, energy/group, weight) instead of being killed.
   Fission (dynamic mode only) is *weight preserving*: the number of sites is
   sampled from νΣ_f/(kΣ_t) and each site carries the parent's weight
   (expected weight identical to OpenMC's analog fixed-source treatment, but
   the weight scale set by combing is kept, which avoids population explosion
   after combing raises weights). Prompt sites are secondaries as usual.
   A delayed site samples its emission time analogically (existing code, #2898):
   if it is before t_{n+1} the delayed neutron is transported now; otherwise
   the site becomes a **precursor** with the same weight and reference time
   t_{n+1} (memoryless decay: survival to t_{n+1} is already accounted for).
4. **Step integrals** (track length): ∫F dt = Σ w ℓ Σ_f, ∫νF dt, ∫n dt = Σ w Δt;
   thread-private accumulators reduced after transport.
5. **Population control**, separately:
   * neutrons: uniform comb with importance I = w (all copies weight W/N,
     total weight preserved exactly);
   * precursors: uniform comb with importance I_j = w_j(1 − e^{−λ_j Δt_next})
     (expected emission in the next step) and copy weight w_j·(ΣI/M)/I_j.
     Expected weight of every site is preserved; short-lived groups are not
     starved by long-lived ones that hold most of the precursor weight.
   The comb works on the global bank distributed over ranks (Allgather of
   local importance sums gives a rank-consistent partition of [0, ΣI); each
   rank picks its teeth), then the banks are rebalanced. With 3 MPI ranks the
   comb gives exactly the target counts (verified).
6. Census and new precursor banks are sorted by (history index, progeny
   counter) before combing, so results are **bitwise reproducible for any
   number of OpenMP threads** (unit test; only the three track-length
   reductions differ at 1e−14 because of summation order).

Seeds: every (replica, step) gets an independent block of 2^32 particle
seeds; bank operations use separate offsets in the source stream.

### 3.3 Replicas and statistics

A batch is one complete replica of the transient. Census populations are
correlated from step to step within a replica, so batch statistics over
replicas (OpenMC's usual mean/σ of tallies, `DynamicResults.mean_std`) are
the correct uncertainty estimate. Tallies are accumulated once per replica
with `total_weight = W0`.

### 3.4 k normalization (important for comparisons)

The transient divides ν by k0 (default: k of the IC file), so the initial
state is stationary. After a perturbation that would change the eigenvalue
from k0 to k1, the reactivity felt by the transient is

  ρ_dyn = 1 − k0/k1   (≠ static 1/k0 − 1/k1, they differ by a factor k0),

and the generation time of the k0-normalized system is Λ_dyn = k0·Λ_IFP =
(ifp-time-numerator)/(ifp-denominator). For the 1/v-absorber estimate,
Λ_dyn = (k0/k_α − 1)/α. β_eff is unaffected. (The first-pass pin-cell
analysis used the static formula and showed an apparent 25% discrepancy —
exactly k0 = 1.231; corrected in `analyze_all.py`.)

### 3.5 Combined precursors (derived, not implemented)

Sjenitzer stores one combined precursor per site with group amounts
G_i(t_0) at reference time t_0. Its emission density is
w Σ_i λ_i G_i e^{−λ_i(t−t_0)}. With τ sampled uniformly in the step,
the unbiased emitted weight is

  w_e = Δt · Σ_i λ_i G_i e^{−λ_i(τ−t_0)},  and  G_i ← G_i e^{−λ_i Δt}.

This removes the group index from the bank and the per-group importance
problem, at the cost of weight variance from the uniform time sampling. Not
needed for correctness; listed as a next step.

## 4. Files changed (18 files, +2367/−9)

* `include/openmc/dynamic.h`, `src/dynamic.cpp` (new): settings, IC sampler
  and HDF5 I/O, banks, forced decay, combing, MPI rebalance, step driver,
  results output, C API `openmc_dynamic_{begin_replica,step,end_replica,
  state,results,initial}`.
* `src/particle.cpp`: census at the time boundary, step integrals, IC track
  sampling (all behind `settings::dynamic_on`).
* `src/physics.cpp`, `src/physics_mg.cpp`: IC collision sampling,
  weight-preserving fission and precursor banking (dynamic mode only).
* `src/simulation.cpp`: source from bank, seeds, tally normalization, IC
  bookkeeping, replica loop; `src/settings.cpp` (`<dynamic>`),
  `src/finalize.cpp`, `include/openmc/capi.h`, `CMakeLists.txt`.
* `openmc/settings.py` (`Settings.dynamic`), `openmc/lib/dynamic.py`
  (driver, `DynamicResults`, `run_dynamic`).
* Tests: `tests/regression_tests/dynamic_mg/`, `tests/unit_tests/test_dynamic.py`.

Existing run modes are untouched unless `<dynamic>` is present (all new code
paths are guarded; random-number streams of other modes are unchanged).

## 5. Verification (24 threads, Ryzen 9 7900X; plots in `verification/`)

| Case | Reference | Result |
|---|---|---|
| V1 infinite 1-group MG, 1 DG, ρ = +0.3/−0.5/+1.2 β, N=M=1e5, 10 replicas, 0–2 s (48 steps) | exact PK (matrix exponential) — transport *is* PK here | rms z = 0.87 / 1.02 / 0.98; max rel. err 2.1 / 1.6 / 5.7 % (+1.2β grows ×100); precursors within 0.1 % |
| V1 same, 6 DG (Keepin) | exact PK | rms z = 0.89 / 1.37 / 1.12; max rel. err 2.0 / 2.4 / 4.5 % |
| V2 AZURV1, c = 1.1, 1e6 neutrons/census, census every 0.5 s, 10 replicas | Ganapol analytic φ(x,t) | rms z = 1.44 / 0.99 / 1.15 at t = 1/5/10 s; ∫φdx = 1.105/1.647/2.715 vs 1.105/1.649/2.718 |
| V3 2-group reflected slab (80 cm fuel + 2×20 cm refl.), 6 DG, uniform Σ_a,thermal step, ρ = +0.295 / −0.637 β, N=M=2e4, 8 replicas, 0–0.2 s | PK with β (exact, identical spectra), Λ_dyn = 4.50e−5 ± 0.22e−5 s from 1/v-absorber perturbation, ρ from eigenvalue runs | rms z incl. PK-parameter uncertainty 0.98 / 0.71 (MC only: 1.35 / 0.90); late plateau 1.444 vs 1.448 and 0.603 vs 0.598 |
| V4 CE PWR pin cell (ENDF/B-VIII.0), boron 1000 ± 50 ppm, ρ_dyn = +0.610 / −0.655 β_eff, N=M=1e4, 10 replicas, 0–30 ms | PK with IFP β_eff = 0.006888, Λ_dyn = 2.18e−5 s (Λ_IFP = 1.77e−5, k0 = 1.2314), λ_i,eff from decay-rate tallies | rms z (MC only) 0.69 / 1.35; incl. ρ uncertainty 0.21 / 0.67; prompt-jump plateau 2.507 vs 2.468 and 0.596 vs 0.602 |

Remarks (candid):
* V1/V2 have no modelling approximation: agreement is at the statistical
  level, i.e. no detectable bias in census, forced decay, combing or the IC.
* V3/V4 compare to point kinetics, which carries a spatial/spectral shape
  approximation and the statistical uncertainty of ρ (from k's) and Λ. The
  PK band (±1σ in ρ and Λ) is wider than the MC error bars at late times —
  the eigenvalue runs, not the transient, limit the comparison. In V3 (+ case)
  the 3–11 ms points are 2–4σ above PK (MC statistics only); this is where the
  prompt-jump shape is most sensitive to Λ_eff, and it is within the PK band
  except for one point. In V4 (− case) the 3–5 ms points sit 1.5–2σ above PK.
  Neither looks like a bias of the method (V1 shows none), but more replicas
  and tighter k would be needed to rule out a small effect of the
  flux-shape/spectral transient that PK neglects.
* Noise: near-critical dynamic MC is a branching process; each delayed
  neutron starts a prompt chain of ~1/(β−ρ) generations with large size
  variance. With analog collisions ~1e5 neutrons per census were needed for
  ~1–2 % per-step precision in V1. Branchless collisions would help most.

Timings (wall, 24 threads):

| Run | Wall | Throughput |
|---|---|---|
| V1 per case (10 replicas × 48 steps, 2 s transient, Λ = 1 ms) | 185–226 s | ≈4.5e5 source sites/s (≈4e7 collisions/s, estimated) |
| V2 AZURV1 (10 replicas × 21 steps, 1e6 per census) | 156 s total | — |
| V3 per case (8 replicas, 0.2 s, Λ = 45 µs → ~4400 generations) | 334–498 s | 1.8–2.7e4 source sites/s |
| V4 per case (10 replicas, 30 ms, Λ = 22 µs → ~1400 generations, CE) | 530–746 s | 5.4–7.5e3 source sites/s |
| V4 eigenvalue IC + IFP (50k × 150 batches) and 2 × k runs (100k × 230) | ≈ 5 min total | — |
| V3 eigenvalue runs (4 × 50k × 250, MG) | ≈ 1 min total | — |

("source sites/s" counts census + forced-decay neutrons transported per step;
each is followed with all its progeny until the next census.)

Existing tests (pytest -n 12, ENDF/B-VII.1 from openmc.org — not the NNDC
data the references were generated with, and no strict-FP build, so many
reference comparisons fail on *both* builds):

* develop 18473d2: 1622 passed, 225 failed, 85 errors, 67 skipped
* dynamic-mc: 1620 passed, 227 failed, 85 errors, 67 skipped
* Test-by-test diff: 8 tests flipped in both directions (volume_calc,
  cylindrical_mesh offsets, test_lib property_map/slice_data); all 76 tests of
  those files pass when rerun serially → parallel-run flakiness, no
  regression. 4 xdist worker crashes occur in both runs.
* New tests: `dynamic_mg` regression test and 3 unit tests pass
  (`test_settings_roundtrip`, `test_initial_condition_and_stationarity`,
  `test_thread_reproducibility`). MPI smoke test (3 ranks × 2 threads):
  exact global comb targets, populations statistically consistent with serial.

## 6. Limitations

* History-based transport only (event-based and shared secondary bank are
  rejected with an error).
* MG: materials swapped in during a transient must fill some cell at
  initialization (existing OpenMC MG behaviour: macroscopic data are only
  built for used materials) — test models use dummy cells outside the
  geometry.
* Precursors do not move (no fuel motion / MSR drift); a precursor keeps its
  nuclide's delayed data even if the material changes.
* Only neutrons are censused; photons are killed at the time boundary.
* Analog collisions: large variance near critical; no implicit/branchless
  treatment, no importance (adjoint) weighting of the population control.
* Initial-condition file: every rank reads the whole file; IC and output are
  written by the master after a gather (fine to ~1e7 sites).
* Tallies are per unit initial neutron weight; absolute power scaling is left
  to the user (P(t) = P0·F(t)/F(0)).

## 7. Next steps

1. Branchless collisions (Sjenitzer) or implicit fission + weight windows in
   time, to cut variance by 1–2 orders of magnitude.
2. Combined precursors (§3.5) to shrink the precursor bank.
3. Precursor drift with moving cells (`Cell.drift`, follow-up of #3491) and
   MSR flow; moving surfaces for continuous rod motion (#3491).
4. Adjoint-importance-weighted combing (Variansyah).
5. Event-based and shared-secondary-bank support; parallel HDF5 I/O.
6. Thermal-hydraulic feedback driver on top of `run_dynamic` (per-step
   temperature/density updates), and C5G7-TD benchmark.
