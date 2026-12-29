# Dynamic-mode OpenMC: validation against openmc-dev / mit-crpg benchmarks

> Written on 13 December 2026. C5G7-TD was run later, from the public report INL/EXT-16-39723; see `../PRERELEASE_TESTS.md`, section H. Raw ASV files and job queues are not included.

Branch `dynamic-mc` (head `7ee136d13`) vs plain develop at its base
(`18473d279cd4`), run on the workstation (Ryzen 9 7900X, 12 cores / 24 threads,
128 GB). Work directory on the workstation:
`$OPENMC_TD_ROOT/benchmarks_validation/`. Cross sections: ENDF/B-VIII.0 HDF5
(`$OPENMC_DATA/endfb-viii.0-hdf5`) for all continuous-energy runs.

Repositories used (cloned 2026-12-13):
[openmc-dev/validation](https://github.com/openmc-dev/validation)
(`openmc-run-benchmarks`),
[mit-crpg/benchmarks](https://github.com/mit-crpg/benchmarks) (ICSBEP models,
`mg-criticality`), and
[openmc-dev/openmc-performance-bench](https://github.com/openmc-dev/openmc-performance-bench)
(ASV). None of them contains a time-dependent case; steps 3–5 use their
models as the base for time-dependent tests.

> **Update 2026-12-13 — precise k (≈ 2 pcm) passed directly to the dynamic runs:** see
> [precise_k/PRECISE_K.md](precise_k/PRECISE_K.md).
> * Each case: 8 independent seeds × 1.5–1.6e9 histories; σ_k = 1.6–2.6 pcm
>   (fast assemblies) and 2.4 pcm (pin cell). The seed spread is consistent with the
>   batch σ.
> * 24-replica delayed-critical Rossi-α reruns with Settings.dynamic['keff'] = precise k:
>   z vs IFP = +0.95, −0.79, −0.16, +0.34, −1.15; C/E = 1.04, 1.04, 1.05, 1.01, 1.18.
> * CE pin cell: ρ_dyn = ±0.640 ± 0.004 β (before ±0.06 β). The PK comparison is now
>   limited by the IFP β_eff (1.5 %), not by k.

Builds:

| env | source | how |
|---|---|---|
| `openmc-develop` (new) | `git worktree` of `18473d279cd4` at `$OPENMC_DEVELOP` | conda clone of `openmc-td`, same CMake options (Release, MPI, DAGMC, `-O2`), `pip install -e` |
| `openmc-td` | `$OPENMC_SRC`, branch `dynamic-mc` | unchanged from the prototype |

`openmc-env` was not touched. `asv_runner` was added to `openmc-develop` and
`openmc-td` (ASV needs it inside the benchmarked interpreter); ASV itself is in
a separate venv `$ASV_VENV`.

---

## Summary

| Step | Result |
|---|---|
| 1. Eigenvalue non-regression (13 ICSBEP cases) | Final fission source banks **bitwise identical** in all 13 cases; k differs by ≤ 5e-14 at 24 threads (OpenMP reduction order) and is **bitwise identical at 1 thread** (3 cases). No regression. |
| 2. Performance non-regression (ASV, 8 models, 1 and 24 threads, 3 repeats) | 1-thread transport time: ratio of medians dynamic-mc/develop = 0.989–1.013 for all 8 models (NestedSpheres 1.002 ± 0.001, the most stable). 24-thread transport times are 0.04–8 s and scatter by 10–30 % run to run; their ratios (0.82–1.15) are consistent with 1. Peak RSS +0.0…+0.9 % (≈ 0.5 MB). No measurable slowdown. |
| 3. Rossi-α vs measurement (5 fast assemblies) | Dynamic-mode prompt decay (24 replicas) agrees with the IFP one-point prediction for the simulated system within 1.2σ for all five (after the k used to scale ν was re-estimated with 1e8 histories; the first 2–4.7σ differences were entirely the 20–25 pcm statistical error of k0). Delayed-critical C/E: dynamic 1.06, 1.04, 1.06, 1.03, 1.18; IFP 1.06, 1.00, 1.04, 1.02, 1.13 (Godiva, Jezebel, Flattop-25, Flattop-Pu, Flattop-23) — the known ENDF/B overprediction pattern, also seen in arXiv:2606.00907. |
| 4. Analytic stationarity (Sood problems, k = 1 exactly) | 7 runs (1-group slab/sphere, 2-group sphere, 2-group fuel+water slab with up-scatter; Λ = 1e-6…3e-3 s; up to 2·10⁴ generations): neutron and precursor drifts all consistent with zero (|z| ≤ 2.2; precursor drift ≤ 2e-3 over 2 s). Non-equilibrium start converges to the fundamental fission shape (χ²/ndf 1.0–1.7 vs 1.4 expected) except Ua sphere (3.5) — explained by delayed-source memory, not by a bias. Found and quantified: dividing ν by the *estimated* k0 imports its statistical error as a reactivity (−23 pcm → measured precursor drift −2.8e-3/s vs −2.7e-3/s predicted). |
| 5. C5G7-TD | Not run: the kinetic data (8-group β, λ, velocities) and the TD1/TD4 reference results are only in the password-protected NEA participants' area / paywalled papers. |

---

## 1. Eigenvalue non-regression

**Method.** `openmc-run-benchmarks` from openmc-dev/validation, run in
separate copies of mit-crpg/benchmarks for each build (the tool rewrites
`settings.xml` in place), with identical arguments:
`-p 20000 -b 150 -i 50 -m 150 -t 1e-9 --threads 24`
(trigger never extends the run: max batches = batches).
List (`scripts/nonreg_list`): the full `pst-short` list (7 Pu-solution
thermal cases) + heu-met-fast-001/case-1, pu-met-fast-001, heu-met-fast-028,
pu-met-fast-006, u233-met-fast-006 and heu-sol-therm-001/case-1, i.e. 13 cases
covering thermal solutions with S(α,β), bare and reflected fast metals and
U-233. `scripts/compare_nonreg.py` compares the statepoints.

**Results** (`nonreg_eig_summary.json`, `nonreg_eig_1thread_summary.json`):

| Benchmark | k (both builds) | Δk (dyn − dev) at 24 thr | source bank |
|---|---|---|---|
| pu-sol-therm-001/4 | 0.99946 ± 0.00063 | +3.1e-15 | identical |
| pu-sol-therm-004/1 | 0.99889 ± 0.00066 | −4.4e-16 | identical |
| pu-sol-therm-012/10 | 1.00013 ± 0.00071 | −4.8e-14 | identical |
| pu-sol-therm-012/13 | 1.00414 ± 0.00058 | +5.8e-15 | identical |
| pu-sol-therm-018/6 | 1.00326 ± 0.00068 | −3.0e-14 | identical |
| pu-sol-therm-034/3 | 0.99452 ± 0.00062 | −1.1e-16 | identical |
| pu-sol-therm-034/15 | 0.99581 ± 0.00052 | +2.0e-15 | identical |
| heu-met-fast-001/1 (Godiva) | 1.00070 ± 0.00053 | −2.9e-15 | identical |
| pu-met-fast-001 (Jezebel) | 0.99978 ± 0.00041 | −1.3e-14 | identical |
| heu-met-fast-028 (Flattop-25) | 1.00205 ± 0.00051 | +5.4e-14 | identical |
| pu-met-fast-006 (Flattop-Pu) | 0.99943 ± 0.00051 | −1.8e-15 | identical |
| u233-met-fast-006 (Flattop-23) | 0.99927 ± 0.00060 | −2.8e-14 | identical |
| heu-sol-therm-001/1 | 0.99650 ± 0.00076 | +3.5e-14 | identical |

* The final fission source bank (positions, directions, energies, weights)
  is byte-identical in every case, i.e. every history was transported
  identically. The k estimators differ at the 1e-14 level (≤ 1e-10 σ)
  because OpenMP reduces the thread-private tallies in a non-deterministic
  order.
* Rerun of Godiva, Jezebel and heu-sol-therm-001 with **1 thread**:
  k_combined, all k_generation values and the source bank are **bitwise
  identical** between the builds.
* Verdict: with `<dynamic>` absent the branch reproduces develop exactly.

## 2. Performance non-regression (ASV)

**Method.** openmc-performance-bench with `asv run -E existing:<env python>
--set-commit-hash <hash>` (asv 0.6.6 rejects a range spec with an existing
environment, so the hash is given with `--set-commit-hash`; `PATH` must
contain the env's `bin` so that `openmc` is found). Local changes to the
suite (in `perf/`, not committed): `benchmarks/config.py` configurations
reduced to `(1 thread, no MPI)` and `(24 threads, no MPI)` — the upstream
list has 48 threads and 48 MPI ranks, which this 24-thread machine cannot
run meaningfully — and `asv.conf.json` `repo` pointed at the local clone.
Models: InfiniteMediumEigenvalue, NestedSpheres, RectLattices, HexLattices,
ManyCells, MeshTallyRegular, BEAVRS, Jetson2dRandomRay. 3 repeats per build,
order alternated (rep 1: develop first, rep 2: branch first, rep 3: develop
first), nothing else running on the machine.

Transport time (`track_transport_time`; Jetson2dRandomRay reports no
transport time, so wall time is shown). BEAVRS needs natural carbon (`C0`),
which is not in ENDF/B-VIII.0 — it failed identically on both builds with
that library and was rerun with ENDF/B-VII.1 (`run_perf_beavrs.sh`, 3
repeats, after all other jobs).

| Model | threads | develop (s), 3 runs | dynamic-mc (s), 3 runs | ratio of medians | ratio of means ± spread |
|---|---|---|---|---|---|
| BEAVRS (VII.1) | 1 | 0.900, 0.897, 0.888 | 0.898, 0.896, 0.896 | 0.999 | 1.002 ± 0.007 |
| BEAVRS (VII.1) | 24 | 0.103, 0.080, 0.075 | 0.077, 0.084, 0.103 | 1.048 | 1.03 ± 0.24 |
| HexLattices | 1 | 80.7, 77.8, 78.4 | 78.3, 76.8, 78.1 | 0.997 | 0.985 ± 0.022 |
| HexLattices | 24 | 6.28, 7.53, 7.55 | 6.21, 6.17, 7.84 | 0.824 | 0.95 ± 0.17 |
| InfiniteMediumEigenvalue | 1 | 0.437, 0.441, 0.444 | 0.447, 0.440, 0.540 | 1.013 | 1.08 ± 0.13 |
| InfiniteMediumEigenvalue | 24 | 0.057, 0.056, 0.071 | 0.038, 0.063, 0.099 | 1.120 | 1.09 ± 0.52 |
| Jetson2dRandomRay (wall) | 1 | 108, 115, 107 | 107, 107, 121 | 0.998 | 1.02 ± 0.08 |
| Jetson2dRandomRay (wall) | 24 | 11.3, 12.1, 11.0 | 11.2, 11.1, 11.2 | 0.987 | 0.975 ± 0.048 |
| ManyCells | 1 | 12.8, 12.6, 12.8 | 12.6, 12.8, 12.7 | 0.989 | 0.996 ± 0.014 |
| ManyCells | 24 | 0.895, 0.905, 0.924 | 0.912, 0.885, 1.21 | 1.008 | 1.10 ± 0.20 |
| MeshTallyRegular | 1 | 1.16, 1.18, 1.18 | 1.17, 1.17, 1.18 | 0.998 | 1.002 ± 0.010 |
| MeshTallyRegular | 24 | 0.253, 0.198, 0.214 | 0.247, 0.251, 0.189 | 1.154 | 1.03 ± 0.20 |
| NestedSpheres | 1 | 7.11, 7.12, 7.12 | 7.13, 7.13, 7.14 | 1.002 | 1.002 ± 0.001 |
| NestedSpheres | 24 | 0.661, 0.673, 0.722 | 0.619, 0.634, 0.965 | 0.941 | 1.08 ± 0.29 |
| RectLattices | 1 | 68.8, 68.7, 71.0 | 68.6, 68.6, 81.7 | 0.997 | 1.05 ± 0.11 |
| RectLattices | 24 | 5.58, 5.66, 7.20 | 5.58, 5.58, 7.06 | 0.986 | 0.99 ± 0.20 |

"Spread" = ratio × √(s_dev² + s_dyn²) with s the relative run-to-run std.
Single outliers (RectLattices 81.7 s, InfiniteMedium 0.54 s on the branch;
HexLattices 80.7 s on develop) appear on both builds, hence medians are
quoted. Peak RSS ratio: 0.999–1.009 (largest: RectLattices +0.9 %,
BEAVRS +0.6–0.9 %, ≈ 0.5–0.7 MB — the extra code/static data of the
dynamic module). Per-run wall time of the suite: ≈ 11.5 min per build per
repeat.

Why no slowdown is expected: every new branch in the transport loop is
behind `settings::dynamic_on` (a global bool, well predicted); the eigenvalue
and fixed-source paths execute the same instructions as develop otherwise.
The 1-thread results resolve ≈ ±1 % (NestedSpheres ±0.1 %); a regression
smaller than that cannot be excluded with 3 repeats.

## 3. Rossi-α (prompt neutron decay constant) vs measurement

### Method (`scripts/rossi_alpha.py`)

For each ICSBEP model from mit-crpg/benchmarks (geometry/materials unchanged):

1. **Eigenvalue + IFP**: 50 000 × 250 batches (50 inactive), IFP with 10
   generations; scores `ifp-time-numerator`, `ifp-beta-numerator`,
   `ifp-denominator`. β_eff = beta-num/den, ℓ = time-num/den = k0·Λ_IFP.
   The final fission source is written for the pulse.
2. **Dynamic pulse**: N = 30 000 neutrons sampled from that fission source
   at t = 0, no precursors (the Rossi-α / pulsed-neutron situation). Census
   every Δt = 0.1 τ up to 12 τ (τ = ℓ/β_eff, 120 steps), 8 replicas.
   Two variants:
   * `dc`: ν divided by k0 → the model is made exactly **delayed critical**,
     which is the state in which Rossi-α was measured;
   * `asis`: ν not scaled (`keff = 1.0`) → the model as specified (k0 ≠ 1).
3. α_dyn = slope of ln n(t) (`neutron_weight`, n(t_end)/n(0)) fitted per
   replica over 2 τ … 8 τ (higher modes gone; the delayed-neutron background
   is ≲ 1e-5 of n(0), i.e. < 1 % of the signal at 8 τ); mean ± std/√R.

**Delayed-critical correction.** Measured Rossi-α are delayed-critical
values. The computed models have k0 = 0.9991 … 1.0003. Two consistent ways
of correcting are used and both reported:

* IFP: α_dc = −β_eff/ℓ (ℓ = k0 Λ_IFP, the prompt lifetime, which does not
  change when ν is scaled), and for the model as is
  α_asis = (k0(1−β_eff) − 1)/ℓ = (ρ − β_eff)/Λ_IFP with ρ = (k0−1)/k0
  (the formula requested in the task; it reduces to −β_eff/Λ at k0 = 1).
  Note −β_eff/Λ_IFP differs from −β_eff/ℓ by the factor k0 (≤ 0.09 %).
* Dynamic: the `dc` run *is* the delayed-critical system (ν/k0), so no
  formula is needed; the `asis` run checks that the code also responds
  correctly to the model's own reactivity.

**Measured values** (delayed critical, s⁻¹): Godiva −1.110 ± 0.020 ×10⁶,
Jezebel −0.640 ± 0.010 ×10⁶, Flattop-25 −0.382 ± 0.002 ×10⁶, Flattop-Pu
−0.214 ± 0.005 ×10⁶, Flattop-23 −0.267 ± 0.005 ×10⁶, as tabulated (with the
same ICSBEP identifiers) in Table 4 of *Rossi-α benchmark validation of a
static alpha eigenvalue capability in OpenMC*,
[arXiv:2606.00907](https://arxiv.org/html/2606.00907v2), which takes them
from the ICSBEP Handbook (NEA/NSC/DOC(95)03) and CSEWG BNL-19302 (ENDF-202,
1986). The values quoted in the task were confirmed (Godiva −1.11e6,
Jezebel −6.4e5, Flattop-25 −3.82e5, Flattop-Pu −2.14e5, Flattop-23
−2.67e5). Godiva and Flattop-25 also appear in LANL MCNP α-eigenvalue
validation reports (e.g. [LA-UR-10-01700](https://mcnp.lanl.gov/pdf_files/TechReport_2010_LANL_LA-UR-10-01700_Kiedrowski.pdf),
not reachable from here, values via search snippets only) with the same
numbers; Jezebel −640 ± 10 ×10³ s⁻¹ also appears in LANL reports. A later
evaluation of hundreds of Rossi-α / randomly pulsed measurements on these
assemblies ("Prompt neutron decay for delayed critical bare and
natural-uranium-reflected metal spheres of plutonium and HEU",
[Nucl. Technol. 175 (2011)](https://www.tandfonline.com/doi/abs/10.13182/NT11-A12320),
abstract only) gives 3.8458 ± 0.0016 ×10⁵ (Flattop-25) and 2.2139 ± 0.0022 ×10⁵ s⁻¹
(Flattop-Pu), within 1 % and 3.5 % of the handbook values used here.

### Results (`rossi_alpha_summary.json`, `rossi_alpha_decay.png`, `rossi_alpha_CE.png`)

**(a) Dynamic mode vs IFP for the same system.** The `dc` run divides ν by
the k0 of the IFP run (1.25e7 histories, σ ≈ 20–25 pcm). With ℓ of a few ns,
a k error of 20 pcm shifts α by σ_k/ℓ ≈ 0.2–0.7 ×10⁵ s⁻¹ — as large as the
differences first seen (z up to 4.7 for Flattop-Pu with 24 replicas). Each
model was therefore rerun for k alone with 1e8 active histories
(`scripts/precise_k.py`, σ ≈ 7–8 pcm). The IFP prediction for the system
actually simulated is α_pred = ((k/k0)(1 − β_eff) − 1)/ℓ.

| Assembly | k0 (IFP run, 1.25e7 hist.) | k (1e8 hist.) | β_eff (IFP) | ℓ = k0Λ (ns) | α predicted for the ν/k0 run | α_dyn (8 rep.) | α_dyn (24 rep.) | z (24 rep.) |
|---|---|---|---|---|---|---|---|---|
| Godiva (HMF-001/1) | 1.00009 ± 0.00022 | 1.00005 ± 0.00007 | 0.00660 ± 0.00012 | 5.61 | −11.827 ± 0.246 | −11.844 ± 0.186 | −11.848 ± 0.116 | −0.08 |
| Jezebel (PMF-001) | 0.99991 ± 0.00018 | 0.99979 ± 0.00007 | 0.00182 ± 0.00006 | 2.82 | −6.878 ± 0.316 | −7.054 ± 0.235 | −7.128 ± 0.101 | −0.75 |
| Flattop-25 (HMF-028) | 1.00030 ± 0.00024 | 1.00075 ± 0.00008 | 0.00687 ± 0.00013 | 17.23 | −3.725 ± 0.090 | −3.885 ± 0.130 | −3.797 ± 0.076 | −0.61 |
| Flattop-Pu (PMF-006) | 0.99909 ± 0.00025 | 0.99965 ± 0.00008 | 0.00286 ± 0.00008 | 13.08 | −1.760 ± 0.087 | −1.852 ± 0.113 | −1.763 ± 0.067 | −0.03 |
| Flattop-23 (UMF-006) | 0.99986 ± 0.00025 | 0.99995 ± 0.00008 | 0.00378 ± 0.00009 | 12.59 | −2.934 ± 0.094 | −3.245 ± 0.097 | −3.080 ± 0.076 | −1.20 |

α in 10⁵ s⁻¹. Uncertainties of α_pred include β_eff, ℓ and k (1e8); replica
seeds depend only on the replica index, so the 24-replica run contains the 8
replicas of the first run (bitwise identical) plus 16 new ones. **All five agree with the
one-point IFP prediction within 1.2σ** (χ² = 2.4 for 5 dof).

**(b) Delayed critical vs measurement.** The dynamic result is corrected to
k = 1 with the precise k: α_dc = α_dyn − (k/k0 − 1)(1 − β_eff)/ℓ.

| Assembly | α measured | α_IFP = −β_eff/ℓ | α_dyn corrected to k = 1 | correction | C/E IFP | C/E dynamic |
|---|---|---|---|---|---|---|
| Godiva (HMF-001/1) | −11.100 ± 0.200 | −11.772 ± 0.211 | −11.794 ± 0.171 | −0.055 | 1.061 ± 0.027 | 1.062 ± 0.025 |
| Jezebel (PMF-001) | −6.400 ± 0.100 | −6.429 ± 0.204 | −6.679 ± 0.262 | −0.449 | 1.004 ± 0.035 | 1.044 ± 0.044 |
| Flattop-25 (HMF-028) | −3.820 ± 0.020 | −3.984 ± 0.078 | −4.056 ± 0.089 | +0.259 | 1.043 ± 0.021 | 1.062 ± 0.024 |
| Flattop-Pu (PMF-006) | −2.140 ± 0.050 | −2.190 ± 0.061 | −2.193 ± 0.092 | +0.430 | 1.023 ± 0.037 | 1.025 ± 0.049 |
| Flattop-23 (UMF-006) | −2.670 ± 0.050 | −3.003 ± 0.071 | −3.148 ± 0.097 | +0.069 | 1.125 ± 0.034 | 1.179 ± 0.043 |

For comparison, arXiv:2606.00907 (OpenMC, IFP, other library settings)
reports C/E = 1.046, 1.035, 1.054, 1.005, 1.132 for the same five
assemblies — the same pattern (Godiva and Flattop-25 ~5 % high, Flattop-23
~12 % high, Pu systems close to 1).

**(c) Model as specified (`asis`, ν not scaled, 8 replicas)** and an
independent β_eff from prompt-only eigenvalue runs
(`Settings.create_delayed_neutrons = False`, `scripts/prompt_k.py`):

| Assembly | α_IFP,asis (k0) | α_dyn,asis | z | k_p (no delayed) | β_eff = 1 − k_p/k0 | −β/ℓ from k_p |
|---|---|---|---|---|---|---|
| Godiva | −11.620 ± 0.440 | −11.170 ± 0.215 | +0.92 | 0.99384 ± 0.00023 | 0.00625 ± 0.00031 | −11.14 ± 0.56 |
| Jezebel | −6.729 ± 0.668 | −7.569 ± 0.250 | −1.18 | 0.99821 ± 0.00020 | 0.00171 ± 0.00027 | −6.04 ± 0.96 |
| Flattop-25 | −3.813 ± 0.161 | −3.669 ± 0.095 | +0.77 | 0.99405 ± 0.00022 | 0.00624 ± 0.00033 | −3.62 ± 0.19 |
| Flattop-Pu | −2.885 ± 0.201 | −2.350 ± 0.112 | +2.33 | 0.99683 ± 0.00024 | 0.00226 ± 0.00035 | −1.73 ± 0.27 |
| Flattop-23 | −3.114 ± 0.207 | −2.880 ± 0.076 | +1.06 | 0.99640 ± 0.00025 | 0.00346 ± 0.00035 | −2.75 ± 0.28 |

The `asis` z uses the 1.25e7-history k0; with the precise k the Flattop-Pu
prediction becomes (k(1 − β) − 1)/ℓ = −2.45 ×10⁵, z = +0.9. The prompt-k
β_eff (difference of two independent k's) is too noisy (±15 %) to
discriminate; it is consistent with IFP within 1–1.7σ.

**Fit-window sensitivity** (8-replica `dc` runs, α in 10⁵ s⁻¹):

| Assembly | 1–6 τ | 2–8 τ (used) | 3–10 τ | 4–12 τ |
|---|---|---|---|---|
| Godiva | −11.634 ± 0.196 | −11.844 ± 0.186 | −11.803 ± 0.161 | −11.569 ± 0.125 |
| Jezebel | −6.856 ± 0.294 | −7.054 ± 0.235 | −6.969 ± 0.101 | −7.050 ± 0.114 |
| Flattop-25 | −3.754 ± 0.111 | −3.885 ± 0.130 | −3.831 ± 0.171 | −3.759 ± 0.120 |
| Flattop-Pu | −1.806 ± 0.093 | −1.852 ± 0.113 | −1.787 ± 0.124 | −1.650 ± 0.144 |
| Flattop-23 | −3.301 ± 0.113 | −3.245 ± 0.097 | −3.070 ± 0.111 | −2.790 ± 0.123 |

Within statistics for the bare spheres and Flattop-25; Flattop-23 (and
less clearly Flattop-Pu) decays more slowly at late times (4–12 τ is 14 %
below 1–6 τ). The delayed background estimated from the precursors made by
the pulse (λ̄C/|α| ≈ 10⁻⁵ of n(0)) is too small for this; a slow
reflector-return component of the natural-U reflector is the likely cause,
i.e. at 4–12 τ the decay is no longer a single exponential. The 2–8 τ
window used for the tables is the same for all cases.

### Discussion

* **The dynamic mode reproduces the prompt decay constant predicted by
  IFP kinetics parameters for all five assemblies (|z| ≤ 1.2) once the
  system simulated is known precisely.** Since α_dyn involves none of the
  IFP machinery (it is the slope of a population that the code transports
  in time with analog prompt/delayed emission, census and combing), this is
  an end-to-end check of time bookkeeping, neutron speeds, the delayed
  fraction removed from the prompt chains and the ν/k scaling.
* The first comparison (8 replicas, IFP-run k0) showed Jezebel −2.0σ,
  Flattop-Pu +2.6σ (4.7σ with 24 replicas), Flattop-23 −2.0σ. All of this
  came from the statistical error of k0 (Flattop-Pu: k0 = 0.99909 vs precise
  0.99965, a 56 pcm = 2.2σ fluctuation, i.e. 0.43 ×10⁵ s⁻¹ in α). The same
  effect appears in step 4: **a dynamic simulation normalized by an
  estimated k inherits its statistical error as a real reactivity**, and in
  fast systems (ℓ ~ ns) 20 pcm is already 2–7 % of α. k0 for dynamic runs
  should have σ well below the reactivities of interest (here ≥ 1e8
  histories), or the exact k passed in `Settings.dynamic['keff']`.
* Compared with the measurement, calculation and experiment agree to
  0–6 % for Godiva, Jezebel, Flattop-25 and Flattop-Pu and 13–18 % for
  Flattop-23 — the well-known overprediction of fast-assembly α with
  ENDF/B data (LANL MCNP studies report ~10 % for bare HEU), not a property
  of the dynamic method: IFP and dynamic results agree with each other.
* Cost: pulse runs 174–300 s (8 replicas × 120 steps, N = 3e4) and
  ≈ 10–15 min with 24 replicas; IFP eigenvalue 10–27 s; precise k 2–5 min
  (12 threads, while other jobs ran).

## 4. Analytic stationarity (Sood et al. critical problems)

### Method (`scripts/stationarity.py`)

Cross sections and critical dimensions are those of mit-crpg/benchmarks
`mg-criticality` (Sood, Forster & Parsons, *Analytical benchmark test set
for criticality code verification*, LA-13511 / Prog. Nucl. Energy 42 (2003)
55), for which k = 1 exactly. Their scripts use APIs removed from current
OpenMC (`openmc.source.Source`, `openmc.Mesh`), so the models are rebuilt
in `stationarity.py` with identical data. One synthetic delayed group is
added: β = 0.0065, λ = 0.08 s⁻¹, χ_d = χ, total νΣ_f unchanged (so k stays
1). Inverse velocities are scaled to set the generation time.

| Case (Sood) | Geometry | Groups | Notes |
|---|---|---|---|
| PUa-1-0-SL | slab, half-thickness 1.853722 cm (reflective at x = 0) | 1 | |
| Ua-1-0-SP | sphere r = 7.428998 cm | 1 | |
| PU-2-0-SP | sphere r = 5.231567 cm | 2 | fission in both groups |
| URRb-H2Oa(1)-2-0-SL | fuel 6.696802 cm + water 1.126152 cm (half slab) | 2 | multi-region, up-scatter |

**A – stationarity.** Eigenvalue run (50 000 × 300, 100 inactive) writes
the equilibrium initial condition (2e5 neutrons + 2e5 precursor sites).
Dynamic run with **ν/1.0** (the exact analytic k), N = M = 2e4, 8
replicas, T = min(2 s, 2·10⁴ Λ), 24 census intervals (40 for the first two
runs). Per replica a least-squares slope of n(t)/n(0) (step-average density)
and of C(t)/C(0) is fitted; mean ± std/√8; z = mean/σ.

**B – convergence.** Same system, started from N neutrons uniformly in the
outer 10 % of the fuel (slab) or in the outer shell 0.9 r … r (sphere), no
precursors, 30 log-spaced census times from 0.1 Λ to 2·10³ Λ. The fission
rate in a 40-bin mesh (TimeFilter × MeshFilter) is recorded *per replica*
(difference of the cumulative tally sums after each replica, via
`openmc.lib`), the shape of each replica is normalized, and the mean shape
is compared with the fundamental mode of the eigenvalue run:
χ²/ndf (expected value (R−1)/(R−3) = 1.4 for R = 8 because the variances
are estimated from 8 replicas) and the first spatial moment (mean
position/radius of fission, in units of the outer radius).

### Results (`stationarity_summary.json`, `stationarity.png`)

| Case | Λ nominal / realized (s) | k (eigen, 1.5e7 hist.) | T (s), steps | Δn/n over T | z_n | ΔC/C over T | z_C | C/n IC ÷ β/(λΛ) | χ²/ndf shape (last 5 bins) | Δ mean position (last bin) |
|---|---|---|---|---|---|---|---|---|---|---|
| PUa-1-0-SL | 1e-6 / 1.00e-6 | 1.00023 ± 0.00024 | 0.02, 40 | −0.049 ± 0.028 | −1.77 | −4.0e-6 ± 8.1e-6 | −0.49 | 1.0064 | 1.13 | +1.6e-5 ± 4.3e-5 |
| PUa-1-0-SL | 1e-5 / 1.00e-5 | (same) | 0.2, 40 | +0.001 ± 0.016 | +0.06 | +3.4e-5 ± 9.9e-5 | +0.35 | 1.0064 | 1.00 | −2.1e-5 ± 3.6e-5 |
| PUa-1-0-SL | 1e-4 / 1.00e-4 | (same) | 2.0, 24 | −0.012 ± 0.025 | −0.50 | −1.9e-3 ± 8.7e-4 | −2.20 | 1.0064 | 1.21 | −1.2e-4 ± 2.9e-5 |
| Ua-1-0-SP | 1e-5 / 1.00e-5 | 1.00063 ± 0.00020 | 0.2, 24 | +0.032 ± 0.019 | +1.64 | +1.5e-4 ± 1.0e-4 | +1.45 | 0.9997 | 3.49 | +2.7e-4 ± 5.3e-5 |
| PU-2-0-SP | 4.0e-5 (realized) | 1.00005 ± 0.00020 | 0.2, 24 | −0.022 ± 0.023 | −0.99 | −4.5e-5 ± 1.7e-4 | −0.27 | 0.9971 | 1.74 | +6.5e-5 ± 8.1e-5 |
| URRb-H2Oa(1)-2-0-SL | 2.9e-5 (realized) | 0.99986 ± 0.00022 | 0.02, 24 | +0.052 ± 0.058 | +0.89 | +1.9e-5 ± 4.1e-5 | +0.46 | 1.0033 | 1.19 | −2.9e-5 ± 2.2e-4 |
| URRb-H2Oa(1)-2-0-SL | 2.9e-3 (realized) | (same) | 2.0, 24 | +0.023 ± 0.048 | +0.48 | +9.8e-5 ± 4.5e-3 | +0.02 | 1.0033 | 1.09 | −9.4e-6 ± 2.2e-4 |

Δ = fitted slope × T (relative change over the run), ±1σ from 8 replicas.
Λ realized = ∫n dt / ∫(νF/k) dt from the transient (exact Λ for the
1-group single-region cases; the 2-group 1/v scale was set by a rough guess,
hence 4e-5 and 2.9e-5 / 2.9e-3 s instead of the nominal 1e-5 / 1e-6 / 1e-4).
Up to 2·10⁴ prompt generations per run (T/Λ); T = 2 s at Λ = 1e-4 covers
0.16/λ.

* **Stationarity:** 14 slopes, |z| ≤ 2.2, χ² = 15.7 for 14 dof (the two
  largest, z_n = −1.77 and z_C = −2.20, are in different runs). The
  neutron population is flat to 1–5 % over up to 2·10⁴ generations and the
  precursors to 1e-5…2e-3 — i.e. the IC sampler, the forced-decay emission,
  the weight-preserving fission/precursor banking and both combs are
  balanced: any relative bias in production vs decay of ≥ 0.1 % per
  generation-equivalent would have shown up.
* **Ua-1-0-SP:** k = 1.00063 ± 0.00020 is 3σ above the analytic 1 (OpenMC
  eigenvalue run, not the dynamic mode; the transient used ν/1.0). The
  transient drifts up slightly (z = +1.6 / +1.5). A real +63 pcm (0.1β)
  would cause a prompt jump to n ≈ 1.11; the mean level is 1.011, so the
  transport model is critical to within ~15 pcm and the eigenvalue's 3σ is a
  statistical excursion (or an underestimated σ_k).
* **Convergence (`stationarity.png`, bottom):** χ²/ndf falls from 10⁵ to
  ≈ 1 within ~1–10 Λ for the 1-group slabs and the Pu sphere, and within
  ~300 Λ for the reflected 2-group slab (slow fast→thermal/reflector modes).
  Late values 1.0–1.7 match the expectation 1.4 for 8 replicas. Ua sphere
  stays at ~3 and its mean fission radius is 2.7e-4 r (5σ) outside the
  fundamental mode; PUa Λ = 1e-4 shows −1.2e-4 (4σ) in the slab. Reason:
  the run starts **without precursors**, so the delayed source of the
  whole run is made from the early, edge-weighted fission distribution;
  precursors do not move and decay over 1/λ = 12.5 s ≫ the 2·10³ Λ
  simulated, so a small memory of the initial shape remains in the delayed
  source. The prompt part converges; the residual is the physically correct
  answer for this initial condition, not a bias.


### k0-estimate sensitivity (a finding, not a bug)

The first PUa-1-0-SL (Λ = 1 µs) run used the default normalization, ν
divided by the eigenvalue k0 stored in the IC file (k0 = 1.000229 ±
0.000243, i.e. +0.9σ from the exact 1). For the dynamic system that is a
reactivity ρ = 1 − k0/k_true = −22.9 pcm = −0.035 β. Point kinetics
predicts a prompt drop to n/n_eq = β/(β − ρ) = 0.966 and then a precursor
drift dC/(C dt) = λ(0.966 − 1) = −2.72e-3 s⁻¹. Measured: n level 0.972 (predicted 0.966 × 1.0064 = 0.972 including the IC's C/n offset below),
precursor slope −2.83e-3 ± 0.44e-3 s⁻¹ (z = −6.4 vs zero). With ν/1.0 the
drift vanished (z = −0.49). Consequences:

* the dynamic mode resolves ~20 pcm reactivity errors — so the statistical
  error of k0 (here 24 pcm with 1e7 histories) is a real modelling error of a
  transient started from an estimated k0, and it must be propagated (or k0
  must be converged to ≪ the reactivities of interest);
* when an exact or better k is known it should be passed in
  `Settings.dynamic['keff']`.

The IC precursor-to-neutron ratio C/n deviates from β/(λΛ) by −0.3 … +0.64
% (same IC sample for the three PUa runs). This is consistent with the
counting statistics of the 2e5 + 2e5 sampled sites (~0.3 % each); it only
shifts the starting point by the same fraction (prompt jump within
~1/β generations) and causes no drift.

## 5. C5G7-TD

Not run. The kinetic data (8-group β_i and λ_i per fuel, delayed spectra,
7-group velocities) and the exercise geometry for the transient (2-region
homogenized pin cells, which differ from the original C5G7 data used by
mit-crpg/benchmarks `c5g7/openmc`) are only in the benchmark specification
NEA/NSC/DOC(2016)7, which the [OECD/NEA C5G7-TD page](https://oecd-nea.org/science/wprs/egrts/c5g7-td/)
keeps in the password-protected participants' area. The M&C 2017 overview
(Hou et al., KNS proceedings PDF) describes the exercises (TD0–TD5, rod
insertions to 1 %/10 % height, moderator density changes) but gives no
numbers; Hou et al., Nucl. Eng. Des. 317 (2017) 177 is paywalled; the MC/DC
paper ([arXiv:2305.07636](https://arxiv.org/pdf/2305.07636)) shows TD4-4
results only as a figure; the MC/DC GitHub examples could not be fetched
(no anonymous git access from the workstation, 404 from the fetcher).
With the specification in hand, a TD1/TD4 case is a straightforward
`run_dynamic(before_step=...)` driver that swaps guide-tube → rod
materials in the affected cells (as in V3/V4 of the prototype).

## Timings (24 threads)

| Job | Wall |
|---|---|
| develop build (conda clone + full build) | ≈ 3 min |
| Step 1, 13 cases × 2 builds (20k × 150) | 3:00 (develop), 2:32 (branch) |
| Step 1, 3 cases × 2 builds at 1 thread | 4.3–58 s per case |
| Step 2, ASV 7 models × 2 configs × 2 builds × 3 repeats | 69 min |
| Step 2, BEAVRS (VII.1) × 2 builds × 3 repeats | ≈ 6 min |
| Step 3, IFP eigen (5e4 × 250) | 10–27 s per assembly |
| Step 3, pulse 8 replicas × 120 steps, N = 3e4 | 174–300 s per run (10 runs: 37 min incl. eigen) |
| Step 3, pulse 24 replicas (dc only) | 61 min for 5 assemblies (CPU shared with the k runs) |
| Step 3, precise k (2e5 × 550) and prompt k (5e4 × 250), 12 threads | ≈ 15 min and ≈ 10 min total |
| Step 4, stationarity per run (8 replicas, N = M = 2e4) | 130–590 s (+25–98 s convergence run) |
| Step 4 total (7 runs) | 31 min (+ the 1 µs runs before the restart) |

Total machine time ≈ 4.5 h, no single job above 70 min.

## Files

| File | Content |
|---|---|
| `scripts/build_develop_env.sh` | develop worktree + `openmc-develop` env build |
| `scripts/run_nonreg_eig.sh`, `scripts/run_nonreg_1thread.sh`, `scripts/nonreg_list`, `scripts/compare_nonreg.py` | step 1 |
| `scripts/run_perf.sh`, `scripts/run_perf_beavrs.sh`, `perf_config.py` (the patched `benchmarks/config.py`) | step 2 |
| `scripts/rossi_alpha.py`, `scripts/precise_k.py`, `scripts/prompt_k.py` | step 3 |
| `scripts/stationarity.py` | step 4 |
| `scripts/analyze_bv.py`, `scripts/tables_md.py` | collect results → `benchmark_validation.json`, plots, `tables.md` |
| `scripts/queue_*.sh`, `scripts/restart_after.sh` | job queues as run |
| `nonreg_eig_summary.json`, `nonreg_eig_1thread_summary.json` | step 1 per-case comparison |
| `perf_results/` | raw ASV result JSONs (`ws_rep1..3`, `ws_beavrs_rep1..3`) |
| `rossi/<case>/summary.json`, `summary_r24.json` | IFP, pulse results (dc/asis), local α(t), fit windows; 24-replica dc rerun |
| `rossi/precise_k_summary.json`, `rossi/prompt_k_summary.json`, `rossi/table_rows.json` | precise k, prompt-only k, final comparison |
| `stationarity/<case>/L<Λ>/summary.json`, `stationarity_k0est/` | step 4 runs; the ν/k0-estimate run |
| `benchmark_validation.json` | everything above in one file |
| `tables.md` | the generated tables |
| `perf_ratios.png`, `rossi_alpha_decay.png`, `rossi_alpha_CE.png`, `stationarity.png` | plots |

Large binary outputs (statepoints, `dynamic.h5`, initial-condition files,
ASV caches) stay on the workstation under `$OPENMC_TD_ROOT/benchmarks_validation/`.
