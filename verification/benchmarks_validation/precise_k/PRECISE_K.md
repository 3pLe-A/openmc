# Precise k for the dynamic-mode normalization (Option 1)

> Correction: the pin-cell plateau errors here (2.614 ± 0.052, 0.596 ± 0.004) and the 2.3σ maximum treat correlated steps as independent and are too small. See "Correction" in `../../PRERELEASE_TESTS.md`.

Date: 2026-12-13, workstation (Ryzen 9 7900X, 24 threads), env `openmc-td`
(branch `dynamic-mc`, 7ee136d1), ENDF/B-VIII.0.
Remote: `$OPENMC_TD_ROOT/benchmarks_validation/precise_k/` (statepoints in `runs/`).
This copy holds no statepoints.

**Goal.** A dynamic (time-dependent) run divides ν by `Settings.dynamic['keff']`. If that k
is off by δk, the "delayed-critical" system actually has a reactivity of about δk.
For the fast assemblies, 1 pcm of k error shifts α by about 1e-5/ℓ, which is ≈ 1.5–5 % of
β/ℓ per 10 pcm. Before this work the dynamic runs used the k of the IFP run (1e7 histories,
σ ≈ 18–25 pcm; for the pin-cell IC 6e6 histories, σ = 45 pcm). The analysis then corrected
for that error afterwards with 1e8-history k values (σ ≈ 7–8 pcm).
This work replaces both: k to ≈ 2 pcm, passed **directly** to the transients.

## 1. Method

* **Pilot** (`scripts/pilot.py`, `pilot.json`): 1e6 particles × 40 batches from each model's
  own starting source, with a Shannon entropy mesh (16³ over the bounding box for the
  assemblies; 8×8×16 for the pin cell).
  * The fast assemblies' entropy and generation k settle within 8–11 batches. Godiva
    batch k is 1.34 → 1.001 by batch 8, and the entropy plateaus by batch ~10.
  * The pin cell starts from a uniform fissionable box source and is converged from
    batch 1 (entropy flat to ±0.001).
  * **Inactive batches: 30 (fast) and 20 (pin)**, a margin of ≥ 3× over the observed
    convergence.
  * Measured rates at 24 threads: Godiva 2.3e6/s, Jezebel 2.55e6/s, Flattops 1.1–1.3e6/s,
    pin cell 3.4e5/s.
* **Production** (`scripts/prod.py`, `plan.json`): 8 independent runs per case. Seeds are
  104729 … 882377 (primes), none used before. Each run is 1e6 particles per batch.
  * Fast cases: 30 inactive + 200 active batches → 1.6e9 active histories per case.
  * Pin cell (1000, 950, 1050 ppm): 20 inactive + 190 active → 1.52e9 per state.
* **Combination and σ realism** (`scripts/analyze_k.py`):
  * Inverse-variance mean of the 8 combined-estimator k values.
  * χ² of the seed spread about the mean, 7 dof. The Birge ratio √(χ²/7) estimates
    σ_true/σ_reported; its 95 % range for a correct σ is ≈ 0.47–1.42. The final σ is
    σ_comb·max(1, Birge).
  * A blocking test on the generation-k series: σ of the mean after grouping g = 1…16
    consecutive batches, relative to g = 1.

## 2. k results

| case | k (final) | σ [pcm] | Birge (p) | sd(k_i) vs ⟨σ_i⟩ [pcm] | blocking σ(g=16)/σ(1) | active hist. | wall (8 runs) | previous 1e8-hist. k |
|---|---|---|---|---|---|---|---|---|
| Godiva HMF-001 | 1.000046 | 1.9 | 1.09 (0.30) | 5.5 vs 5.0 | 1.20 | 1.6e9 | 15 min | 1.000055 ± 7.1 |
| Jezebel PMF-001 | 0.999797 | 1.6 | 0.89 (0.60) | 4.1 vs 4.7 | 1.04 | 1.6e9 | 13 min | 0.999788 ± 6.8 |
| Flattop-25 HMF-028 | 1.000807 | **2.6**¹ | 1.34 (0.08) | 7.3 vs 5.4 | 1.08 | 1.6e9 | 27 min | 1.000747 ± 8.0 |
| Flattop-Pu PMF-006 | 0.999734 | 1.9 | 0.81 (0.71) | 4.6 vs 5.6 | 1.12 | 1.6e9 | 26 min | 0.999652 ± 8.2 |
| Flattop-23 UMF-006 | 0.999963 | 2.0 | 0.93 (0.54) | 5.2 vs 5.6 | 1.18 | 1.6e9 | 23 min | 0.999947 ± 7.7 |
| pin cell 1000 ppm (k0) | 1.231254 | 2.4 | 0.94 (0.52) | 6.4 vs 6.7 | 0.86 | 1.52e9 | 78 min | 1.231353 ± 44.7 (IC run) |
| pin cell 950 ppm | 1.236703 | 2.4 | 0.40 (0.99)² | 2.8 vs 6.9 | 0.97 | 1.52e9 | 80 min | 1.236547 ± 18.0 |
| pin cell 1050 ppm | 1.225852 | 2.4 | 1.07 (0.33) | 7.3 vs 6.7 | 1.06 | 1.52e9 | 91 min | 1.225821 ± 19.7 |

¹ The Birge ratio is 1.34 at p = 0.08, so σ_comb = 1.9 pcm is inflated to 2.6 pcm
(conservative).
² The spread is unusually *small*, a ≈ 1 % lower-tail chance. Nothing makes the runs
correlated (different seeds, same build), so I treat it as chance and do not shrink σ.

**Realism of σ_k:**

* Pooled over all 8 cases, χ² = 52 for 56 dof (p ≈ 0.6). The batch-statistics σ of the
  **combined** k is therefore realistic at 1e6 particles/batch.
* The blocking test on the generation k shows weak inter-batch correlation in the fast
  assemblies. The lag-1 autocorrelation is 0.02–0.11, so blocks of 16 batches give σ
  4–20 % larger than the batch σ. The pin cell shows none.
* The final σ comes from the independent-seed spread and the inverse-variance combination,
  so it does not rely on the batch σ.
* All new k agree with the earlier 1e8-history values within their 7–8 pcm σ
  (max. 1.0σ, Flattop-Pu).
* Target: 2 pcm is met for the fast cases (1.6–2.0 pcm; 2.6 pcm after the Birge
  inflation for Flattop-25). The pin cell reached 2.4 pcm. Reaching 2.0 pcm there would
  need ~2.2e9 histories, ≈ 2 h per state.

Plots: `k_seed_spread.png` (seed runs about the combined k), `k_blocking.png`.

## 3. Delayed-critical Rossi-α with the precise k (24 replicas)

`scripts/rossi_precise.py` reruns the earlier 24-replica pulses with exactly the same
settings and passes `Settings.dynamic['keff'] = k_final`:
* N = 30 000, 24 replicas, census every 0.1 τ to 12 τ, fit 2–8 τ.
* Same IC source and default seed.
* Output goes to `rossi/<case>/pulse_dc_pk24/` and `rossi_precise_summary.json`.

The run is now delayed-critical to within 2 pcm. The prediction is therefore simply
α_pred = −β_eff/ℓ from the IFP run; its uncertainty is the IFP β_eff and ℓ σ plus the
negligible 2 pcm.

| case | α_dyn [1/s] (new) | α_IFP,dc [1/s] | z new | z before³ | C/E α_dyn (new) | C/E α_IFP | α_dyn r24 before (ν/k_IFP-run) | its C/E |
|---|---|---|---|---|---|---|---|---|
| Godiva | −1.155e6 ± 1.1e4 | −1.177e6 ± 2.1e4 | +0.95 | −0.08 | 1.040 ± 0.021 | 1.061 ± 0.027 | −1.185e6 | 1.067 |
| Jezebel | −6.62e5 ± 1.2e4 | −6.43e5 ± 2.1e4 | −0.79 | −0.75 | 1.035 ± 0.025 | 1.004 ± 0.037 | −7.13e5 | 1.114 |
| Flattop-25 | −4.00e5 ± 6.1e3 | −3.98e5 ± 7.9e3 | −0.16 | −0.61 | 1.047 ± 0.017 | 1.043 ± 0.021 | −3.80e5 | 0.994 |
| Flattop-Pu | −2.16e5 ± 5.2e3 | −2.19e5 ± 6.3e3 | +0.34 | −0.03 | 1.010 ± 0.034 | 1.023 ± 0.038 | −1.76e5 | 0.824 |
| Flattop-23 | −3.15e5 ± 1.0e4 | −3.00e5 ± 7.3e3 | −1.15 | −1.20 | 1.178 ± 0.044 | 1.125 ± 0.035 | −3.08e5 | 1.153 |

³ "z before" is the r24 run compared with a prediction that was corrected *afterwards*
for its k0 error, using the 1e8-history k.

Wall time per pulse case: 6–15 min (4.9 h total queue for steps 1–2).

**Findings:**

* **Agreement with IFP stays at the 1σ level** (|z| ≤ 1.15, rms 0.75). It does not tighten
  further, and that is expected. The earlier z values were already corrected
  analytically with the 1e8 k, whose 7–8 pcm σ contributed only ≈ 0.3–1.5 % of α. The
  remaining σ is now **the IFP β_eff/ℓ uncertainty (2–3.3 % of α) plus pulse
  statistics (1–3 %)**. Tightening further needs a longer IFP run and/or more pulse replicas, not
  more k.
* **The direct runs confirm the k sensitivity.** Changing the normalizing k from the IFP
  run's value to k_final moved α_dyn by +51k, −20k, −40k, −7k /s for Jezebel, Flattop-25,
  Flattop-Pu and Flattop-23. The one-point formula, (1−β)/ℓ·(k_old/k_new − 1), predicts
  +42k, −29k, −49k, −8k /s.
  * Godiva: +30k observed vs +7k expected, a 2σ statistical difference. The new and old
    runs decorrelate quickly because ν sampling changes.
  * The old r24 runs were therefore *not* at delayed critical: Flattop-Pu was ≈ 65 pcm above
    delayed critical (C/E 0.82). The precise-k runs remove this. **Delayed-critical
    C/E is now 1.01–1.05 for four of the five assemblies, consistent with the IFP C/E.**
* **Flattop-23** remains the outlier against measurement (C/E 1.18 ± 0.04 dyn, 1.13 ± 0.04
  IFP). This is a property of the model or the ENDF/B-VIII.0 data, not of k.
* **Fit-window sensitivity persists for Flattop-23.** α_dyn/α_pred for the 1–6 / 2–8 /
  3–10 / 4–12 τ windows is 1.041 / 1.048 / 1.029 / 0.991, a 5 % drift at late windows
  (z from −1.15 to +0.28). Before it was 1.029 / 1.026 / 1.005 / 0.960.
  * Godiva now shows a similar trend: 1.004 / 0.981 / 0.972 / 0.969.
  * Jezebel trends the other way: 1.011 → 1.047.
  * Flattop-25 and Flattop-Pu are flat within ±2 %.
  * Since k is now exact to 2 pcm, the drift cannot come from the normalization. It points
    to fit-window physics, either the delayed-neutron background growing at late times or
    reflector/higher-mode content. It is at the 1–2σ level per window, and the windows
    are correlated.

Plot: `rossi_precise.png`, with three panels: z before/after, C/E, and fit windows.

## 4. CE pin cell ±50 ppm boron transients with precise k0 and k1

`scripts/pincell_precise.py` reruns V4 with the same settings and passes
`Settings.dynamic['keff'] = k0(1000 ppm)` precise:
* N = M = 1e4, 10 replicas, 0–30 ms.
* Same IC file and IFP β_i, λ_i; Λ_dyn = 2.180e−5 s.

ρ_dyn = 1 − k0/k1 is computed from the precise k values.

| case | ρ_dyn new | ρ_dyn before | rms z (MC σ) new / before | mean z new / before | plateau MC vs PK new | before | wall |
|---|---|---|---|---|---|---|---|
| −50 ppm | +440.6 ± 2.7 pcm = **+0.6397 ± 0.0040 β** | +0.610 ± 0.057 β | 1.12 / 0.69 | −0.81 / +0.22 | 2.614 ± 0.052 vs 2.641 | 2.507 vs 2.468 | 13 min |
| +50 ppm | −440.7 ± 2.8 pcm = **−0.6397 ± 0.0041 β** | −0.655 ± 0.058 β | 1.31 / 1.35 | +0.30 / +0.74 | 0.596 ± 0.004 vs 0.608 | 0.596 vs 0.602 | 9.5 min |

**Findings:**

* **The reactivity uncertainty fell from ±0.057 β to ±0.004 β, a factor 14.** The step
  is now symmetric, ±0.640 β, as expected for a small boron change. The earlier asymmetry
  (+0.610 / −0.655) was k-statistics: the IC's k0 was 10 pcm high, and both k1 values
  were off by 3–16 pcm.
* The PK band from ρ and Λ is now **narrower than the MC error bars**. The comparison is
  therefore a real test of the transient, no longer limited by the eigenvalue runs.
  * rms z is 1.12 and 1.31 over 20 points. The 95 % bound for 20 independent points
    is 1.25, and consecutive steps are correlated, so this is about what statistics
    allow.
  * In the −50 ppm case the 3–9 ms points sit 1–2σ *below* PK (mean z −0.8). Before,
    they sat above PK, and that offset was within the old ±0.057 β band.
  * The +50 ppm late plateau is 0.596 ± 0.004 vs PK 0.608, a 2.7σ difference counting MC
    statistics only.
* **What now limits PK is β_eff.** The IFP β_eff of the IC run has a σ of 1.5 % (6e6
  histories). That is ±0.009 β in ρ/β and ±0.0035 on the +50 ppm plateau, which is not
  included in the grey band. Counting it, the plateau difference is 2.3σ, and the −50 ppm
  case is within 1σ.
* No method bias is indicated. Separating a small spatial/spectral PK effect from noise
  needs (a) a longer IFP run, ≈ 1e8 histories for β_eff to 0.3 %, and (b) more transient
  replicas.

Plot: `pincell_precise.png`, MC vs PK with precise k0 and k1, plus residuals.

## 5. Files

| file | content |
|---|---|
| `precise_k_summary.json` | per case: k of every seed run, k_comb, k_final, χ², Birge, blocking, histories, walls |
| `pilot.json` | pilot entropy and k_generation traces, rates |
| `plan.json` | particles, inactive and active batches, seeds per case |
| `rossi_precise_summary.json` | step 2: α_dyn, prediction, z, C/E, fit windows (new and previous), n(t) |
| `pincell_precise_summary.json` | step 3: k0, k1, ρ_dyn, PK and MC curves, z, stats (new and previous) |
| `k_seed_spread.png`, `k_blocking.png`, `rossi_precise.png`, `pincell_precise.png` | plots |
| `scripts/` | `pk_common.py`, `pilot.py`, `prod.py`, `analyze_k.py`, `rossi_precise.py`, `plot_rossi.py`, `pincell_precise.py` |
| `queue.sh`, `queue.log`, `prod.log`, `*.log` | run queue and logs |

**Recommended keff for future dynamic runs:** the k_final values in §2, also available in
`precise_k_summary.json` → `[case]['k_final']`.
