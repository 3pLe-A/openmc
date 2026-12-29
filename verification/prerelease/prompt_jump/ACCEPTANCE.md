# Task E — pre-registered acceptance test (written before any new run)

Question: is the recurring 1–2.5 σ run of MC below/above point kinetics in
the prompt-jump region (V3, V4, B minus, D feedback) a statistical
fluctuation, an underestimated error at few replicas, a step-size or
combing bias, an initial-condition bias, or a real limit of point kinetics?

## Runs (fresh CE pin cell of V4, ENDF/B-VIII.0, V4 initial condition)
* Normalization k0 = 1.2312538 ± 2.4 pcm (precise_k study, 13 Dec),
  passed as `Settings.dynamic['keff']`.
* Cases (boron change at t = 0): `null` 1000 ppm; `m50` 950 ppm
  (k1 = 1.2367032 ± 2.4 pcm, ρ_dyn = +0.640 β); `p50` 1050 ppm
  (k1 = 1.2258521 ± 2.4 pcm, ρ_dyn = −0.640 β).
* 0–5 ms, Δt = 0.25 ms (K = 20 steps), N = 20000 neutrons and precursors,
  R = 64 replicas, new seeds (null 1009, m50 2003, p50 3001).
* Variant for step-size/combing bias: `m50_half`, Δt = 0.125 ms (40 steps,
  2× more combs), same N, R, seed 4001.
* (If time allows) `m50_lowN`: N = 5000, R = 256, Δt = 0.25 ms, seed 5003
  (combing at lower population; same cost).

## Reference
Point kinetics with the V4 IFP data: β_i, λ_i (6 groups), Λ_dyn = 21.802 ±
0.004 µs, β_eff with its IFP σ; ρ_dyn = 1 − k0/k1 from the precise k.
Parameter uncertainty enters as a covariance P = J Σ_θ Jᵀ with
θ = (ρ, common scale of β_i, Λ).

## Statistics (decided now)
For each case, d_k = m_k − y_k over the K early steps, m_k = replica mean
of `neutron_density` (step average of n/n0), y_k = PK step average.
S = full sample covariance of the replica values / R. C = S + P.

1. **Hotelling test**: T² = dᵀ C⁻¹ d, F = (R − K)/(K (R − 1)) · T²,
   p from F(K, R − K). **Pass: p ≥ 0.01.**
2. **Mean signed offset** (GLS): z̄ = (1ᵀ C⁻¹ d)/√(1ᵀ C⁻¹ 1); also as a
   relative offset using d_k / y_k. **Pass: |z̄| < 3.**
3. Diagonal rms z and mean z reported for comparison with V3/V4 only (not
   part of the decision).
4. `null`: same tests against y_k = 1 (P from σ(k0) only).
5. Step size/combing: `m50` vs `m50_half` averaged onto the common
   0.25 ms grid; Hotelling test of the difference of two independent sets
   (pooled covariance). **Pass: p ≥ 0.01 and |z̄| < 3.**
6. Few-replica error: from the 64 replicas, all disjoint subsets of 8 and
   10 replicas; fraction of subsets whose naive diagonal rms z or |mean z|
   is at least as large as in V4 (rms 1.12, mean −0.81).

## Interpretation (decided now)
* `null` fails → initial-condition or method bias (independent of PK).
* `null` passes, `m50_half` differs from `m50` → step-size/combing bias
  (a defect: report first, fix only with a failing test).
* `null` passes, step test passes, `m50`/`p50` fail → MC differs from PK
  beyond its parameter uncertainty: a limit of point kinetics (e.g.
  spectral relaxation after the boron change) or a kinetics-parameter
  error. Diagnose with IFP kinetics parameters of the perturbed states.
* Everything passes → the earlier runs were statistical fluctuations
  and/or naive per-step errors at 6–10 replicas (quantified by item 6).
