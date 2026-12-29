# Task G — settle the marginal COMSOL null case (written before the run)

Observation to settle: COMSOL-coupled null transient, 8 replicas, mean
relative offset −1.79 ± 0.64 % (t = −2.80).

## Run
Same model, case and census grid as `null_comsol` (boron unchanged,
feedback on, COMSOL 6.2 thermal program through the exchange, 28 steps to
50 ms, N = 8000), **R = 64 replicas, seed 7001** (new). One COMSOL licence
seat, own server in its own process group, stopped on success, error or
timeout (6 h limit).

## Prediction
COMSOL's steady T̄_f (955.740 K) is 0.276 K below the value used for the
initial condition (956.016 K). With α_D = −2.46 pcm/K this is a reactivity
of δρ = +0.68 pcm = +0.001 β, present from the first step (the power stays
near P0, so T̄_f stays near 955.74 K). Reference y_k: point kinetics (D's
kinetics data) with constant ρ = δρ, step averages on the MC grid —
predicted offset ≈ +0.1 to +0.2 % over 0–50 ms, i.e. indistinguishable
from 1 at this precision. Its uncertainty (from σ(α_D), σ(k0) of the IC
run = ±14 pcm) enters as a common shift.

## Tests (decided now; the first 8 replicas are NOT pooled for the decision)
1. Per-replica mean relative offset over all 28 steps, D_r =
   mean_k(n_rk/y_k − 1); z = mean(D)/√(sem² + s_ref²), s_ref = relative
   shift of the reference from σ(k0) = 14 pcm (the IC normalization).
2. Hotelling T² over the K = 28 steps with the full replica covariance
   plus the reference covariance; F = (R−K)/(K(R−1))·T², p from
   F(K, R−K).
3. Two tests → Bonferroni at family level 0.01: each passes if p ≥ 0.005.
4. Reported for information only: the pooled 8 + 64 result, and the
   offset with s_ref = 0 (MC only).

## Interpretation (decided now)
* Both pass → the 8-replica −1.8 % was a fluctuation.
* Test 1 fails with a negative offset → reported at once; candidates to
  examine afterwards: COMSOL-specific coupling (the FD null passed), the
  k0 normalization (σ = 14 pcm ≈ 2 % on n), or the initial thermal state.
