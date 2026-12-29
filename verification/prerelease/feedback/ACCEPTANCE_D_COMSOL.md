# Task D with COMSOL — acceptance test (written before the coupled runs)

Runs: D's three cases with COMSOL 6.2 (MPh, 1-D axisymmetric pellet/gap/
clad model, 40 quadratic pellet elements) as the second process:
`null_comsol`, `fb_comsol` (ρ_ext = 0.73 β, feedback on), `nofb_comsol`
(temperatures exchanged, not applied). 8 replicas × N = 8000, same seeds
and census grid as the FD runs of D (direct comparability). Before them:
`verify_thermal` through the exchange (stop the COMSOL branch if the
steady max error vs analytic exceeds 0.05 K or the 2·q0 step differs from
the fine FD reference by more than 0.05 K).

Known difference: COMSOL's steady T̄_f (955.740 K) is 0.28 K below the FD
value used for the initial condition (956.016 K): a −0.7 pcm step at t = 0,
negligible, but it decorrelates the COMSOL and FD runs within a few steps,
so they are compared statistically, not replica by replica.

Tests (replica level; R = 8, so no full-covariance test is possible):
1. null_comsol: per-replica mean relative offset of n over the 28 steps vs
   1; pass if |t| < 3 (7 dof).
2. fb_comsol vs PK + FD thermal model with the same one-step lag (D's
   kinetics and α_D): per-replica mean relative offset, pass if
   |offset| / √(sem² + PK-band²) < 3; T̄_f(50 ms) mean ± sem vs reference,
   pass if |z| < 3.
3. nofb_comsol vs the uncoupled run (2 replicas): all exact columns bitwise
   equal (temperatures are not applied, so COMSOL cannot influence it).
4. fb_comsol vs fb (FD, 8 replicas): difference of the per-replica mean
   offsets, pass if |t| < 3 (pooled sem).
5. Wall time per exchange (median, max) reported.
