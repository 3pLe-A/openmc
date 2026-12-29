# Task F — pre-registered test of the feedback case (written before the run)

Question: is the −4.4 ± 1.5 % offset seen post hoc in the 3–19 ms window of
the 8-replica feedback transient (test D) real?

## Run
* Same model and case as D: fresh UO2 pin, boron 1000 → 943.1 ppm
  (ρ_ext = 511 ± 16 pcm = 0.73 β), fuel ρc × 0.2, 200 W/cm, IC and k0 of
  D's `ic` run, thermal program = finite-volume stand-in (`thermal_fd`,
  separate process, same exchange protocol), feedback on.
* Same census grid as D (28 steps to 50 ms), N = 8000, **R = 64 replicas,
  seed 6007** (new).
* If time allows: same with Δt/2 (56 steps), seed 6011.

## Reference
Point kinetics (D's 6-group β_i, λ_i, Λ_dyn) coupled to the same FD pin
model, with **the same one-step lag** as the MC coupling: over each census
interval the reactivity uses the fuel temperature at its start, and the
thermal model is advanced with the step-averaged power
(`pk_feedback.run(..., lagged=True)` on the MC grid). Parameter
uncertainty: ρ_ext (±16 pcm), α_D (±0.08 pcm/K), common β scale
(±0.62 %), Λ_dyn (±0.01 µs) → covariance P of the reference.

## Tests (decided now)
1. **Window test**: steps whose midpoints lie in [3.0, 19.0] ms (10
   steps). Per replica D_r = mean over the window of (n_rk / y_k − 1);
   z_W = mean(D) / √(sem(D)² + s_P²), with s_P the 1σ shift of the
   window mean of the reference from P. p_W two-sided (normal).
2. **Whole-transient test**: Hotelling T² over all K = 28 steps with
   C = S/R-covariance + P, F = (R − K)/(K(R − 1)) T², p_H from
   F(K, R − K). GLS mean z̄ reported for information.
3. **Multiple testing**: Bonferroni for the two tests at family level
   0.01 → each passes if p ≥ 0.005.
4. Diagonal per-step z and the continuous (unlagged) PK are reported for
   information only.

## Interpretation (decided now)
* Both pass → the D window offset was a fluctuation of 8 replicas
  selected after the fact.
* Window test fails → reported immediately, before any cause is sought.
  Then: compare with the Δt/2 run (coupling-lag or step-size effect), with
  the unlagged PK (lag model), and with the no-feedback behaviour of E
  (feedback-specific or not).
* Whole-transient test fails, window passes → deviation outside the
  window; reported likewise.
