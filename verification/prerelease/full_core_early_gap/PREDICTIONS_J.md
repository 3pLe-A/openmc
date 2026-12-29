# Early 14 % gap (BEAVRS rod withdrawal): predictions, fixed before the production runs

Known before writing: the re-analysis (`reanalysis.log`), the rough estimate (`est.py`) and speed pilots
(`pilot/`, stopped after 2-3 steps, powers not looked at). Gap = OpenMC / point kinetics (PK) - 1, feedback off, times 0-0.1 s.
PK uses the static k before/after; both k values are re-measured here with 4 independent seeds each
(200 000 x 500 active batches, started from the 1240-batch sources). Their error is the scatter between seeds.
Test windows: A = 0-0.02 s, B = 0-0.1 s. Errors: scatter between replicas, plus the propagated k error.

| # | hypothesis | prediction |
|---|---|---|
| 1 | Spatial: the initial precursors sit where the rods-out core values them less | Uniform step of 590 pcm (all nu scaled, shape cannot change): gap 0 in A and B. Rod case: gap about -10 to -20 % in A, -15 to -28 % in B (initial source worth about 0.79 of the rods-out source, self-adjoint guess) |
| 2 | Fission-matrix kinetics (1544 regions, static tallies only) | Reproduces the rod case in A and B, and the tilt (share of the lower core half) against time. PK minus this model gives the same gap as PK minus OpenMC |
| 3 | Too few neutrons / precursors per step | Changes the result by less than 3 % |
| 4 | Time step | No effect: time is continuous inside a step. Less than 2 % |
| 5 | rho, beta_eff, Lambda | 10 pcm in rho moves PK by 2.4 % (A) and 7.8 % (B). beta_eff and Lambda below 2 %. Alone it cannot give the -15 % of the first 5 ms |
| 6 | Starting file tilted away from the withdrawn rods (0.4495 of the precursors in that half, 0.4671 in the long run), shared by all replicas | Contributes about -1.6 % in the rod case, about 0 in the uniform case |

Runs: uniform step 48 replicas, rod case 48 replicas, both 2000 neutrons / 6000 precursors as in test I;
expected replica error about 2 % (A) and 4.5 % (B).

**Cause accepted as spatial only if all hold:** (a) uniform-step gap within 2.5 combined errors of 0 in A and in B;
(b) rod gap and uniform gap differ by more than 3 combined errors in A or B, rod case lower; (c) the fission-matrix
model agrees with the rod case within 2.5 combined errors in A and in B.
If (a) fails: suspect the code or the parameters, and run 3 and 4. If (a) holds and (c) fails: cause only partly explained, run 3 and 4.
Two windows and three conditions are judged, so one result slightly above 2 errors is expected by chance.

Fission-matrix approximations: 1544 regions, flat importance inside a region; exponential neutron lifetime per birth
region; delayed neutrons spread like prompt ones and are scaled to the IFP beta_eff; one set of group fractions everywhere.

## Amendment 1 (before any production matrix or dynamic result was analysed)
A test with the 250 000-history pilot matrix showed that the matrix model without any spatial effect lies 3-6 % above PK.
Reason: the lifetime tally measures time to removal (26 us); kinetics needs the time to the next fission (IFP: 29.5 us).
Change: lifetimes are scaled by one factor so that their adjoint-weighted mean equals the IFP value. Predictions and criteria unchanged.
Only files used so far: pilot matrix, test-I runs `off_fd_s301/302`.

## Amendment 2 (after the 48 + 48 replicas and the assembly-size matrix were seen, before the runs below)
Seen: (a) and (b) hold. (c) was first printed as FAIL with model errors of 0.000. That was a bug in `fmk.py`: a cache shared by all
model instances reused the first seed. With correct errors (c) holds at 2.3 (A) and 1.9 (B) errors. The central values did not change.
Not covered by (c), and NOT in agreement: power in 0-5 ms (OpenMC 5.8 +- 1.6 % lower) and the tilt, which moves too fast in the model
(lower-half share in 0-5 ms 0.591 against 0.549 +- 0.004). So prediction 2 (tilt) fails with assembly-size regions.
Suspected reason: flat importance inside a region spreads neutrons artificially. Merging the matrix to 2x2 assemblies moves A / B from
2.35 / 5.06 to 2.49 / 5.43; merging axially changes nothing.
New static runs: rods out, 2 seeds, 400 active batches, one axial layer, 2x2, 3x3 and 5x5 regions per assembly.
Prediction: power falls and the tilt slows steadily with finer regions (first-order guess for 5x5: A about 2.24, B about 4.77).
Test at 5x5: power in 0-5 ms, A and B, and the lower-half share in 0-5 ms, each within 2.5 combined errors of OpenMC (four values).
If it fails, the spatial effect is shown by (a) and (b) but its size is only partly reproduced, and that is what will be reported.
Also run, as a precaution: rod case with 8000 / 24000 per step (12 replicas) and with half steps (24 replicas); predictions 3 and 4 unchanged.
