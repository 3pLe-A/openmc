# 3D null and TD4-1, second run: acceptance test, fixed before k0 is combined and before any rerun starts
The first runs stay in the record: TD4-1 FAILED at 3.1-3.9 s and 4.1-4.9 s. This is a new, separate test.
Inputs
- k0: all five 3D runs, weighted by active batches. Error = the larger of (a) the combined stated error x 1.10
  (batch correlation seen in the block test) and (b) the same scaled by sqrt(chi2/4) of the five seeds.
- Initial state: new eigenvalue run, new seed, 300 settling batches (before: 60), 1e6 particles and precursors.
- 240 replicas each (120 jobs x 2), N = 2000, M = 2000, 25 ms, new transient seeds. Nothing else changes.
Errors: spread between replicas, plus in EVERY window the effect of a constant k0 offset of 1 sigma (point kinetics).
1. Null: windows 0-1, 1-2, 2-3, 3-4, 4-5 s. PASS if |mean - 1| <= 2 % and within 3 errors.
2. TD4-1 against nTRACER: windows and 0.1 s marks as in ACCEPTANCE_H_TD4.md. PASS if |difference| <= 2 % of the value
   + 0.003. This drops the "or 3 sigma" part of the first test, so a larger k0 error cannot make passing easier.
   Outside the limit but within 3 errors: UNDECIDED. Outside both: FAIL. Same three outcomes for the null.
3. Point kinetics, worth at four depths: within 10 %.
4. No failed job.
Prediction: null within 1 % in every window; TD4-1 / nTRACER within -1 to +1.5 % in every window.
