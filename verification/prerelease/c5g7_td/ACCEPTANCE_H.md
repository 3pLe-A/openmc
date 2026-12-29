# Test H, C5G7-TD: acceptance test, fixed before the production runs

Data: specification v1.6 printed in INL/EXT-16-39723 (Appendix A). Step length 25 ms, rod
fractions / moderator densities constant within a step (value at the step midpoint).
All errors come from the spread between independent replicas (one value per replica and window).

1. **Null transient** (no change, 0-3 s): each 1 s window mean equals 1 within 3 combined
   standard errors (replica error, k0 error propagated with point kinetics).
2. **Published curves** (Ryu et al., M&C 2017, nTRACER, read off the figures; reading error
   0.003 of the initial power per point): in each of the three windows of a case the mean
   over the 0.1 s marks agrees within max(3 sigma, 2 % of the local value + 0.003).
   2 % is an allowance for method differences (transport method, time step, rod mixing) and is
   not a statistical error. These curves are participants' results, not official values.
3. **Point kinetics** from separate static OpenMC runs (rod / density worth, beta_eff,
   generation time): agreement within 10 % in each window. Point kinetics has no flux-shape
   change, so a systematic difference of a few % is expected and is reported, not hidden.
4. No failed replica jobs; every job counted.

A failed point is reported as failed. Extra runs added after seeing a result are marked as such.
