# Development history

This file records how the prototype was made: when prompts were sent, the assistant's suggestions, the tests, and the mistakes and fixes.

- All times are UTC.
- **Prompts** are not quoted. `[prompt]` marks the time when one was sent.
- **Replies, tests and fixes** are summarised.

## 12 December 2026: survey, plan and prototype

**12:22, [prompt].**

**12:33, result.** Literature survey of time-dependent Monte Carlo relevant to OpenMC.

**13:42, [prompt].**

**13:42, suggestion.** A plan: assess the alternatives, implement a dynamic mode on a separate branch, then verify it against references.

**13:50, [prompt].**

**13:54, [prompts].**

**16:51, first checks.** One-group infinite medium with one delayed group, against exact point kinetics over 2 s: RMS z of 0.87 at +0.3β, 1.02 at −0.5β and 0.98 at +1.2β. z is the difference from the reference in standard deviations.

**16:51, problem found.** In multigroup mode OpenMC crashes if a material that filled no cell at start-up is swapped in. The test models work around it with dummy cells. It is not fixed.

**21:10 and 22:01, [prompts].**

**22:02, prototype finished.**

- Infinite medium, one and six delayed groups: RMS z 0.87 to 1.37.
- AZURV1 time-dependent benchmark: z 1.0 to 1.4.
- Two-group reflected slab with an absorber step: 1.444 against 1.448, and 0.603 against 0.598.
- Continuous-energy PWR pin cell with ±50 ppm boron: 2.51 against 2.47, and 0.596 against 0.602. A few early points lay 2σ to 4σ above point kinetics; see the recalculation of 22 December.
- Existing test suite: 1620 passed, 227 failed and 85 errors, against 1622, 225 and 85 on unmodified develop. Most failures on both builds come from a cross-section library that differs from the reference one. Tests whose outcome changed pass when run one at a time.
- One new regression test and three new unit tests pass.

**Mistakes corrected during this stage.**

- *AZURV1:* the analysis script divided by the source area. The script was wrong, not the transport code.
- *Pin cell:* an apparent 25% discrepancy came from the reference, which used the static reactivity formula. The transient divides ν by the initial k₀, so the reference must use ρ = 1 − k₀/k₁ and generation time k₀Λ.
- *Notebook location:* a notebook placed beside the `openmc/` source folder imports that folder instead of the installed package.

## 13 December 2026: benchmarks and precise k

**00:42, [prompt].**

**00:44, finding and suggestion.** The openmc-dev benchmark repositories contain no time-dependent cases. The proposal was to use them for three other checks: unchanged eigenvalues, unchanged speed, and prompt decay against measured Rossi-α. Exactly critical analytic problems were added.

**03:08, [prompt].**

**05:03, results.**

- *Eigenvalues:* 13 ICSBEP cases give byte-identical fission banks on the branch and on develop. k differs by at most 5×10⁻¹⁴ at 24 threads and not at all at 1 thread.
- *Speed:* transport-time ratios of 0.989 to 1.013 over 8 models. Peak memory rose by less than 0.9%.
- *Rossi-α:* the dynamic result agrees with OpenMC's IFP value within 1.2σ for Godiva, Jezebel, Flattop-25, Flattop-Pu and Flattop-23.
- *Stationarity:* four analytic problems with k = 1 stay flat; all 14 drift slopes have |z| ≤ 2.2.
- *C5G7-TD:* not run. The data were reported as not publicly available, which was wrong; see 22 December, 16:54.

**05:03, problem found.** A statistical error of about 20 pcm in k₀ caused biases of 2σ to 5σ. It acts as a false reactivity. The cases were rerun with 10⁸ histories.

**07:44, [prompt].**

**07:45, suggestion.** Three options: a separate high-statistics eigenvalue run, the exact value where one is known, or division by a null transient.

**07:47, [prompt].**

**13:00 and 13:07, [prompts].**

**15:13, results** after 7 h 5 min.

- *Fast assemblies:* k known to 1.6 to 2.6 pcm. Godiva 1.000046, Jezebel 0.999797, Flattop-25 1.000807, Flattop-Pu 0.999734, Flattop-23 0.999963.
- *Pin cell:* 1.231254, 1.236703 and 1.225852 at 1000, 950 and 1050 ppm, each ±2.4 pcm.
- *Rossi-α against IFP:* z between −1.15 and +0.95.
- *Rossi-α, calculated over measured:* 1.040, 1.035, 1.047, 1.010 and 1.178, in the order of the assemblies above. IFP shows the same excess for Flattop-23, which points to the nuclear data. The Flattop-23 fit also depends on the chosen time window.
- *Pin-cell plateaus:* 2.614 ± 0.052 against 2.641, and 0.596 ± 0.004 against 0.608. These uncertainties were too small; see 22 December.

**16:21, [prompt].**

**16:21, suggestion.** Publish on a personal fork first, then comment on issue 2897, then offer small pull requests. One large pull request is unlikely to be merged.

**16:32 and 16:34, [prompts].**

## 21 December 2026: pre-release review and tests

**20:22, [prompt].**

**20:24, [prompt].**

**20:29, answers from reading the code.** No simulation was run for these.

- *Depletion:* usable in sequence only, and untested at that point.
- *Storage:* banks stay in memory, about 0.7 GB for 10⁶ neutrons and 10⁶ precursors.
- *Time steps:* a user-supplied list in seconds, which may be uneven.
- *Other software:* one-way transfer of results through files.

**20:29, defect found (fixed at 21:15).** When a delayed neutron is stored as a precursor, `create_fission_sites` counts it but leaves it out of the list that analog fission tallies read. Those tallies can then read past the end of the list or score delayed neutrons as prompt. This affects `src/physics.cpp` and `src/physics_mg.cpp`. Upstream issue 4179 describes the same kind of error and PR 4180 proposes a fix. The verification above used track-length tallies and bank weights, which do not take this path. The defect was missed when the prototype was first delivered.

**20:46, [prompt].**

**20:47, suggestion.** Use a free finite-element heat solver as the second program, so that other users can repeat the feedback test. COMSOL was offered as an alternative.

**21:22, decision.** The owner chose COMSOL as the second program.

**21:23, [prompt].**

**20:53 to 21:15, tally defect reproduced and fixed**.

- *Reproduction:* a delayed neutron born after the time cutoff is counted but has no entry in the list that analog tallies read. With an outgoing-energy filter the program crashes. Without filters, prompt production includes delayed neutrons.
- *Wider than this branch:* the same crash occurs in an ordinary fixed-source run with a neutron time cutoff, without the dynamic mode. That part comes from the upstream code this branch is based on.
- *Fix:* every counted neutron now has a matching entry with its weight, energy and delayed group, in continuous-energy and multigroup modes.
- *New tests:* four cases compare analog with track-length production, 38 comparisons in total, with largest |z| of 1.96. Both estimators use the same histories, so they are correlated and this z is a weaker check than one from independent runs. The delayed fraction is 0.0503 and 0.0501 against an exact 0.05.
- *Dynamic tests:* 7 of 7 pass.
- *Related existing tests:* 98 passed, 58 failed and 3 were skipped. All but five of the failures also occur without the fix, because the cross-section library differs from the reference one. Those five pass when run serially.
- *Unchanged eigenvalues:* k and all tallies are bitwise identical before and after the fix at 1 thread, for three cases.

**21:17 to 21:21, depletion attempt stopped.** Direct reaction-rate tallies for 557 nuclides would have taken about 4.7 h. The run was restarted at 21:21 with 361-group flux collapse plus direct tallies for the main actinides, Xe-135 and Sm-149, using the full ENDF/B-VIII.0 chain.

**21:33 to 22:04, merge check.** The patch now has five commits and applies cleanly to its base. A trial merge with upstream develop at `687f630f8`, ten commits newer, has one conflict: both sides add an import to `openmc/lib/__init__.py`, and both lines are kept. The merged build passes 9 of 9 selected tests. A first run failed with a memory error because the test script had loaded two copies of the OpenMC library.

## 22 December 2026: tests continued

**Depletion, then eigenvalue, then transient** (21 December, 21:22, to 22 December, 04:39). The chain works. The end time was first reported as 04:58, which was a forecast; file dates and run logs gave the correct time, and the results were complete and unchanged.

- *Depletion:* a UO₂ pin cell at 3.1% enrichment and 1000 ppm boron, 38 W/gHM, 13 steps to 35 MWd/kgHM. Reaction rates used 361-group flux collapse with direct tallies for the main actinides, which is an approximation.
- *Transfer of materials:* 551 nuclides are kept. A further 1356 have no cross sections and are dropped from transport; they are 3.9×10⁻⁶ of the atoms.
- *Kinetics parameters:* β_eff falls from 0.00687 ± 0.00005 to 0.00457 ± 0.00006. The burned value is lower than the 0.0052 to 0.0056 written down before the run.
- *Null transient:* level 1.008 ± 0.030. The burned cell has k₀ = 0.877, so dividing ν by k₀ makes it artificially critical.
- *Boron decrease, +0.22β:* level 1.272 ± 0.118 against 1.254 from point kinetics with burned-fuel parameters and 1.165 with the fresh-fuel β_eff. This case does not separate the two.
- *Boron increase, −0.46β:* level 0.671 ± 0.037 against 0.692 burned and 0.769 fresh. The burned value is 0.5σ away and the fresh value about 2.5σ (p ≈ 0.05), so the transients favour the burned parameters only moderately. The fall in β_eff itself rests on the eigenvalue calculation.
- *Limits:* 2000 neutrons per step and 6 repeats, because burned fuel ran about 15 times slower than fresh. The step-by-step RMS z of the negative case is 2.64, or 1.33 with the reactivity uncertainty included. One step with an unusually small error estimate dominates it.
- *Mismatched model:* a burned initial state used with a fresh-fuel model stops with a clear error that names the missing nuclide.

**Mistakes corrected during this test.** Two errors in the export script caused three restarts. A track-length precursor-decay tally slowed active batches about 13 times with 551 nuclides; an analog tally removed the slowdown.

**Transient, then further depletion** (02:26 to 03:58). The hand-over works in both forms. It is a test of the hand-over, not of the kinetics: the 1 s transient used only 300 neutrons per step and 2 repeats, because the burned-fuel settings above would have needed about 13 hours.

- *Changed state:* depletion continues from the previous results with the new boron level. The checked nuclides start exactly from their last stored values.
- *Power history:* the transient's relative power times the initial power gives 5255 ± 1000 J over 1 s, against 3637 J at constant power. The energy recorded by the depletion solver matches the independent integral to 1.5×10⁻⁸.
- *Long-lived nuclides:* U-235, Pu-239 and Cs-137 change by a few parts in 10⁸ or less relative to constant power. A 1 s transient of this size has no practical effect on them.
- *Xenon and iodine:* Xe-135 differs by −3.6×10⁻⁵ at 1 s, and I-135 by at most 1.2×10⁻⁵.
- *Short-lived fission products:* Br-87, I-137 and similar nuclides are 43% to 51% higher at 1 s and return to within 1% after 60 s. The size depends on the noisy power of the last step.

**Problem found.** `DynamicResults.times` holds the end time of each step, not every boundary including the start. The first energy integral failed because of this. The documentation now states it.

**Error estimates corrected (04:48).** The plateau uncertainties were first computed as if successive time steps were independent. They are positively correlated, because each step inherits the previous population. The uncertainties above now come from the spread between repeats; the first analysis had given 4σ where the correct figure is about 2.5σ. The same error affects the plateau uncertainties quoted on 12 and 13 December, and the step-by-step z values are not independent of each other.

**Earlier results recalculated (04:53 to 04:57)** from the saved repeats, without new simulations.

- *Pin cell with precise k:* the plateaus become 2.648 ± 0.115 against 2.641, and 0.598 ± 0.005 against 0.608. The second is 1.9σ low.
- *Two-group slab and first pin-cell run:* the reported runs of points 1.5σ to 4σ above point kinetics are each one correlated fluctuation. The mean offsets are 1.0 ± 0.9% and 1.4 ± 0.9%.
- *Infinite medium:* mean offsets lie between −0.2% and +2.1%, all within 2σ.
- *Rossi-α and stationarity:* already based on separate repeats, and unchanged.
- *AZURV1:* cannot be recalculated, because its values were not saved per repeat.

**Early time steps checked with better statistics** (04:51 to 07:13). Several cases had seemed to deviate from point kinetics in the first steps after a reactivity change. After the recalculation none was significant, so this run looked for a smaller bias.

- *Method:* the fresh pin cell at 0 and ±0.64β over 0 to 5 ms, with 64 repeats of 20 000 neutrons and a per-step error of about 0.55%. One case was repeated with half the time step and one with a quarter of the neutrons (256 repeats). The acceptance test was written down at 04:44, before any run, and uses the full covariance between steps.
- *Result:* all seven comparisons pass, with p between 0.23 and 0.88. No bias from the initial state, step size or combing was found, and no code change was needed.
- *Limits:* agreement with point kinetics is shown to about ±1% at 95% confidence. Smaller effects are not excluded. No reference independent of point kinetics was used except the half-step run.
- *Launch errors:* two launches failed within seconds because of script errors.

**Two-way feedback with a stand-in heat solver** (reported 07:20). A separate finite-difference program replaced COMSOL to test the exchange: power goes out after each step, and the mean fuel temperature comes back before the next one. Each case used 8 repeats over 50 ms.

- *Heat solver alone:* mean fuel temperature 956.0 K against an analytic 955.7 K.
- *No reactivity change:* mean offset 1.3 ± 1.1%.
- *Step of +0.73β with feedback:* relative power near 49 ms is 2.60 ± 0.09 against 2.55 from point kinetics with the same thermal model. Without feedback the expected value is 3.80. The fuel reaches 1002.7 ± 1.4 K against 1002.1 K.
- *Feedback switched off:* 3.76 ± 0.15 against 3.80. Particle populations are identical to an uncoupled run.
- *Low values between 3 and 19 ms:* the feedback run lay 4.4 ± 1.5% below the reference there. That window was chosen after seeing the data, so the case was repeated; see the entry at 12:53.

**07:30, decision.** The owner approved starting COMSOL 6.2 for this test.

**COMSOL checks passed** (by 07:49). The fuel-pin model is generated by a script. Its steady temperature is within 5×10⁻⁵ K of the analytic solution, and its response to a power step is within 4.5 mK of the finite-difference reference. One exchange takes 1.3 to 2.2 s. A coupled run with one repeat and five steps completed. The full runs were queued with their acceptance test written in advance.

**09:25 to 09:31, queue restarted.** The first COMSOL queue stopped at start-up because of an error in its shell script, and a second launch failed because the script had lost its execute permission. No coupled run was lost. The third launch passed its temperature check: steady error 5×10⁻⁵ K and power-step error within 18 mK, against a limit of 50 mK.

**Two-way feedback with COMSOL 6.2** (09:30 to 10:53). OpenMC and COMSOL ran as separate processes and exchanged power and mean fuel temperature after every step. Each case used 8 repeats. All tests fixed in advance pass, one of them narrowly.

- *No reactivity change:* mean offset −1.8 ± 0.6% (t = −2.8, limit 3, p ≈ 0.03). This is the narrow one. The small difference in starting temperature between COMSOL and the initial state would act in the opposite direction. The case was repeated; see the entry at 13:48.
- *Step of +0.73β with feedback:* relative power near 49 ms is 2.72 ± 0.12 against 2.57 from point kinetics with the same thermal model and time lag, and 3.80 expected without feedback. The mean offset over the transient is −1.8 ± 1.9%. The fuel reaches 1001.4 ± 1.4 K against 1002.7 K.
- *Feedback switched off:* mean offset 1.0 ± 1.9%. Particle populations are identical to an uncoupled run.
- *COMSOL against the finite-difference program:* mean offsets differ by 0.9 ± 2.1%.
- *Cost:* a median of 1.7 s per exchange, about a quarter of the 25 minutes per case.

**Feedback case repeated with 64 repeats** (07:19 to 12:53, finite-difference program). The window from 3 to 19 ms and the acceptance limits were fixed before the runs. Both tests pass.

- *Fixed window:* −1.7 ± 1.0% from the Monte Carlo runs, with a further ±3.4% uncertainty in the point-kinetics reference (p = 0.63). With half the time step: −2.1 ± 0.9% (p = 0.54). The earlier −4.4% was not reproduced at that size.
- *Whole transient:* p = 0.38, and p = 0.11 with half the time step. The second test has little power, because 56 steps are compared using 64 repeats.
- *Limit:* both runs are about 2% low. This is within the uncertainty of the applied reactivity and the Doppler coefficient, so an effect of the coupling smaller than about 3% cannot be excluded.

**COMSOL case without reactivity change, 64 repeats** (10:56 to 13:48). The acceptance test was written before the run and counts only the new repeats. The mean offset is +0.7 ± 0.4%, against +0.1% expected from the small temperature difference and a 1.3% uncertainty from the k₀ of the initial state (p = 0.60). The test over all steps gives p = 0.95. The earlier −1.8% was a fluctuation.

**14:27, suggestion.** The owner was asked to read the README before deciding on publication.

**16:54, [prompt].**

**16:54, correction.** The statement of 13 December that the C5G7-TD data are not public was wrong. The full specification (version 1.6) is Appendix A of the open report INL/EXT-16-39723, and two open-source codes include the kinetic data. Published results were found only as figures, not as tables.

**17:52, runs queued.** Trial runs of a C5G7 case in which nothing changes came out about 10% low. The suspected cause was an imprecise k₀, so this case was placed first with a precise k₀, and the other C5G7 runs were made conditional on it.

## 23 December 2026: larger cases

**C5G7-TD, two-dimensional cases** (finished before 08:44). The references are nTRACER curves read off published figures (Ryu et al., M&C 2017) with a reading error of about 0.003 of the initial power. They are one participant's results, not the official benchmark solution. Uncertainties below are statistical and leave out up to 0.005 from k₀.

- *No change:* mean power over 3 s is 0.993 ± 0.007. The precise k₀ is 1.18652 ± 0.00003, about 80 pcm below the trial value.
- *TD0-1, rod step:* 0.1264 ± 0.0003, 0.1736 ± 0.0006 and 0.716 ± 0.005, against 0.1277, 0.1736 and 0.719, averaged over 0.1 to 1 s, 1.1 to 2 s and 2.1 to 3 s.
- *TD1-1, rod ramp to 1%:* 0.693 ± 0.004, 0.652 ± 0.004 and 0.913 ± 0.006, against 0.700, 0.655 and 0.904, over 0.2 to 1 s, 1 to 1.8 s and 2.1 to 3 s.
- *TD2-1, rod ramp to 10%:* 0.2067 ± 0.0008, 0.1707 ± 0.0006 and 0.741 ± 0.005, against 0.2071, 0.1721 and 0.752, over the same intervals.
- *TD3-4, moderator density down to 80%:* 0.1949 ± 0.0008, 0.1598 ± 0.0006 and 0.760 ± 0.006, against 0.1944, 0.1594 and 0.754, over the same intervals.
- *Verdict:* all 12 comparisons pass. The limit, fixed in advance, was the larger of 3 standard errors and 2% plus the reading error. The largest difference is 1.5%.
- *Not explained:* in TD3-4 the published McCARD curve, as read, lies up to 0.010 below this result while power recovers. nTRACER agrees with this result. Misreading of a thin line is possible.

**Full-core feedback, BEAVRS core with COMSOL 6.2** (started 08:44). The core has 193 assemblies and 1544 fuel regions, each with its own power and temperature. Two control rods are withdrawn at once at full power, which is worth 590 ± 8 pcm (0.84β) and more than the planned 0.5β to 0.8β. Power is relative to the start, averaged over 0.1 to 0.2 s and 0.2 to 0.3 s; the reference is point kinetics.

- *No change, 10 repeats:* 1.014 ± 0.009 and 0.997 ± 0.011, with 1 expected.
- *No feedback, 10 repeats:* 6.6 ± 0.4 and 9.9 ± 0.9, against 8.2 ± 0.7 and 10.3 ± 1.1.
- *Regional feedback with COMSOL, 18 repeats:* 3.11 ± 0.11 and 2.50 ± 0.07, against 2.78 ± 0.07 and 2.27 ± 0.06.
- *One core-average temperature, 8 repeats, finite-difference solver:* 3.66 ± 0.25 and 3.03 ± 0.15, against 3.56 ± 0.09 and 2.97 ± 0.07.
- *Verdict:* five of the six checks fixed in advance pass; the sixth fails, see 24 December. The regional case passes only narrowly: it lies 12% and 10% above point kinetics, or 2.5 and 2.6 standard errors with a limit of 3.
- *Possible explanation, found after seeing the results:* point kinetics assumes a fixed power shape. With the temperatures from the OpenMC run it gives 3.10 and 2.45. This explanation was replaced on 24 December.
- *Effect of feedback:* it lowers the power by a factor of about 4 between 0.2 and 0.3 s. Regional temperatures give 17 ± 5% less power than one average temperature, where 2.5% had been forecast.
- *Consistency:* regional powers add up to the total within 10⁻¹² at every step. Stored heat was checked by replaying the powers in a separate solver (0.15%), not taken from COMSOL directly.
- *Not verified:* the power shape during the transient. Coolant temperature is constant, and heat flow between pins is not modelled.

## 24 December 2026: two failed checks

**C5G7-TD case TD4-1 fails in two of four time windows.** One rod bank is inserted by a third and withdrawn again, in three dimensions. The reference is again a published nTRACER curve.

- *0.2 to 1.0 s:* 0.764 ± 0.005 against 0.757, pass.
- *1.0 to 1.9 s:* 0.388 ± 0.002 against 0.384, pass.
- *3.1 to 3.9 s:* 0.605 ± 0.004 against 0.589. The difference is 2.8% with a limit of 2.5%, fail.
- *4.1 to 4.9 s:* 0.787 ± 0.005 against 0.763. The difference is 3.2% with a limit of 2.4%, fail.
- *Point kinetics:* within 3.4% in every window, which passes. In the last window it gives 0.770, closer to nTRACER.
- *Gap in the plan:* no three-dimensional case without rod movement had been run. It was started afterwards.
- *Cause:* see the entries at 16:03 and on 25 December.

**Error bars corrected.** The analysis script had left out the uncertainty of k₀ while the rods are fully out. It adds ±0.9% in the last window, so the 3.2% difference is about 2.9 standard errors. With that error the last window would fall just inside the limit. The verdict stays *fail*, because the mistake was found after the result was known.

**Causes checked so far.** Rod depth, speed and turning point match the specification. Each step uses the rod position at its middle; using the start or the end would change the third window by at most 0.7% and the last by 0.1%. A second published result, from McCARD/G, lies within about 1% of nTRACER at 4 to 5 s, which suggests that the value obtained here is too high.

**The full-core reactivity balance fails.** With the final temperatures a static run gives +362 pcm, and the point model gives +301 pcm. The gap is about 4 standard errors with a limit of 3. The point model overestimates the temperature feedback, at 289 pcm against 228 pcm.

**Correction.** The 10% to 12% gap between OpenMC and point kinetics was first attributed to the fixed power shape. The overestimated feedback explains it better: with the static value, point kinetics gives 3.11 and 2.55 against 3.11 ± 0.11 and 2.50 ± 0.07. This comparison was made after seeing the results and is not a formal pass. In the first 0.1 s OpenMC is still about 14% below the corrected point kinetics, which is not explained.

**Three-dimensional case without rod movement** (finished 11:47, 240 repeats). Power should stay at 1 but reads 1.015, 1.012, 1.025 and 1.030 in the four windows. The last two are 2.0 and 2.2 standard errors high, with the k₀ uncertainty included. The late drift is close to the TD4-1 differences, which points to a cause shared by both runs and not to the rod movement. A k₀ about 7 pcm too low would explain it. This is not proven, and k₀ is being recalculated with a new random seed.

**Probable causes of both failures** (16:03). Six further static runs point to the static reference calculations and not to the dynamic code. This is not yet confirmed, and both checks stay marked as failed.

- *Three-dimensional k₀:* a repeat with a new random seed gives 1.165383 ± 0.000028, against 1.165229 ± 0.000038 before. They differ by 3.3 standard errors, so the first error was probably too small. With their weighted mean, point kinetics would correct the TD4-1 differences to −0.4%, 0.2%, 1.0% and 0.8%, and the drift without rod movement to within 1%. These are calculated corrections, not new transients.
- *Full core, mistake in the set-up:* two static runs, the reference with rods withdrawn and the run that sets the feedback strength, started from an unsuitable neutron distribution and had not settled after 40 batches. A new run gives a feedback of about 239 pcm for the point model, not 289, against 228 ± 8 from the static run.
- *Still unexplained:* the gap of about 14% in the first 0.1 s of the full-core case.

**Static runs repeated** (17:52).

- *Three-dimensional k₀:* five runs with different random seeds give 1.165229, 1.165383, 1.165258, 1.165516 and 1.165405. They scatter about 2.3 times more than their stated errors allow, and the reason is not known. The combined value is 1.165349 ± 0.000044, with the error taken from the scatter. The first value, used in the failed test, is about 12 pcm lower.
- *Full core:* with settled static runs the feedback at the final temperatures is 280 or 254 pcm from the point model, depending on the run that sets its strength, against 248 ± 11 pcm from the static run. They agree within 1.7 standard errors. The original check stays marked as failed, because its reference runs were at fault and were repeated afterwards.
- *Other k₀ values:* the two-dimensional C5G7 and BEAVRS values come from one seed each, so their errors may also be too small. With errors 2.3 times larger, the two-dimensional comparisons still pass.

## 25 December 2026: three-dimensional case repeated

**TD4-1 passes in the second test** (finished 11:40). The new runs used the combined k₀, a settled initial state and new random seeds, 480 repeats in total. The limits were written before the last k₀ results and are stricter than the first.

- *Against nTRACER:* differences of −0.7%, −0.2%, −0.2% and −0.4% in the four windows, with limits between 2.4% and 2.8%. The first test gave 1.0%, 1.2%, 2.8% and 3.2%.
- *No rod movement:* 0.999, 0.994, 0.988, 0.999 and 0.996 in successive seconds, each within about one standard error of 1.
- *Point kinetics with four rod depths:* within 5% in every window, with a limit of 10%.
- *Conclusion:* the likely cause of the first failure is a k₀ about 10 pcm too low. Correcting only k₀ in the first runs, by calculation, brings them within 0.7% of nTRACER.
- *Not fully separated:* the second test also used a new initial state and, by mistake, 2000 neutrons per step instead of 200. The rerun alone therefore does not show which change removed the difference.
- *Limits:* the k₀ uncertainty alone is worth about 1% in power after 4 s, so agreement better than 1% to 2% cannot be shown.
- *Data terms:* the NEA release conditions limit the C5G7-TD data to participants and ask to be informed before results are published. The specification tables and digitised curves are not included here.

**Advice from this work.** Take k₀ from several independent random seeds and use their scatter as its error. In the three-dimensional C5G7 case a single run understated its error by a factor of about 2.3, for a reason that is not known.

## 28 December 2026: early gap in the full-core case

**11:27, decision.** The owner chose to find the cause of the 14% early gap before release. The first hypothesis is that precursors keep their initial distribution while the withdrawn rods are on one side of the core, so point kinetics responds too fast. A uniform change of the same size is the control: the gap should disappear there if this is right.

**First analysis, from the existing runs** (before 11:45). The predictions for the new runs were written at 11:45, before they started.

- *Not caused by feedback:* power is below point kinetics in the first 0.1 s in all three rod-withdrawal cases, including the one without feedback.
- *Larger than reported:* with the settled static runs as reference, the gap is 28 ± 7% without feedback, 18 ± 3% with regional feedback and 16 ± 10% with an average temperature. These errors leave out the uncertainty of the static values; 10 pcm changes point kinetics by about 8%.
- *Power shape:* the shift towards the withdrawn rods is 38% complete after the first 5 ms. Point kinetics assumes the full shift at once.
- *Flaw in the set-up:* all runs share one initial state that is slightly tilted away from the withdrawn rods. It is estimated to explain 1% to 2%.

**Control case passed.** A uniform change of the same size, 590 pcm, with 48 repeats gives −3 ± 4% against point kinetics in the first 0.02 s and 2 ± 9% in the first 0.1 s. The rod withdrawal gives −22 ± 5% and −28 ± 9%. This points to a spatial effect of the one-sided withdrawal and not to a code error. Two of the three conditions fixed in advance still needed a longer rod-withdrawal run and an independent model with a changing power shape.

**Longer runs and first independent model** (reported about 21:30). The reference now uses k from four random seeds, and each case has 48 repeats.

- *Uniform change:* 3 ± 2%, −4 ± 3% and 0 ± 5% against point kinetics over the first 0.005, 0.02 and 0.1 s.
- *Rod withdrawal without feedback:* −15 ± 2%, −20 ± 3% and −25 ± 5%. The 14% first reported was too small.
- *Independent model:* a fission-matrix model with one region per assembly gives a gap of about 16% of the 25% in the first 0.1 s. It passes the formal test at 2.3 and 1.9 standard errors. The first evaluation reported a failure because of an analysis error that set the model uncertainty to zero, and that error was corrected after the failure was seen. This pass is therefore weak evidence.
- *Disagreement:* the power shift in this model is too fast in the first 5 ms. Regions that are too large are the suspected reason, and smaller ones were tested next.

## 29 December 2026: cause of the early gap

**Main cause found: a real spatial effect.** The delayed neutrons that drive the first moments still start from the old power shape. With two rods withdrawn on one side, those places count for only about 75% of what point kinetics assumes. The core is close to prompt critical, so the power jump is clearly lower.

- *Same reactivity without a change of shape:* −0.3 ± 5.2% against point kinetics over the first 0.1 s.
- *Rods withdrawn, 48 repeats:* −24.9 ± 4.5%.
- *Independent model with smaller regions, built from static runs only:* −22.4%.
- *Feedback cases:* the independent model was run only without feedback, so applying the same cause to them is an inference.
- *Four times more neutrons, or half the time step:* no effect seen. The errors of 6% to 7% are too large to confirm the predicted limits of 2% to 3%, but neither can explain the gap.

**Not explained.** The share of power on the rod side is 0.010 to 0.015 lower than in the independent model. This fails the limit set in advance, at 3.2 standard errors against 2.5. It may come from simplifications in the model, which has not been tested.

**Correction to the full-core results of 23 December.** The check without feedback passed only because the rod worth was too low. With settled static runs it would fail: power is 34% below point kinetics between 0.1 and 0.2 s, or 3.6 standard errors. The independent model agrees with those runs within 1.5 standard errors.

**13:15, [prompt].**

**13:24, publication.** The fork was made public with the code and the verification files, and the README became its front page. Nothing was proposed or posted to the OpenMC project.
