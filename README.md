# OpenMC dynamic-mc: a proposed time-dependent mode (research prototype)

> **Status: research prototype.** The code was written by an AI assistant and has not yet been reviewed line by line by a person. Do not use it for design or safety work. Please read the [known limitations](#known-limitations) first. Independent recalculations and suggestions are [very welcome](#recalculations-and-suggestions-are-welcome).

This fork of [OpenMC](https://github.com/openmc-dev/openmc) explores direct time-dependent Monte Carlo with delayed neutron precursors. It is a proposition for discussion that can be improved. It is not an official OpenMC feature, is not production-ready, and is not endorsed by the OpenMC developers or by the authors credited below.

## What it does

1. An eigenvalue run writes an equilibrium population of neutrons and precursors to `initial_condition.h5`.
2. A fixed-source run advances that population through a user-supplied list of times, with forced precursor decay and separate combing of neutrons and precursors at each time.
3. `openmc.lib.run_dynamic(before_step=..., after_step=...)` allows materials, densities, temperatures or geometry to change between steps.
4. Each batch is one independent repeat of the whole transient, so the reported uncertainties include the correlation between time steps.

The base is OpenMC develop commit `18473d279`. The original branch has four commits: core, transport hooks, Python API and tests. A fifth fixes the analog fission tallies, and a sixth clarifies the documentation of `DynamicResults.times`.

Reports, notebooks, scripts and small result files are in [`verification/`](verification/README.md); start with [`PRERELEASE_TESTS.md`](verification/PRERELEASE_TESTS.md). OpenMC itself is documented at https://docs.openmc.org, and its original README is kept as [`README-OpenMC.md`](README-OpenMC.md).

## Known limitations

- The nuclide inventory is fixed during a transient. Precursors do not move, so flowing fuel is not modelled.
- Practical range: microseconds to about one second. The pin-cell example (30 ms, 10 repeats) took about 9 minutes on a 24-thread workstation; linear extrapolation gives about 5 hours for 1 s.
- An interrupted transient restarts from the beginning, because there is no checkpoint.
- Spatial tallies are finalised only at the end of a repeat. Total power is available after every step, and regional power can be read from the running tallies, as in the full-core test.
- A multigroup material swapped in during a run must already fill a cell at start-up.
- Event-based transport and the shared secondary bank are not supported.
- The k used to divide ν must be much more precise than the reactivity studied. An error of about 20 pcm acts as a false reactivity of that size.
- In the pin-cell feedback test, agreement with point kinetics is limited to about 3% by the uncertainty of the reference.
- C5G7-TD has been compared only with curves read off published figures. The official averaged solution has not been used.
- k₀ from a single run can have an error well above the stated one. The first three-dimensional C5G7-TD test probably failed for this reason and passed when repeated with k₀ from five seeds.
- After a one-sided rod withdrawal in the full core, point kinetics is not a suitable reference: early power is about 25% lower without feedback, because delayed neutrons still start from the old power shape.
- In that case the share of power on the rod side is 0.010 to 0.015 lower than in an independent model. This failed the limit set in advance and is not explained. A small error in this code cannot be excluded.
- Full-core feedback has no exact reference. Its reactivity balance failed as first run, because two static reference runs had not settled. Coolant feedback is not included.

## Recalculations and suggestions are welcome

This prototype was tested by one person with one AI assistant on one workstation. It needs independent checks, and you are warmly invited to help. A result that disagrees with the ones here is as useful as one that agrees.

**Recalculations that would help most**

- The full-core case with two rods withdrawn on one side, compared with another space-dependent kinetics code. The small difference in the power tilt is still unexplained.
- The C5G7-TD cases, compared with the official averaged solution or with your own transport code.
- k₀ of the three-dimensional C5G7-TD case from several random seeds. A single run understated its error here by a factor of about 2.3, for an unknown reason.
- Cases not tried here: coolant feedback, other reactor types, longer transients, other nuclear data.

**Suggestions that would help most**

- Better population control or variance reduction, such as branchless collisions.
- The design of the user interface, the precursor bank and the initial-state file.
- Errors in the method, the code or the statistics.

Please open an issue on this fork and include the commit, the nuclear data library, the input files, the random seeds, the number of repeats and how the uncertainty was calculated. Pull requests are welcome too. Please do not report problems with this prototype to the OpenMC developers, unless they also occur in the official version.

## Credits

**Work that motivated this prototype.** J. Romero-Barrientos, F. Molina, M. Zambra and F. López-Usquiano, "OpenMC(TD): Current status and next development stages", EPJ Web of Conferences 302, 12001 (2024), https://doi.org/10.1051/epjconf/202430212001. They developed an earlier time-dependent version of OpenMC. No OpenMC(TD) source code was used here, and the methods differ: OpenMC(TD) samples individual precursor nuclides, whereas this prototype uses the delayed groups in the OpenMC data.

**Method.** B. L. Sjenitzer and J. E. Hoogenboom, "Dynamic Monte Carlo Method for Nuclear Reactor Kinetics Calculations", Nuclear Science and Engineering 175, 94-107 (2013). One difference: the emission time is sampled from the truncated exponential of each precursor's own group, not uniformly over the step.

**Population control.** I. Variansyah and R. G. McClarren, "Analysis of Population Control Techniques for Time-Dependent and Eigenvalue Monte Carlo Neutron Transport Calculations", Nuclear Science and Engineering 196 (2022).

**Design and foundations in OpenMC.** The design follows openmc-dev/openmc issue 2897. The code builds on delayed emission times and combing (PRs 2898 and 2992). OpenMC is distributed under the MIT licence; its copyright notice is retained.

**Benchmarks.** C5G7-TD: V. F. Boyarinov, P. A. Fomichenko, J. Hou, K. Ivanov, A. Aures, W. Zwermann and K. Velkov, "Deterministic Time-Dependent Neutron Transport Benchmark without Spatial Homogenization", OECD/NEA, version 1.6 (2016), as printed in Appendix A of INL/EXT-16-39723. The nTRACER results used for comparison are from M. Ryu et al., M&C 2017, and were read off the published figures. The comparison is unofficial and is not endorsed by the OECD/NEA. The specification tables are not included in this repository. The full core is the BEAVRS benchmark of the MIT Computational Reactor Physics Group.

**AI assistance.** The code, tests and notes were written by Claude Code (Anthropic; Claude Opus 5.5 and 5.6) under the direction of the repository owner. Treat the code as unreviewed until the owner states otherwise.

## Development history

The dated record of suggestions, tests, mistakes and fixes is in [HISTORY.md](HISTORY.md). Prompts are marked there but not quoted.
