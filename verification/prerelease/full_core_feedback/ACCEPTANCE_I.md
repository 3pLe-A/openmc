# Test I, full-core feedback (BEAVRS): acceptance test, fixed before the production runs

Core: BEAVRS, 193 assemblies, continuous energy, ENDF/B-VII.1; 3411 MW; 1544 regions
(assembly x 8 layers). Start: bank D fully in, steady fuel temperatures at full power, coolant
uniform and constant (566.5 K). Transient: two bank-D rods on one side withdrawn at t = 0,
0-0.3 s, 32 steps. Errors come from the spread between replicas only.

1. Region powers add up to the driver's total fission rate at every step: relative difference < 1e-10.
2. Null (rods stay in, COMSOL feedback on): core power in 0-0.1, 0.1-0.2, 0.2-0.3 s equals 1 within 3 standard errors.
3. Feedback off: windows 0.1-0.2 and 0.2-0.3 s agree with point kinetics (static k before / after
   withdrawal) within 3 combined errors (replica spread + propagated static k error) or 10 %.
4. Spatial feedback (COMSOL): the same two windows agree with point kinetics + regional pin
   model within 3 combined errors or 10 %; the power is below the feedback-off case by > 3 errors.
5. Reactivity balance: k with the final mean temperature field (static run) against
   rod worth + Doppler of the point model, within 3 combined errors.
6. Energy balance of the thermal side: heat produced = heat stored + heat to coolant, within 1 %.
7. Spatial against core-average temperature: reported with its error. The expected difference in total power
   (~2.5 %) is smaller than the expected error (~5 %), so NO pass/fail is attached to it.

Not verified by this test: the exact power shape during the transient (no independent
time-dependent reference exists here), coolant feedback, conduction between channels.
Point kinetics has no delayed shape change.
