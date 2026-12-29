# TD4-1 diagnosis: predictions written before looking (24 Dec 2026)
Known: OpenMC - nTRACER = +2.8 % (3.1-3.9 s), +3.2 % (4.1-4.9 s); +1 % before 2 s. Limits stay as stamped.
0. 3D null. Setup / initial-condition fault: windows 3.1-3.9 and 4.1-4.9 s are +2 to +3 % (>3 errors). No fault: 1 within 3 errors.
1. k0. A wrong k0 is a constant reactivity error over the whole run, also with rods out. Suspicion: the k0 error in
   analyze_td4.py forces zero reactivity at zero insertion and so is too small. Prediction: a constant 1-sigma offset gives
   0.5-1 % at 3-5 s, growing with time; 3 % would need 3-6 sigma, so k0 alone does not explain it. Null would show the same sign.
2. Rod position. Code uses the middle of the step, so no first-order timing error. A start/end convention would be 12.5 ms:
   about 0.7 % at 3.1-3.9 s, < 0.3 % at 4.1-4.9 s: cannot explain the last window. A wrong depth, speed or height would show
   first at 2 s, where agreement is +1.9 %; wrong if inserted fraction, turn or heights differ from the specification.
3. Step size: only if 1 and 2 do not explain it. Prediction: change < 0.5 %.
4. Second source (EPJ-N 2024, Fig. 8). If nTRACER is low, McCARD/G lies above nTRACER by 1-3 % after 3 s; if OpenMC is high, both agree within 1 %.
5. Point kinetics with worth measured at more depths. Prediction: MC/PK moves by < 2 % at 1-3 s and < 1 % after 4 s.
Full core, 289 against 228 pcm: (a) temperature interpolation between library points: k is linear in T between
   them, not in sqrt(T): prediction 5-15 % of the Doppler term; (b) power^2 weighting: prediction power^1 is nearer.
