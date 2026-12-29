# TD4-1: windows and reference details, fixed before any TD4-1 result existed

Rules 2-4 of ACCEPTANCE_H.md apply unchanged. Windows (they avoid the kinks at 2 and 4 s and
2.0-3.0 s, where the published TD4-1 curve is hidden under other curves):
0.2-1.0, 1.0-1.9, 3.1-3.9, 4.1-4.9 s; published points at the 0.1 s marks inside each window
(ends included). For t <= 2 s the visible curve is that of TD4-5, whose bank-1 motion is the same.
Point kinetics: static k with bank 1 inserted by 1/6 and 1/3; worth between them interpolated as
a x^2 + b x^3 (x = inserted fraction), which is an assumption. Limit 10 % in each window.
