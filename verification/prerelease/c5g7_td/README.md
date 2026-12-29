# C5G7-TD benchmark: how to repeat it

Results are in `../../PRERELEASE_TESTS.md`, section H, and in `H_c5g7_td.ipynb`. The first run of the 3D case TD4-1 **failed**
and is kept beside the second run, which passed.

## What is not included

- **The benchmark data** (cross sections, velocities, delayed-neutron data). They are printed in Appendix A (specification v1.6)
  of INL/EXT-16-39723, https://www.osti.gov/biblio/1364489. The OECD/NEA benchmark page is https://oecd-nea.org/c5g7-td;
  the NEA has its own conditions for data that it hands out. Please read them before you share data.
- **The reference curves.** The nTRACER points were read off the figures of Ryu et al., M&C 2017. Only averages over the
  comparison windows are given here. They are one participant's results, not the official solution (NEA package USCD1246).

The `sha256` values in the stamp files belong to the original files. Public copies with neutral paths can differ.

## Making the data file

`c5g7.py` reads `data_v16.json` from this folder, or the file named in `C5G7TD_DATA`:

```
{"spec": {
  "uo2": {"total": [7], "absorption": [7], "scatter": [7 x 7], "fission": [7], "nu": [7], "chi": [7]},
  "mox43", "mox7", "mox87", "fc": same keys;  "gt", "mod", "cr": without fission, nu and chi,
  "beta": [8 groups x 4 fuels], "lam": [8 x 4], "chi_d": [4 fuels x 3 energy groups x 8],
  "v": {"uo2": [7], "mox43": [7], ... one entry per material}
}}
```

Fuels are in the order uo2, mox43, mox7, mox87. Scattering is `[from group][to group]`. Cross sections are in 1/cm,
velocities in cm/s and decay constants in 1/s.

## Running

1. `python refs_static.py 2d` (static states), then `python td2d.py run TD0-1 200 2000 2 120`; likewise TD1-1, TD2-1, TD3-4,
   and `null` with `1 120`.
2. 3D: `python refs_static.py 3d`, `python diag_static3d.py`, `python confirm_k0.py`, `python combine_k0.py`,
   `python td3d_rerun.py ic`, then `python td3d_rerun.py null 120` and `python td3d_rerun.py td4 120`.
3. `python analyze_h.py`. The 3D analysis scripts also need the reference curve files, which you have to make yourself.

The whole set takes about two days on 24 threads. **Take k0 from several independent seeds:** our first 3D value was
10 pcm too low, and that alone made the first TD4-1 run miss its limit.
