#!/bin/bash
# Run the same ICSBEP list with develop and dynamic-mc builds using
# openmc-dev/validation's openmc-run-benchmarks (fixed 150 batches, no trigger extension)
source $(conda info --base)/etc/profile.d/conda.sh
export OPENMC_CROSS_SECTIONS=$OPENMC_DATA/endfb-viii.0-hdf5/cross_sections.xml
B=$OPENMC_TD_ROOT/benchmarks_validation
for env in openmc-develop openmc-td; do
  conda activate $env
  pip install -q --no-deps -e $B/validation
  W=$B/nonreg_eig/$env; rm -rf $W; mkdir -p $W; cp -r $B/benchmarks $W/benchmarks
  cd $W
  echo "== $env $(which openmc) $(date)"
  /usr/bin/time -v openmc-run-benchmarks -l $B/scripts/nonreg_list -p 20000 -b 150 -i 50 -m 150 -t 1e-9 --threads 24 2>&1
  conda deactivate
done
echo NONREG_EIG_DONE
