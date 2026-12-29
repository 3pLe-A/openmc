#!/bin/bash
# 1-thread rerun of 3 cases with both builds: removes OpenMP reduction-order effects
source $(conda info --base)/etc/profile.d/conda.sh
export OPENMC_CROSS_SECTIONS=$OPENMC_DATA/endfb-viii.0-hdf5/cross_sections.xml
B=$OPENMC_TD_ROOT/benchmarks_validation
for env in openmc-develop openmc-td; do
  conda activate $env
  for b in icsbep/heu-met-fast-001/openmc/case-1 icsbep/pu-met-fast-001/openmc icsbep/heu-sol-therm-001/openmc/case-1; do
    src=$B/nonreg_eig/$env/benchmarks/$b; dst=$B/nonreg_eig/1thread/$env/benchmarks/$b
    mkdir -p $dst; cp $src/*.xml $dst/; cd $dst; rm -f statepoint*.h5
    /usr/bin/time -f "$env $b %e s" openmc -s 1 > out.txt 2>&1; tail -1 out.txt
  done
  conda deactivate
done
echo NONREG_1T_DONE
