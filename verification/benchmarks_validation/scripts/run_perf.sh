#!/bin/bash
# ASV performance comparison develop vs dynamic-mc (existing envs), alternating order
# Usage: run_perf.sh FIRST_REP LAST_REP
B=$OPENMC_TD_ROOT/benchmarks_validation; cd $B/perf
export OPENMC_CROSS_SECTIONS=$OPENMC_DATA/endfb-viii.0-hdf5/cross_sections.xml
A=$ASV_VENV/bin/asv
SEL="(InfiniteMediumEigenvalue|NestedSpheres|RectLattices|HexLattices|ManyCells|MeshTallyRegular|BEAVRS|Jetson2dRandomRay)\."
declare -A H=([openmc-develop]=18473d279cd4a4547875e22e801ac75201100911 [openmc-td]=7ee136d134b37eedc8222b8f4520b2b80c0a0eb4)
for rep in $(seq ${1:-1} ${2:-3}); do
  if (( rep % 2 )); then order="openmc-develop openmc-td"; else order="openmc-td openmc-develop"; fi
  $A machine --yes --machine ws_rep$rep > /dev/null 2>&1
  for env in $order; do
    echo "== rep $rep $env $(date)"
    PATH=$(conda info --base)/envs/$env/bin:$PATH $A run -E existing:$(conda info --base)/envs/$env/bin/python \
      --set-commit-hash ${H[$env]} --machine ws_rep$rep -b "$SEL" 2>&1 | grep -E "failed|Setting up|Error" 
  done
done
echo PERF_DONE
