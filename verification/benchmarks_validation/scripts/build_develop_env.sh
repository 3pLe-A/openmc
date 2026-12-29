#!/bin/bash
set -e
source $(conda info --base)/etc/profile.d/conda.sh
if ! conda env list | grep -q '^openmc-develop '; then
  conda create -y -q --clone openmc-td -n openmc-develop
fi
cd $OPENMC_SRC
[ -d $OPENMC_DEVELOP ] || git worktree add --detach $OPENMC_DEVELOP 18473d279cd4a4547875e22e801ac75201100911
conda activate openmc-develop
cd $OPENMC_DEVELOP
git log --oneline -1
mkdir -p build && cd build
if [ ! -f CMakeCache.txt ]; then
  CC=mpicc CXX=mpicxx cmake .. -DCMAKE_BUILD_TYPE=Release \
    -DOPENMC_USE_MPI=on -DOPENMC_USE_DAGMC=on -DHDF5_PREFER_PARALLEL=on \
    -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -DCMAKE_INSTALL_PREFIX=$CONDA_PREFIX
fi
make -j20
make install
cd .. && pip install --no-deps --no-build-isolation -e . -q
python -c "import openmc,openmc.lib; print(openmc.__file__, openmc.lib._dll._name)"
which openmc
echo BUILD_DEVELOP_OK
