#!/bin/sh

export OMP_NUM_THREADS=1

set -e

rm -f kTs.npy
rm -rf 0 1 baseinput

abics_download_model input.toml
mpiexec -np 2 --oversubscribe abics_sampling input.toml
mv observer_energy.dat sampling_observer_energy.dat
mpiexec -np 2 --oversubscribe abics_postproc input.toml

python3 ./check.py
