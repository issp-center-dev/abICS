#!/bin/sh
set -eu
export OMP_NUM_THREADS=1

# Exercise the same spinel system and energy checks as the MACE solver.
fixture=$(cd ../sampling_mace && pwd)
run_dir=$(mktemp -d)
trap 'rm -rf "$run_dir"' EXIT
cd "$run_dir"
sed "s/^type = 'mace'$/type = 'orb'/" "$fixture/input.toml" > input.toml
grep -q "^type = 'orb'" input.toml
python -m abics.scripts.download_model input.toml
mpiexec -np 2 --oversubscribe python -m abics.scripts.main input.toml
python "$fixture/check.py"
python "$fixture/../check_mlref_mlip.py"
