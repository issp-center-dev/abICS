# Use an external relaxation script

[日本語](README.ja.md) · [Beginner tutorial](../README.md)

Use this example to connect a calculator through files. The main tutorial
uses SevenNet-Omni directly in abICS. Here `type = "user"` lets an external Orb script
supply the energy and relaxed structure between two calls to `abics_mlref`.

Start in a **fresh copy of the parent tutorial directory**, alongside
`calc_DOI.py` and `MgAl2O4.vasp`. Follow the installation and ænet build
instructions in the beginner guide, substituting `requirements-torchsim.txt`
for `requirements-sevennet.txt` as shown below. Set the three ænet paths in
`standalone/input.toml`. Keep using this file for all stages below.
Download the weights once and set `ORB_WEIGHTS_PATH` to the path printed
after the model name. Use a path visible to the compute job.

```sh
python -m pip install -r requirements-torchsim.txt
abics_download_model orb orb-v3-conservative-20-omat
export ORB_WEIGHTS_PATH=/absolute/path/to/the/downloaded/file
export OMP_NUM_THREADS=1
export TORCHDYNAMO_DISABLE=1
abics_gen_aenet_input standalone/input.toml
```

For each cycle, first prepare the configurations and `rundirs.txt`.

```sh
mpiexec -n 8 abics_mlref standalone/input.toml
```

Choose **one** of the following ways to process the listed directories.
TorchSim handles batches on one GPU.

```sh
python standalone/run_umlp_torchsim.py --batch-size 8
```

Alternatively, use ASE on the CPU, one directory at a time.

```sh
while IFS= read -r directory; do
    python standalone/run_umlp_ase.py "$directory" || exit 1
done < rundirs.txt
```

The scripts preserve the starting `structure.vasp` as `structure_norel.vasp`.
On success they write the relaxed `structure.vasp` in the same atom order
and the total energy in eV to `energy.dat`. A custom script must supply the
same outputs. Check units, species coverage and stress support if you change
the calculator. The examples reject existing results. For a failed relaxation
inspect `torchsim_relaxation.json` or `ase_relaxation.json` before retrying in
a fresh copy. Only proceed once all reference calculations have succeeded.

```sh
mpiexec -n 8 abics_mlref standalone/input.toml
abics_train standalone/input.toml
mpiexec -n 8 abics_sampling standalone/input.toml
```

Repeat from the preparation step for a second cycle. Read `MC0/DOI.dat` and
`MC1/DOI.dat` as described in the beginner guide.
