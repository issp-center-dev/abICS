# Spinel with 192 cations on one GPU

[日本語](README.ja.md) · [Beginner tutorial](../README.md)

Run one active-learning cycle on a 2 × 2 × 2 supercell of MgAl₂O₄
(64 Mg, 128 Al and 256 O). SevenNet-Omni relaxes **300 configurations per
reference step**. TorchSim processes **four structures at a time** on one
GPU, using cuEquivariance to accelerate SevenNet. ænet learns to predict
the relaxed energy from the cation arrangement on the fixed lattice.
The supplied run relaxes **600 structures in total**, 300 for training
and 300 to evaluate the trained model.

## Prepare a fresh working directory

Follow Sections 1–3 of the [beginner tutorial](../README.md) to install
abICS and SevenNet, copy the **whole** `active_learning_umlp` directory to
a new location and build serial ænet. Skip any steps you have already
completed. Run the commands below from the new copy, alongside
`calc_DOI.py` and `MgAl2O4.vasp`. Keep this run separate from the smaller
example because both write to `AL0`, `MC0` and other shared filenames.

In the tutorial's Python 3.12 environment with CUDA 12 PyTorch, install
TorchSim and cuEquivariance. Build the MPI trainer in a second directory
so you also have the serial programs for data generation and prediction.

```sh
python -m pip install -r requirements-torchsim-base.txt 'sevenn[cueq12]==0.13.0'
cmake -S ../aenet -B ../aenet/build-mpi -DBUILD_AENET=ON -DUSE_MPI=ON -DCMAKE_Fortran_COMPILER=gfortran
cmake --build ../aenet/build-mpi --target train.x --parallel 8
realpath ../aenet
```

In [spinel192/input.toml](input.toml), replace all three occurrences of
`/path/to/aenet` with the printed path. Check that the filenames match
your installation. This example uses `predict.x_serial`, `generate.x_serial`
and `train.x_mpi`. Adapt the MPI launcher for both training and sampling
if needed (see [Slurm](../docs/reference.md#slurm)). Prepare the model
once on a machine with internet access and storage shared with the GPU node.

```sh
abics_download_model spinel192/input.toml
```

## Run and inspect the results

Request **15 CPU slots and one NVIDIA GPU**. Activate the same environment
and run the driver once from the working directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TORCHDYNAMO_DISABLE=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
abics_al spinel192/input.toml
```

1. **AL0** generates 15 × 20 random configurations. A 0.01 Å perturbation
   allows symmetry breaking. FIRE and then L-BFGS relax the atoms and cell.
   The driver generates the ænet inputs and trains the first model.
2. **MC0** uses that model for replica-exchange Monte Carlo at 400–1,900 K
   with 6,400 steps per replica. The second column of `MC0/DOI.dat` gives
   the mean fraction of the 64 tetrahedral sites occupied by Al.
3. **AL1** evaluates 20 configurations per replica from MC0 because
   `evaluate_final_model = true`. Read the `all` row of `AL1/convergence.dat`
   for the prediction error in eV per cell. Multiply the RMSE by 1,000/192
   to get meV per cation.

To train on AL0 and AL1 together, increase `[al] max_iterations` to 2
and rerun the driver. Keep the reference model and relaxation settings
fixed. One cycle cannot establish convergence. Check that the DOI
stabilizes across cycles, then [check sampling convergence](../docs/reference.md#check-sampling-convergence)
with longer runs using the same model. For this example, copy
`spinel192/input.toml` as `input.toml` for that check and use 15 MPI ranks. The sampling seed
is already set in the file.

## Choosing the batch size

The following measurements cover **only AL1**, including startup and file
I/O, on the same 300 configurations on an NVIDIA RTX 6000 Ada GPU.
Each setting was timed once with PyTorch 2.8.0+cu126, TorchSim 0.6.0
and SevenNet 0.13.0. The same configurations were replayed for each
accelerator. The largest difference in relaxed energy relative to FlashTP
was 0.025 meV per cation or less.

| Accelerator | Batch size | Wall time | Peak GPU memory |
|---|---:|---:|---:|
| cuEquivariance 0.9.1 | 4 | 12 min 13 s | 11.0 GiB |
| cuEquivariance 0.9.1 | 8 | 12 min 36 s | 20.5 GiB |
| OpenEquivariance 0.6.8 | 4 | 13 min 09 s | 10.3 GiB |
| FlashTP 0.1.0 | 2 | 22 min 15 s | 5.6 GiB |

Batch 4 took about the same time as batch 8 with cuEquivariance and
used about half the memory. If GPU memory is tight, reduce `[mlref.batch] size`
to 2. Leave `[mlref] ndata` at 20 to keep the same number of references.
