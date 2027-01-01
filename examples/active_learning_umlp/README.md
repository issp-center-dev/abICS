# Learn abICS with a machine-learning potential

[日本語](README.ja.md)

How does the arrangement of Mg and Al atoms in MgAl<sub>2</sub>O<sub>4</sub>
spinel change with temperature? You will calculate the **degree of inversion
(DOI)**, the fraction of the eight Mg sites in normal spinel occupied by Al.
For example, two Al atoms on those sites give a DOI of 2/8 = 0.25.
You will compare two predictions of this curve from 600 to 2,000 K.

You will use two models. **SevenNet-Omni**, a pretrained universal machine-learning
potential, lets atoms and the cell move toward a low-energy structure
("relaxation") and calculates its energy. Using these data, **ænet** learns an
**on-lattice model** that predicts the **relaxed energy** from the atomic
arrangement on a fixed lattice. abICS uses that model to sample arrangements
at different temperatures using Monte Carlo, without repeating structure
relaxation at every trial move. Here, Monte Carlo sampling means repeatedly
trying swaps of Mg and Al on lattice sites to find how their arrangements
vary with temperature.

This guide uses **Linux, one NVIDIA GPU, eight CPU slots and Python 3.12**.
ASE (Atomic Simulation Environment) relaxes one structure at a time.
The [detailed reference](docs/reference.md) covers CPU execution, other
potentials and optional GPU acceleration with TorchSim.

For a larger cell, see the [192-cation spinel example](spinel192/README.md)
with TorchSim, cuEquivariance and 300 configurations per reference step.

## 1. Prepare your computer

You need Git, MPI (to run eight sampling processes), CMake, a Fortran compiler,
and BLAS/LAPACK libraries (to build ænet). On Ubuntu, run the following command.

```sh
sudo apt install git cmake build-essential gfortran libblas-dev liblapack-dev openmpi-bin libopenmpi-dev
```

On a shared cluster, these tools may already be provided. Load the site's MPI
and compiler environment instead. Run the calculations inside an allocation
with **eight CPU tasks and one GPU**. The [cluster notes](docs/reference.md#slurm)
give a Slurm example.

The commands below use conda. If you do not have it, install
[Miniforge](https://github.com/conda-forge/miniforge#install) first.

## 2. Install abICS and copy the tutorial to a working directory

The commands below use **PyTorch 2.8.0 with CUDA 12.6 (`cu126`)**, the build
used for this tutorial's validation. Check the **v2.8.0** section of the
[official PyTorch installation instructions](https://pytorch.org/get-started/previous-versions/)
and [NVIDIA's CUDA compatibility guide](https://docs.nvidia.com/deploy/cuda-compatibility/minor-version-compatibility.html)
to choose a build compatible with your GPU and driver, and adjust `--index-url`
if needed. Keep `torch==2.8.0` to match the supplied requirements. Changing the
PyTorch version also requires checking compatibility with the other packages.

Start in the local abICS checkout containing this guide. If you need a copy,
[download the repository](https://github.com/issp-center-dev/abICS) at the
same revision as this guide and open a terminal in its top-level directory.
Use a fresh destination for the working copy, here `~/abics-work/spinel`.

```sh
abics_src="$PWD"
conda create -n abics_spinel python=3.12
conda activate abics_spinel
python -m pip install "$abics_src"
mkdir -p ~/abics-work
cp -r "$abics_src/examples/active_learning_umlp" ~/abics-work/spinel
cd ~/abics-work/spinel
python -m pip install 'torch==2.8.0' --index-url https://download.pytorch.org/whl/cu126
python -m pip install -r requirements-sevennet.txt
```

Keep this environment active. Run all remaining commands from the copied
working directory (`~/abics-work/spinel`). The `abics_src` variable holds the
full path to your local abICS repository. The command `python -m pip install "$abics_src"`
installs abICS from there. Input edits and calculation results go into the
working copy. The [package guide](docs/reference.md#optional-packages)
lists the options for running several structures at once.

## 3. Build ænet

Of the three ænet programs, `generate` prepares data for training, `train`
fits the model, and `predict` evaluates its energies during sampling.
From the working directory, download ænet into `../aenet`
(`~/abics-work/aenet` with the paths above)
and compile these programs with CMake.

```sh
git clone https://github.com/atomisticnet/aenet.git ../aenet
git -C ../aenet checkout --detach 8f35990f5e3dd6cb296b953448cb11694d0cff3d
cmake -S ../aenet -B ../aenet/build -DBUILD_AENET=ON -DUSE_MPI=OFF -DCMAKE_Fortran_COMPILER=gfortran
cmake --build ../aenet/build --target main --parallel 8
```

The checkout selects the tested ænet 2.0.5 commit.

If ænet is already installed, you can use that installation instead.
Print the full path to the programs built in `build/bin`.

```sh
realpath ../aenet/build/bin
```

Copy the printed path for the next step. For other compilers or build errors,
see the [ænet installation instructions](https://github.com/atomisticnet/aenet#installation).

## 4. Set the ænet paths and download SevenNet-Omni

Open `input.toml` in a text editor. Replace the three existing executable paths
shown below. Use the full path printed above in place of `/your/path/aenet/build/bin`.

```toml
[sampling.solver]
path = '/your/path/aenet/build/bin/predict.x_serial'

[train.exe_command]
generate = '/your/path/aenet/build/bin/generate.x_serial'
train = '/your/path/aenet/build/bin/train.x_serial'
```

Edit the values in the existing sections. Leave the other settings as supplied.
Run this command once with internet access, for example on a login node.

```sh
abics_download_model input.toml
```

It reads the model name from `[mlref.solver]` and prints the path to the cached
SevenNet-Omni weights. The compute job needs access to this file. If the cache is not
shared, see [using a local checkpoint](docs/reference.md#local-checkpoint).
The calculation itself can run offline. SevenNet-Omni has several prediction modes.
Keep `modal = "mpa"` so all reference energies use the same mode.

## 5. Run two learning cycles

In your GPU allocation, activate the same environment and return to the working
directory. Check that the following command prints `True`.

```sh
python -c 'import torch; print(torch.cuda.is_available())'
```

**Keep the reference model and relaxation settings consistent across cycles**
so the training energies are comparable. Leave `ALloop.progress` and the
files in `AL0/`, `MC0/` and later run directories untouched.

Start **one** driver process. It launches MPI sampling itself.

```sh
export OMP_NUM_THREADS=1
abics_al input.toml
```

You can continue if SevenNet reports that no tensor product accelerator is enabled.
During cell relaxation SciPy may print `logm result may be inaccurate`. In
our run the estimated errors were around 10⁻¹³ and all relaxations converged.

The driver runs these three stages twice, as requested by
`max_iterations = 2` in `[al]`.

| Stage | First cycle | Second cycle |
| --- | --- | --- |
| Reference | SevenNet-Omni relaxes 40 random Mg/Al arrangements in `AL0/`. | SevenNet-Omni relaxes 40 arrangements selected from the first sampling run in `AL1/`. |
| Training | ænet learns from the first 40 relaxed energies. | ænet trains on both sets of reference data. |
| Sampling | abICS uses the first model to calculate `MC0/DOI.dat`. | The updated model gives `MC1/DOI.dat`. |

Using sampled arrangements to decide which reference data to add is called
**active learning**. In each cycle, eight parallel simulations (**replicas**)
exchange temperatures during sampling. Each reference step uses five
configurations per replica, for a total of 40.

**Why move the atoms before relaxation?** For a given Mg/Al arrangement,
a lower-energy structure can have less symmetry than the starting lattice.
At perfectly symmetric positions, the forces along such a distortion can
vanish. Before each reference relaxation, `perturb = 0.01` in
`[mlref.solver]` moves each atom 0.01 Å in a random direction so the
optimizer can explore these distortions. During Monte Carlo sampling,
ænet predicts the relaxed energy from the Mg/Al occupations on the original
lattice, so we keep `perturb = 0.0` in `[sampling.solver]`.

The first training step automatically creates `aenet_train_input/` with
`abics_gen_aenet_input`. Oxygen atoms move during relaxation, but their
sites always contain oxygen, so ænet needs only the Mg and Al occupations.

Follow the stage names in the terminal. During the first sampling run,
check progress from another terminal in the working directory with
`tail MC0/0/obs.dat`. Wait for the driver to finish
both cycles. See the [detailed guide](docs/reference.md) for individual stage
commands and optional TorchSim batching.

## 6. Compare the two predictions

```sh
cat MC0/DOI.dat
cat MC1/DOI.dat
cat AL1/convergence.dat
```

Read the first three columns of each `DOI.dat` as temperature in K, mean DOI
and estimated error of the mean. Compare the two predictions at the same
temperature. Where did adding data change the curve most? Your values will
vary with the random arrangements, training and sampling.

![Example DOI curves before and after adding 40 training structures](docs/doi-two-cycles.png)

In this [example run](docs/validation.md), the largest change was at 800 K,
from 0.241 to 0.053.
The error bars show the third column of each file.

`AL1/convergence.dat` tells you how well the **first** model predicted the
40 new SevenNet-Omni energies before retraining. Look for the root mean square error
(RMSE) in the `all` row. For individual pairs, open `AL1/0/energy_corr.dat`.
Its columns give the ænet prediction, SevenNet-Omni reference (both in eV per cell)
and sample index for replica 0. In `AL0` the prediction is `NaN` because
there was no trained model yet.

To evaluate the second model, see the [optional extra reference step](docs/reference.md#evaluate-the-second-model).

**Two cycles demonstrate the workflow.** Add learning cycles until the DOI
curve stabilizes. Then check sampling convergence with **longer Monte Carlo
runs** using the same trained ænet model. If replicas rarely exchange
temperatures, try more replicas. See [Check sampling convergence](docs/reference.md#check-sampling-convergence)
in the detailed guide.

## Resume or extend the run

- **Resume** — First check that all MPI processes from the previous run have
  exited and can no longer write to the sampling directories (e.g. `MC0`).
  Rerun `abics_al input.toml` in the working directory. If sampling was
  interrupted, the driver requires **120 seconds** without writes as a
  precaution. Once you have verified that sampling has stopped, you can skip
  this wait with `abics_al input.toml --force-sampling-restart`. The driver
  saves the partial results in `al_driver/` and repeats the interrupted run.
- **Extend** — After both cycles finish, set `max_iterations = 3` in `[al]`
  and run the same command to add a third cycle. Before restarting the driver,
  you can increase or decrease `nsteps` in `[sampling]` for the next sampling run.

| Symptom | What to check |
| --- | --- |
| GPU check prints `False` | Activate the environment and check inside your GPU allocation. |
| SevenNet-Omni weights missing | Check that the compute node can read the file printed by `abics_download_model input.toml`. |
| GPU memory exhausted | Check for other GPU jobs. For a CPU run, set `device = "cpu"` in `[mlref.solver]` in a fresh copy. |
| Relaxation or training fails | Check `al_driver/mlref_*.log` for relaxation errors or `al_driver/train_*.log` for training errors. Check the three ænet paths. |
| MPI reports too few slots | Request eight tasks and check the [Slurm settings](docs/reference.md#slurm). |
