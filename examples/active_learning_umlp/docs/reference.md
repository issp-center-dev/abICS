# Additional setup and usage

[Beginner tutorial](../README.md) · [日本語](reference.ja.md)

Run these commands from the working copy prepared in Section 2 of the
[beginner tutorial](../README.md), for example `~/abics-work/spinel`.

## Optional packages

The beginner guide uses Python 3.12 with the versions in
`requirements-sevennet.txt`. Install the CUDA build of PyTorch first.
ASE and SevenNet are sufficient for the reference step. For batching,
follow the [TorchSim setup](#batch-structures-with-torchsim) below.
The [external scripts](../standalone/README.md) use a separate
`requirements-torchsim.txt` that also installs Orb.

## Slurm

Download the model before submitting the job. Put the environment activation,
the export and the `abics_al input.toml` command from Section 5 in
`run.sh`. Submit from the working directory. For example, request eight CPU
tasks and one GPU on one node.

```sh
sbatch --nodes=1 --ntasks=8 --cpus-per-task=1 --gres=gpu:1 \
    --time=04:00:00 --wrap='bash run.sh'
```

Use the GPU assigned by Slurm. Start `abics_al` directly. If your cluster
uses `srun` for MPI jobs, add the following line **inside the existing
`[al]` section**. The driver substitutes the number of ranks and input path.

```toml
sampling_command = "srun -n {nprocs} abics_sampling {input}"
```

To help `abics_al` decide whether the next stage fits in the four-hour job,
add these settings to the existing `[al]` section. All times are in seconds.
Adjust the estimates for your system.

```toml
walltime = 14400
walltime_margin = 600
stage_estimates = { mlref = 240, train = 20, sampling = 105 }
```

Before starting a stage, the driver checks that its estimated duration plus
the 10-minute margin fits in the remaining time. Without an estimate, it starts
the first run of that stage whenever more than 10 minutes remain. For later
cycles it uses the longest recorded time for that stage.

## Local checkpoint

`abics_download_model input.toml` prints the cached checkpoint path. Copy
that file to shared storage if necessary. To use the copy, replace the
`pretrained` line in `[mlref.solver]` with the following two lines, using the
actual path. Keep `modal = "mpa"` in the same section.

```toml
use_pretrained = false
checkpoint = "/shared/models/checkpoint_sevennet_omni.pth"
```

Make sure the compute node can read this file.

## Run one stage at a time

Use a fresh working copy with the ænet paths and model set up as in the
[beginner tutorial](../README.md). This route lets you inspect or customize
the default ænet files before training. Run the generator once.

```sh
export OMP_NUM_THREADS=1
abics_gen_aenet_input input.toml
```

Run the next three commands in order, waiting for each to succeed. Repeat
these three commands for the second cycle.

```sh
abics_mlref input.toml
abics_train input.toml
mpiexec -n 8 abics_sampling input.toml
```

With `exec_mode = "integrated"`, one `abics_mlref` process prepares the inputs,
relaxes the structures and collects the energies. Training maps relaxed
structures back to lattice sites and saves the ænet model in `baseinput/`.
Sampling uses eight MPI ranks. When using the automatic driver, check
`al_driver/train_0.log` for mapping failures and `al_driver/sampling_0.log`
for the first sampling run. The next cycle uses suffix `_1`.

## Relaxing each configuration

The sampled configuration specifies which sites contain Mg and Al. The
reference energy also depends on how all atoms and the cell relax around
that arrangement. Starting exactly on a symmetric lattice can leave the
optimizer at a stationary point even when a distortion lowers the energy.
A reliable potential should give symmetry-related forces on equivalent
sites in the starting structure. A lower-energy structure can still have
less symmetry. The random 0.01 Å displacement helps explore such distortions.
It does not guarantee the lowest energy. If different distortions compete,
try several initial displacements for the same occupation pattern and compare
the relaxed energies and structures before choosing training data.

Two `[[mlref.solver.relaxation_stages]]` tables set the optimizer sequence.
FIRE runs for up to 200 steps with `fmax = 0.2`. BFGS then has up to 1,000
steps to reach `fmax = 0.04` eV/Å. The final test includes atomic and cell
forces. An unconverged structure cannot supply a training energy.
For CPU execution, change `device` to `"cpu"` in `[mlref.solver]` in a fresh
copy and skip the CUDA check. Keep the same stage commands.

## Optional GPU acceleration

Start with a fresh working copy. You can batch structures with TorchSim,
accelerate SevenNet's tensor products, or combine both. The [timings](validation.md#sevennet-performance)
show why batching alone may give little benefit.

### Batch structures with TorchSim

In the Python 3.12 environment from the beginner guide, use the supplied
requirements file. It pins TorchSim and its dependencies so pip keeps your
PyTorch 2.8.0 build.

```sh
python -m pip install -r requirements-torchsim-base.txt
```

Add this table after the last relaxation stage in `input.toml`.

```toml
[mlref.batch]
backend = "torchsim"
size = 8
```

With the tested PyTorch and TorchSim versions, disable TorchDynamo before
running `abics_al` or `abics_mlref` in each shell or job script. Otherwise,
compilation can fail as the number of structures in a batch changes.

```sh
export TORCHDYNAMO_DISABLE=1
```

The table groups up to eight structures across replicas on one GPU. If memory
is tight, reduce `size` and rerun the interrupted command. A size of 1 still
uses TorchSim. Omit the table for ASE. The MPI sampling command is unchanged.

### Accelerate SevenNet

For FlashTP, follow the [SevenNet installation guide](https://sevennet.readthedocs.io/en/stable/user_guide/accelerator.html)
and add `accelerator = "flash"` directly below `device = "cuda"` in
`[mlref.solver]`, before the first relaxation stage.

Alternatively, for cuEquivariance with the tutorial's CUDA 12 build, run

```sh
python -m pip install 'sevenn[cueq12]==0.13.0'
```

Then set `accelerator = "cueq"` in the same place. Initial compilation may
take several minutes. Select only one accelerator. Run `abics_al input.toml`
as in the main guide.

## Inspect results and restart

| File | What to look for |
| --- | --- |
| `AL0/mlip.json` | Reference model and calculation settings |
| `AL0/batch.json` | TorchSim only. Actual maximum batch size, model calls, splits and retries |
| `AL0/0/input0/initial.vasp` | Arrangement before perturbation |
| `AL0/0/input0/baseinput0/input.json` | Exact starting structure, including perturbation |
| `AL0/0/input0/baseinput0/stdout` | Optimizer steps and maximum forces |
| `AL0/0/input0/baseinput0/result.json` | Relaxed structure and total energy in eV |
| `AL1/parity.png` | Predictions versus references for the first model, if Matplotlib is available |
| `al_summary.dat` | Errors across reference steps with a preceding model |

Keep the reference model, relaxation settings, backend (ASE or TorchSim),
accelerator and package versions the same across cycles.
See [Resume or extend the run](../README.md#resume-or-extend-the-run).

## Evaluate the second model

After two complete cycles, the last reference set (`AL1`) evaluates the
model used in `MC0`. To check the model used in `MC1`, run the following
optional command with `max_iterations = 2`.

```sh
abics_al input.toml --evaluate-final-model
```

This adds 40 reference calculations in `AL2` and updates `al_summary.dat`.
It leaves training and sampling for a future cycle. The two error estimates
use different sets of sampled structures.

## Check sampling convergence

To see how much the DOI varies from sampling alone, keep the trained ænet
model fixed. After the driver finishes, copy the model and inputs into a new
directory so the check stays separate from the learning loop.

```sh
mkdir sampling-check
cp -r baseinput input.toml calc_DOI.py MgAl2O4.vasp sampling-check/
cd sampling-check
```

In the copied `input.toml`, start by changing `nsteps = 6400` to
`nsteps = 25600` in `[sampling]`. Set `seed = 12345` in that section and keep
`reload = false`. Run sampling directly.

```sh
export OMP_NUM_THREADS=1
mpiexec -n 8 abics_sampling input.toml
```

Repeat in a second fresh directory with a different seed. Compare the mean
DOI in `DOI.dat` at each temperature. Double `nsteps` and check whether both
the run-to-run differences and the changes with run length are small enough
for your purpose. Correlated samples can make the reported errors too small.

If replicas rarely move between low and high temperatures, try closer
temperature spacing. For example, setting `nreplicas = 15` in `[sampling]`
gives 100 K intervals from 600 to 2,000 K and retains all eight original
temperatures. Request 15 CPU tasks and use `mpiexec -n 15` for this check.
See the [seven-cycle Orb study](validation.md#doi-convergence) for an example
of comparing independent runs and estimating uncertainty.

## Other potentials and custom scripts

In a fresh copy, select a supported `type` in `[mlref.solver]`, install that
solver and change `pretrained` to match. Remove `modal` when switching away
from SevenNet. Run `abics_download_model input.toml` for the new model.
MACE and Orb support both ASE and TorchSim. For CHGNet use ASE. Check
species coverage and stress support before relaxing the cell.
For Orb, see the [comparison of neighbor limits](validation.md#orb-benchmark).

For a custom calculator, see the [standalone example](../standalone/README.md).
The spinel input and on-lattice training procedure originated in
[the standalone abICS tutorial](https://github.com/skasamatsu/abics_umlp).
