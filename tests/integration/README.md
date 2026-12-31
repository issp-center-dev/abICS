# Integration test

These take ten or more minutes to finish.

## version information

- QE : ver.6.5
- OpenMX : ver.3.9

- python package
    - scipy : ver.1.4.1 (Caution: values in ``constants`` are changed from ver.1.4)

## QE and QE-restart
1. Put binary `pw.x` into `~/opt/qe/bin`
2. Get the following pseudopotentials
```
Al.pbe-nl-kjpaw_psl.1.0.0.UPF
Mg.pbe-spnl-kjpaw_psl.1.0.0.UPF
O.pbe-n-kjpaw_psl.1.0.0.UPF
```
and put them into `~/opt/qe/pot`

3. Invoke `do_openmpi.sh` or `do_mpich.sh`

## OpenMX
1. Put binary `openmx` into `~/opt/openmx/bin`
2. Put datafiles `DFT_DATA19` into `~/opt/openmx/`
3. Invoke `do_openmpi.sh` or `do_mpich.sh`

## SIGTERM during active learning

Run these tests in a disposable copy of `tests/integration`. The fault tests
clear previous calculation directories. Both use Open MPI and the ænet
executables installed by `active_learn_aenet/install_aenet.sh`.

The default CPU suite includes scenario 6, which uses a mock reference
solver through libEnsemble. To run just this scenario from the copy, use

```sh
cd active_learn_aenet
OMP_NUM_THREADS=1 python run_faults.py 6
```

Scenario 10 is opt-in. Allocate one CUDA GPU and follow the spinel tutorial
to [set up TorchSim and FlashTP](../../examples/active_learning_umlp/docs/reference.md#batch-structures-with-torchsim).
Make sure the SevenNet-Omni checkpoint is available locally. From the same
`active_learn_aenet` directory, run

```sh
OMP_NUM_THREADS=1 TORCHDYNAMO_DISABLE=1 python run_faults.py 10
```

Both tests send SIGTERM to `abics_al` after each replica writes its third
snapshot. They allow five seconds for the driver to log the start of shutdown,
excluding MPI cleanup. This test threshold allows for scheduling delays on
busy CI runners. The tests also fail if sampling finishes and records `MC0`
in `ALloop.progress`. The GPU case checks for a delay observed when CUDA
compilation changed the driver's signal handling during the reference step.

## MPI spawn finalization smoke test (no OpenMX required)

From the repository root, using the MPI distribution linked to mpi4py:

```sh
timeout 60s mpiexec -n 2 python tests/integration/openmx/test_spawn_finalize.py
```

This launches two groups of two MPI children via the shell wrapper and checks that
they return from `MPI_Finalize()`. On Intel MPI set `I_MPI_SPAWN=on`; test
first without asynchronous progress, then with `I_MPI_ASYNC_PROGRESS=1`
if necessary. The external timeout also bounds the spawn call itself.

## Integrated OpenMX launcher smoke test (no OpenMX executable required)

From the repository root, install libEnsemble and use the MPI launcher for
the installed MPI distribution:

```sh
python -m pip install libensemble
timeout 180s python -m tests.integration.openmx.test_integrated_launcher
```

Two real libEnsemble workers launch a fixture-backed mock executable which
checks the relative input argument and execution directory. Both in-place and
scratch modes are exercised with two OpenMX input stages, recorded OpenMX
output files, a completed-stage restart, and a zero-exit failure in an
unmarked stage. This verifies launch and file handling, not SCF accuracy.
