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
