"""Exercise real MPI_Init/Finalize children through the shell wrapper.

Run from the repository root with the same MPI runtime as mpi4py:
    timeout 60s mpiexec -n 2 python tests/integration/openmx/test_spawn_finalize.py
"""
import os
import sys
import tempfile
from pathlib import Path

from mpi4py import MPI

from abics.applications.latgas_abinitio_interface.run_base_mpi import RunMpispawnWrapper


class Input:
    def write_input(self, output_dir):
        Path(output_dir).mkdir(exist_ok=True)

    def cl_args(self, nprocs, nthreads, output_dir):
        return ["-c", "from mpi4py import MPI; MPI.COMM_WORLD.Barrier(); MPI.Finalize()"]


def main():
    os.environ.setdefault("ABICS_MPI_SPAWN_TIMEOUT", "30")
    comm = MPI.COMM_WORLD
    # Use a shared filesystem (the current directory), with a unique run
    # directory for each parent/replica. Rank 0 launches all the child groups.
    with tempfile.TemporaryDirectory(dir=os.getcwd()) as tmp:
        runner = RunMpispawnWrapper(sys.executable, 2, 1, comm)
        runner.submit("MPI finalize smoke test", Input(), tmp)
        assert not list(Path(tmp).glob("abacus_solver_finished.*"))
    if comm.rank == 0:
        print(f"All {2 * comm.size} spawned MPI children finalized successfully",
              flush=True)


if __name__ == "__main__":
    main()
