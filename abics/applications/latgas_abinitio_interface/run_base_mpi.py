# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see http://www.gnu.org/licenses/.

from __future__ import annotations

from typing import Type
from abc import ABCMeta, abstractmethod

import copy
import os
import shlex
import shutil
import tempfile
import math
import subprocess
import sys
import time
from timeit import default_timer as timer

from mpi4py import MPI

import numpy as np

from abics import __version__
from .model_setup import perturb_structure


class Run(metaclass=ABCMeta):
    @abstractmethod
    def submit(self, solver_name, solverinput, output_dir, rerun=0) -> int:
        """
        Run solver

        Parameters
        ----------
        solver_name : str
            Name of solver (e.g., VASP)
        solverinput : Solver.Input
            Input manager
        output_dir : str
            Path to directory where a solver saves output
        rerun : int, default = 2
            How many times to restart solver on failed

        Returns
        -------
        status : int
            Always returns 0
        """
        ...


class RunMpispawn(Run):
    """
    Invoker via mpi_comm_spawn

    Attributes
    ----------
    path_to_solver : str
        Path to solver program
    nprocs : int
        Number of process which one solver uses
    nthreads : int
        Number of threads which one solver process uses
    comm : MPI.Comm
        MPI Communicator
    commsize : int
        Size of comm
    commrank : int
        My rank in comm
    worldrank : int
        My rank in MPI.COMM_WORLD
    """

    def __init__(self, path_to_solver, nprocs, nthreads, comm):
        """
        Parameters
        ----------
        path_to_solver : str
            Path to solver program
        nprocs : int
            Number of process which one solver uses
        nthreads : int
            Number of threads which one solver process uses
        comm : MPI.Comm
            MPI Communicator
        """
        self.path_to_solver = path_to_solver
        self.nprocs = nprocs
        self.nthreads = nthreads
        self.comm = comm
        self.commsize = comm.Get_size()
        self.commrank = comm.Get_rank()
        commworld = MPI.COMM_WORLD
        self.worldrank = commworld.Get_rank()

    def submit(self, solver_name, solverinput, output_dir, rerun=2):
        """
        Run solver

        Parameters
        ----------
        solver_name : str
            Name of solver (e.g., VASP)
        solverinput : Solver.Input
            Input manager
        output_dir : str
            Path to directory where a solver saves output
        rerun : int, default = 2
            How many times to restart solver on failed

        Returns
        -------
        status : int
            Always returns 0
        """
        solverinput.write_input(output_dir)
        cl_argslist = self.comm.gather(
            solverinput.cl_args(self.nprocs, self.nthreads, output_dir), root=0
        )
        solverrundirs = self.comm.gather(output_dir, root=0)

        if self.commrank == 0:
            for rundir in solverrundirs:
                solverinput.cleanup(rundir)

            start = timer()
            commspawn = [
                MPI.COMM_SELF.Spawn(
                    self.path_to_solver, args=cl_args, maxprocs=self.nprocs
                )
                for cl_args in cl_argslist
            ]
            end = timer()
            print("rank ", self.worldrank, " took ", end - start, " to spawn")
            sys.stdout.flush()
            start = timer()
            for rundir in solverrundirs:
                while True:
                    # if os.path.exists(os.path.join(rundir, checkfilename)):
                    if solverinput.check_finished(rundir):
                        break
                    time.sleep(1)
            end = timer()
            print(
                "rank ",
                self.worldrank,
                " took ",
                end - start,
                " for " + solver_name + "execution",
            )
        self.comm.Barrier()
        return 0


def _run_input_hook(solverinput, hook, output_dir):
    """Run a solver-specific lifecycle hook, aborting all ranks on failure."""
    method = getattr(solverinput, hook, None)
    if method is not None:
        try:
            method(output_dir)
        except Exception as exc:
            print(f"{hook}: {exc}", file=sys.stderr, flush=True)
            MPI.COMM_WORLD.Abort(1)
            raise


class RunMpispawnReady(Run):
    """
    Invoker via mpi_comm_spawn for solvers which is MPI_Comm_spawn-ready

    Attributes
    ----------
    path_to_solver : str
        Path to solver program
    nprocs : int
        Number of process which one solver uses
    nthreads : int
        Number of threads which one solver process uses
    comm : MPI.Comm
        MPI Communicator
    commsize : int
        Size of comm
    commrank : int
        My rank in comm
    worldrank : int
        My rank in MPI.COMM_WORLD
    """

    def __init__(self, path_to_spawn_ready_solver, nprocs, nthreads, comm):
        """
        Parameters
        ----------
        path_to_solver : str
            Path to solver program
        nprocs : int
            Number of process which one solver uses
        nthreads : int
            Number of threads which one solver process uses
        comm : MPI.Comm
            MPI Communicator
        """
        self.path_to_solver = path_to_spawn_ready_solver
        self.nprocs = nprocs
        self.nthreads = nthreads
        self.comm = comm
        self.commsize = comm.Get_size()
        self.commrank = comm.Get_rank()
        commworld = MPI.COMM_WORLD
        self.worldrank = commworld.Get_rank()

    def submit(self, solver_name, solverinput, output_dir, rerun=2):
        """
        Run solver

        Parameters
        ----------
        solver_name : str
            Name of solver (e.g., VASP)
        solverinput : Solver.Input
            Input manager
        output_dir : str
            Path to directory where a solver saves output
        rerun : int, default = 2
            How many times to restart solver on failed

        Returns
        -------
        status : int
            Always returns 0

        Notes
        -----
        If a solver failed (returned nonzero),
        this calls `MPI_Abort` on `MPI_COMM_WORLD` .

        """
        solverinput.write_input(output_dir=output_dir)
        _run_input_hook(solverinput, "prepare_run", output_dir)

        # Barrier so that spawn is atomic between processes.
        # This is to make sure that vasp processes are spawned one by one according to
        # MPI policy (hopefully on adjacent nodes)
        # (might be MPI implementation dependent...)

        # for i in range(self.commsize):
        #    self.comm.Barrier()
        #    if i == self.commrank:
        failed_dir = []
        cl_argslist = self.comm.gather(
            solverinput.cl_args(self.nprocs, self.nthreads, output_dir), root=0
        )
        solverrundirs = self.comm.gather(output_dir, root=0)
        if self.commrank == 0:
            start = timer()
            commspawn = [
                MPI.COMM_SELF.Spawn(
                    self.path_to_solver,  # ex. /home/issp/vasp/vasp.5.3.5/bin/vasp",
                    args=cl_args,
                    maxprocs=self.nprocs,
                )
                for cl_args in cl_argslist
            ]
            end = timer()
            print("rank ", self.worldrank, " took ", end - start, " to spawn")
            sys.stdout.flush()
            start = timer()
            exitcode = np.array(0, dtype=np.intc)
            i = 0
            for comm in commspawn:
                comm.Bcast([exitcode, MPI.INT], root=0)
                comm.Disconnect()
                if exitcode != 0:
                    failed_dir.append(solverrundirs[i])
                i = i + 1
            end = timer()
            print(
                "rank ",
                self.worldrank,
                " took ",
                end - start,
                " for " + solver_name + "execution",
            )

            if len(failed_dir) != 0:
                print(
                    solver_name + " failed in directories: \n " + "\n".join(failed_dir)
                )
                sys.stdout.flush()
                if rerun == 0:
                    MPI.COMM_WORLD.Abort()
        self.comm.Barrier()

        # Rerun if Solver failed
        failed_dir = self.comm.bcast(failed_dir, root=0)
        if len(failed_dir) != 0:
            try:
                solverinput.update_info_from_files(output_dir, rerun)
            except NotImplementedError as e:
                # this solver cannot continue from its output files: stop the whole
                # job (an exception on these ranks alone would leave the others waiting)
                print(f"ERROR: rank {MPI.COMM_WORLD.Get_rank()}: {e}", file=sys.stderr, flush=True)
                MPI.COMM_WORLD.Abort(1)
                raise
            rerun -= 1
            self.submit(solver_name, solverinput, output_dir, rerun)
        else:
            _run_input_hook(solverinput, "validate_run", output_dir)

        # commspawn = MPI.COMM_SELF.Spawn(self.path_to_vasp, #/home/issp/vasp/vasp.5.3.5/bin/vasp",
        #                                args=[output_dir],
        #                                   maxprocs=self.nprocs)

        # Spawn is too slow, can't afford to make it atomic
        # commspawn = MPI.COMM_SELF.Spawn(self.path_to_vasp, #/home/issp/vasp/vasp.5.3.5/bin/vasp",
        #                               args=[output_dir,],
        #                               maxprocs=self.nprocs)
        #        sendbuffer = create_string_buffer(output_dir.encode('utf-8'),255)
        #        commspawn.Bcast([sendbuffer, 255, MPI.CHAR], root=MPI.ROOT)
        # commspawn.Barrier()
        # commspawn.Disconnect()
        # os.chdir(cwd)
        return 0


def _relative_to(arg: str, directory: str) -> str:
    """Return ``arg`` relative to ``directory`` if it is a path inside it."""
    if os.path.isabs(arg):
        directory = os.path.abspath(directory)
        if os.path.commonpath([os.path.abspath(arg), directory]) == directory:
            return os.path.relpath(arg, directory)
    return arg


def _spawn_wrapper(solver, args, rundir, statusdir):
    """Build a shell wrapper publishing one atomic status file per child."""
    solver = os.path.expanduser(solver)
    if os.path.sep in solver:
        solver = os.path.abspath(solver)
    command = " ".join(shlex.quote(arg) for arg in
                       [solver] + [_relative_to(arg, rundir) for arg in args])
    # mktemp reserves a unique name even when multiple MPI children on
    # different nodes have the same PID. Only complete files end in .done.
    return (
        "if cd {rundir}; then {command}; rc=$?; else rc=$?; fi; "
        "tmp=$(mktemp {template}) || exit 1; "
        """printf '%s\\n' "$rc" > "$tmp" && mv "$tmp" "$tmp.done"; """
        'exit "$rc"'
    ).format(rundir=shlex.quote(rundir), command=command,
             template=shlex.quote(os.path.join(statusdir, "status.XXXXXXXX")))


def _wait_spawn_status(statusdirs, nprocs, timeout=None, poll_interval=1.0, progress=None):
    """Wait for every child; fail promptly on any reported nonzero status."""
    started = timer()
    while True:
        if progress is not None:
            progress()
        pending = []
        for statusdir in statusdirs:
            files = [f for f in os.listdir(statusdir) if f.endswith(".done")]
            for filename in files:
                with open(os.path.join(statusdir, filename)) as f:
                    status = f.read().strip()
                if status != "0":
                    raise RuntimeError(f"{statusdir}: solver exited with status {status}")
            if len(files) != nprocs:
                pending.append(f"{statusdir} ({len(files)}/{nprocs} children)")
        if not pending:
            return
        if timeout is not None and timer() - started >= timeout:
            raise TimeoutError("Solver completion timeout: " + ", ".join(pending))
        time.sleep(poll_interval)


class RunMpispawnWrapper(Run):
    """
    Invoker via mpi_comm_spawn

    Attributes
    ----------
    path_to_solver : str
        Path to solver program
    nprocs : int
        Number of process which one solver uses
    nthreads : int
        Number of threads which one solver process uses
    comm : MPI.Comm
        MPI Communicator
    commsize : int
        Size of comm
    commrank : int
        My rank in comm
    worldrank : int
        My rank in MPI.COMM_WORLD
    """

    def __init__(self, path_to_solver, nprocs, nthreads, comm):
        """
        Parameters
        ----------
        path_to_solver : str
            Path to solver program
        nprocs : int
            Number of process which one solver uses
        nthreads : int
            Number of threads which one solver process uses
        comm : MPI.Comm
            MPI Communicator
        """
        self.path_to_solver = path_to_solver
        self.nprocs = nprocs
        self.nthreads = nthreads
        self.comm = comm
        self.commsize = comm.Get_size()
        self.commrank = comm.Get_rank()
        commworld = MPI.COMM_WORLD
        self.worldrank = commworld.Get_rank()

    def submit(self, solver_name, solverinput, output_dir, rerun=2):
        """
        Run solver

        Parameters
        ----------
        solver_name : str
            Name of solver (e.g., VASP)
        solverinput : Solver.Input
            Input manager
        output_dir : str
            Path to directory where a solver saves output
        rerun : int, default = 2
            How many times to restart solver on failed

        Returns
        -------
        status : int
            Always returns 0
        """
        try:
            # Resolve paths before changing cwd inside the child shell.
            output_dir = os.path.abspath(output_dir)
            solverinput.write_input(output_dir)
            _run_input_hook(solverinput, "prepare_run", output_dir)
            cl_args = solverinput.cl_args(self.nprocs, self.nthreads, output_dir)
        except Exception as exc:
            print(f"{solver_name}: preparing {output_dir} failed: {exc}", file=sys.stderr, flush=True)
            MPI.COMM_WORLD.Abort(1)
            raise

        cl_argslist = self.comm.gather(cl_args, root=0)
        solverrundirs = self.comm.gather(output_dir, root=0)
        if self.commrank == 0:
            try:
                raw_timeout = os.environ.get("ABICS_MPI_SPAWN_TIMEOUT")
                timeout = float(raw_timeout) if raw_timeout else None
                if timeout is not None and (not math.isfinite(timeout) or timeout <= 0):
                    raise ValueError("ABICS_MPI_SPAWN_TIMEOUT must be positive and finite (seconds)")
                # Never consume a completion marker left by a previous run.
                statusdirs = [tempfile.mkdtemp(prefix="abacus_solver_finished.",
                                               dir=rundir)
                              for rundir in solverrundirs]
                wrappers = [_spawn_wrapper(self.path_to_solver, args, rundir, statusdir)
                            for args, rundir, statusdir in zip(cl_argslist, solverrundirs, statusdirs)]
                start = timer()
                commspawn = [
                    MPI.COMM_SELF.Spawn("/bin/sh", args=["-c", wrapper], maxprocs=self.nprocs)
                    for wrapper in wrappers
                ]
                print("rank ", self.worldrank, " took ", timer() - start, " to spawn", flush=True)
                # Intel MPI may need calls into MPI in the parent for children
                # to leave MPI_Finalize. Do not use a blocking intercommunicator
                # operation: the wrapper also supports non-MPI executables.
                _wait_spawn_status(statusdirs, self.nprocs, timeout,
                                   poll_interval=0.01, progress=MPI.COMM_SELF.Iprobe)
                for statusdir in statusdirs:
                    shutil.rmtree(statusdir)
            except Exception as exc:
                print(f"{solver_name} failed: {exc}", file=sys.stderr, flush=True)
                MPI.COMM_WORLD.Abort(1)
                raise
        self.comm.Barrier()
        _run_input_hook(solverinput, "validate_run", output_dir)
        return 0


class RunSubprocess(Run):
    """
    Invoker via subprocess

    Attributes
    ----------
    path_to_solver : str
        Path to solver program
    nprocs : int
        Number of process which one solver uses
    nthreads : int
        Number of threads which one solver process uses
    """

    def __init__(self, path_to_solver, nprocs, nthreads, comm):
        """
        Parameters
        ----------
        path_to_solver : str
            Path to solver program
        nprocs : int
            Number of process which one solver uses
        nthreads : int
            Number of threads which one solver process uses
        comm : MPI.Comm or NoneType
            Never used
        """
        self.path_to_solver = path_to_solver
        self.nprocs = nprocs
        self.nthreads = nthreads

    def submit(self, solver_name, solverinput, output_dir, rerun=0):
        """
        Run solver

        Parameters
        ----------
        solver_name : str
            Name of solver (e.g., VASP)
        solverinput : Solver.Input
            Input manager
        output_dir : str
            Path to directory where a solver saves output
        rerun : int, default = 2
            How many times to restart solver on failed

        Returns
        -------
        status : int
            Always returns 0

        Raises
        ------
        RuntimeError
            Raises RuntimeError when solver failed.
        """
        solverinput.write_input(output_dir=output_dir)
        cwd = os.getcwd()
        os.chdir(output_dir)
        args = solverinput.cl_args(self.nprocs, self.nthreads, output_dir)
        command = [self.path_to_solver]
        command.extend(args)
        to_rerun = False
        # print(' '.join(command))
        with open(os.path.join(output_dir, "stdout"), "w") as fi:
            try:
                # subprocess.run(command, check=True, shell=True)
                # subprocess.run(' '.join(command), check=True, shell=True)
                subprocess.run(command, stdout=fi, stderr=subprocess.STDOUT, check=True)
            except subprocess.CalledProcessError as e:
                if rerun > 0:
                    to_rerun = True
                else:
                    raise
        if to_rerun:
            self.submit(solver_name, solverinput, output_dir, rerun - 1)

        os.chdir(cwd)
        return 0


class RunFunction(Run):
    """
    Invoker via function call

    Attributes
    ----------
    path_to_solver : str
        function name
    """

    def __init__(self, path_to_solver, nprocs, nthreads, comm):
        """
        Parameters
        ----------
        path_to_solver : str
            Path to solver program
        nprocs : int
            Number of process which one solver uses
            (Never used)
        nthreads : int
            Number of threads which one solver process uses
            (Never used)
        comm : MPI.Comm or NoneType
            Never used
        """
        self.path_to_solver = path_to_solver
        self.nprocs = nprocs
        self.nthreads = nthreads

    def submit(self, solver_name, solverinput, output_dir, rerun=0):
        """
        Run solver

        Parameters
        ----------
        solver_name : str
            Name of solver (e.g., VASP)
        solverinput : Solver.Input
            Input manager
        output_dir : str
            Path to directory where a solver saves output
        rerun : int, default = 2
            How many times to restart solver on failed

        Returns
        -------
        status : int
            Always returns 0

        Raises
        ------
        RuntimeError
            Raises RuntimeError when solver failed.
        """
        solverinput.write_input(output_dir=output_dir)
        cwd = os.getcwd()
        os.chdir(output_dir)
        try:
            args = solverinput.cl_args(self.nprocs, self.nthreads, output_dir)
            with open(os.path.join(output_dir, "stdout"), "w") as fi:
                try:
                    self.path_to_solver(fi, *args)
                    return 0
                except RuntimeError:
                    if rerun <= 0:
                        raise
        finally:
            os.chdir(cwd)
        return self.submit(solver_name, solverinput, output_dir, rerun - 1)


## Runners ##################################
class Runner:
    """
    Base class of runner (manager) of external solver program

    Attributes
    ----------
    solver_name : str
        Name of solver program
    path_to_solver : str
        Path to solver program
    run : Any
        Runner object
    nprocs_per_solver : int
        Number of processes which solver program uses
    nthreads_per_proc : int
        Number of threads which a solver process uses
    comm : MPI.Comm
        MPI Communicator
    perturb : float
        perturbation of atom position for structure optimization
    base_solver_input : Solver.Input
        Input manager
    output : Solver.Output
        Output manager
    """

    run: Run

    def __init__(
        self,
        base_input_dir,
        Solver,
        nprocs_per_solver,
        comm,
        perturb=0.0,
        nthreads_per_proc=1,
        solver_run_scheme="mpi_spawn_ready",
        use_tmpdir=False,
    ):
        """
        Parameters
        -----------
        base_input_dir : str
            Path to the directory including input file templates
        Solver : SolverBase
            Solver
        nprocs_per_solver : int
            Number of processes which one solver program uses
        comm : MPI.Comm
            MPI Communicator
        perturb : float, default 0.0
            Perturbation of atom position
        nthreads_per_proc : int, default 1
            Number of threads which one solver process uses
        solver_run_scheme : str, default "mpi_spawn_ready"
            Scheme how to invoke a solver program
        use_tmpdir : bool, default False
            Whether to use temporary directory for solver run

        Raises
        ------
        ValueError
            Raises ValueError if unknown `solver_run_scheme` is passed
        """
        self.solver_name = Solver.name()
        self.path_to_solver = Solver.path_to_solver
        self.base_solver_input = Solver.input
        self.base_solver_input.from_directory(base_input_dir)
        self.nprocs_per_solver = nprocs_per_solver
        self.nthreads_per_proc = nthreads_per_proc
        self.output = Solver.output
        self.comm = comm
        self.use_tmpdir = use_tmpdir

        if self.use_tmpdir:
            import tempfile

            self.tmpdir = tempfile.TemporaryDirectory()
        #    import shutil
        #    shutil.copy(self.path_to_solver, self.tmpdir.name)
        #    self.path_to_solver = os.path.join(self.tmpdir.name, os.path.basename(self.path_to_solver))
        if solver_run_scheme not in Solver.solver_run_schemes():
            print(
                "{scheme} not implemented for {solver}".format(
                    scheme=solver_run_scheme, solver=Solver.name()
                )
            )
            sys.exit(1)
        if solver_run_scheme == "mpi_spawn_ready":
            self.run = RunMpispawnReady(
                self.path_to_solver, nprocs_per_solver, nthreads_per_proc, comm
            )
        elif solver_run_scheme == "mpi_spawn":
            self.run = RunMpispawn(
                self.path_to_solver, nprocs_per_solver, nthreads_per_proc, comm
            )
        elif solver_run_scheme == "mpi_spawn_wrapper":
            self.run = RunMpispawnWrapper(
                self.path_to_solver, nprocs_per_solver, nthreads_per_proc, comm
            )
        elif solver_run_scheme == "subprocess":
            self.run = RunSubprocess(
                self.path_to_solver, nprocs_per_solver, nthreads_per_proc, comm
            )
        elif solver_run_scheme == "function":
            self.run = RunFunction(
                self.path_to_solver, nprocs_per_solver, nthreads_per_proc, comm
            )
        else:
            msg = "Unknown scheme: {}".format(solver_run_scheme)
            raise ValueError(msg)
        self.perturb = perturb

    @staticmethod
    def _abort(message, output_dir, error):
        # Otherwise the remaining replicas may wait forever in their next collective.
        detail = str(error)
        if str(output_dir) not in detail:
            detail = f"{output_dir}: {detail}"
        print(
            f"ERROR: rank {MPI.COMM_WORLD.Get_rank()}: {message}: {detail}",
            file=sys.stderr,
            flush=True,
        )
        MPI.COMM_WORLD.Abort(1)

    def submit(self, structure, output_dir):
        """
        Run a solver program and return results

        Parameters
        ----------
        structure : pymatgen.Structure
            Structure of compounds
        output_dir : str
            Name of directory where solver program saves output files

        Returns
        -------
        energy : float
            Total energy
        structure : pymatgen.Structure
            Structure of compounds after optimization
        """
        if self.perturb:
            perturb_structure(structure, self.perturb)
        solverinput = self.base_solver_input
        solverinput.update_info_by_structure(structure)
        if self.use_tmpdir:
            if output_dir[0] == "/":
                output_dir = output_dir[1:]
            output_dir = os.path.join(self.tmpdir.name, output_dir)
        try:
            self.run.submit(self.solver_name, solverinput, output_dir)
        except Exception as e:
            if MPI.COMM_WORLD.Get_size() > 1:
                self._abort(f"{self.solver_name} failed", output_dir, e)
            raise
        try:
            results = self.output.get_results(output_dir)
        except Exception as e:
            self._abort("the solver output could not be read", output_dir, e)
            raise
        return float(results.energy), results.structure


class RunnerMultistep:
    """
    Sequential runner

    Attributes
    ----------
    runners : list[Runner]
        Runners
    """

    def __init__(
        self,
        base_input_dirs,
        Solvers,
        runner: Type[Runner],
        nprocs_per_solver,
        comm,
        perturb=0.0,
        nthreads_per_proc=1,
        solver_run_scheme="mpi_spawn_ready",
        use_tmpdir=False,
    ):
        """
        Parameters
        ----------
        base_input_dirs : list[str]
            List of paths to directories including base input files
        Solver : SolverBase
            Solver
        nprocs_per_solver : int
            Number of processes which one solver program uses
        comm : MPI.Comm
            MPI Communicator
        perturb : float, default 0.0
            Perturbation of atom position
        nthreads_per_proc : int, default 1
            Number of threads which one solver process uses
        solver_run_scheme : str, default "mpi_spawn_ready"
            Scheme how to invoke a solver program
        use_tmpdir : bool, default False
            Whether to use temporary directory for solver run
        """

        self.runners = []
        assert len(base_input_dirs) > 1
        self.runners.append(
            runner(
                base_input_dirs[0],
                Solvers[0],
                nprocs_per_solver,
                comm,
                perturb,
                nthreads_per_proc,
                solver_run_scheme,
                use_tmpdir,
            )
        )
        for i in range(1, len(base_input_dirs)):
            self.runners.append(
                runner(
                    base_input_dirs[i],
                    Solvers[i],
                    nprocs_per_solver,
                    comm,
                    perturb=0,
                    nthreads_per_proc=nthreads_per_proc,
                    solver_run_scheme=solver_run_scheme,
                    use_tmpdir=use_tmpdir,
                )
            )

    def submit(self, structure, output_dir):
        site_properties = structure.site_properties
        energy, newstructure = self.runners[0].submit(structure, output_dir)
        newstructure = newstructure.copy(site_properties)
        for i in range(1, len(self.runners)):
            energy, newstructure = self.runners[i].submit(newstructure, output_dir)
            newstructure = newstructure.copy(site_properties)
        return energy, newstructure


class RunnerEnsemble:
    """
    Ensemble runner

    Attributes
    ----------
    runners : list[Runner]
        Runners
    """

    def __init__(
        self,
        base_input_dirs,
        Solvers,
        runner: Type[Runner],
        nprocs_per_solver,
        comm,
        perturb=0.0,
        nthreads_per_proc=1,
        solver_run_scheme="mpi_spawn_ready",
        use_tmpdir=False,
    ):
        """
        Parameters
        ----------
        base_input_dirs : list[str]
            List of paths to directories including base input files
        Solvers : list[SolverBase]
            list of Solvers
        nprocs_per_solver : int
            Number of processes which one solver program uses
        comm : MPI.Comm
            MPI Communicator
        perturb : float, default 0.0
            Perturbation of atom position
        nthreads_per_proc : int, default 1
            Number of threads which one solver process uses
        solver_run_scheme : str, default "mpi_spawn_ready"
            Scheme how to invoke a solver program
        use_tmpdir : bool, default False
            Whether to use temporary directory for solver run
        """

        self.runners = []
        assert len(base_input_dirs) > 1
        self.runners.append(
            runner(
                base_input_dirs[0],
                Solvers[0],
                nprocs_per_solver,
                comm,
                perturb,
                nthreads_per_proc,
                solver_run_scheme,
                use_tmpdir=use_tmpdir,
            )
        )
        for i in range(1, len(base_input_dirs)):
            self.runners.append(
                runner(
                    base_input_dirs[i],
                    Solvers[i],
                    nprocs_per_solver,
                    comm,
                    perturb=0,
                    nthreads_per_proc=nthreads_per_proc,
                    solver_run_scheme=solver_run_scheme,
                    use_tmpdir=use_tmpdir,
                )
            )
        self.comm = comm

    def submit(self, structure, output_dir):

        npar = self.comm.Get_size()
        if npar > 1:
            assert npar == len(self.runners)
            myrank = self.comm.Get_rank()
            energy, structure_new = self.runners[myrank].submit(
                structure, os.path.join(output_dir, "ensemble{}".format(myrank))
            )
            energies = self.comm.allgather(energy)
        else:
            energies = []
            for i in range(len(self.runners)):
                energy, structure_new = self.runners[i].submit(
                    structure, os.path.join(output_dir, "ensemble{}".format(i))
                )
                energies.append(energy)

        return np.mean(energies), structure_new


if __version__ < "3":
    runner = Runner
    runner_multistep = RunnerMultistep
    runner_ensemble = RunnerEnsemble
    run_mpispawn = RunMpispawn
    run_mpispawn_ready = RunMpispawnReady
    run_mpispawn_wrapper = RunMpispawnWrapper
    run_subprocess = RunSubprocess
    run_function = RunFunction
