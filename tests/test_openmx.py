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

import os
import shutil
import unittest
import tempfile
import subprocess
from pathlib import Path
from unittest.mock import patch

import numpy as np

from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_solver import create_solver
from abics.applications.latgas_abinitio_interface.params import DFTParams
from abics.applications.latgas_abinitio_interface.openmx import (
    OpenMXInputFile,
    OpenMXSolver,
)


class TestOpenMX(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rootdir = os.path.dirname(__file__)
        workdir = os.path.join(rootdir, "res", "openmx")
        if os.path.exists(workdir):
            shutil.rmtree(workdir)
        os.makedirs(workdir)

    def setUp(self):
        self.rootdir = os.path.dirname(__file__)
        self.datadir = os.path.join(self.rootdir, "data", "openmx")
        self.workdir = os.path.join(self.rootdir, "res", "openmx")
        params = DFTParams.from_dict(
            {
                "type": "openmx",
                "path": os.path.join(self.datadir, "bin", "openmx.dummy"),
                "run_scheme": "subprocess",
            }
        )
        self.solver = create_solver(params.solver, params)

    def test_create_solver(self):
        self.assertIsInstance(self.solver, OpenMXSolver)

    def test_get_results(self):
        self.solver.input.from_directory(os.path.join(self.datadir, "baseinput"))
        res = self.solver.output.get_results(os.path.join(self.datadir, "output"))
        written = os.path.join(self.workdir, "pos.vasp")
        res.structure.to(fmt="POSCAR", filename=written)
        # guards the argument order: a swapped call writes ./POSCAR instead
        self.assertTrue(os.path.exists(written))
        ref = Structure.from_file(os.path.join(self.datadir, "..", "pos.vasp"))
        ref_energy = -119.28626359359154
        self.assertTrue(res.structure.matches(ref))
        self.assertTrue(np.isclose(res.energy, ref_energy))

    def test_input(self):
        self.solver.input.from_directory(os.path.join(self.datadir, "baseinput"))
        A = 4.0 * np.eye(3)
        r = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
        st = Structure(
            A,
            ["Al", "Al"],
            r,
            coords_are_cartesian=False,
            site_properties={"seldyn": [[True, True, False], [True, False, True]]},
        )

        self.solver.input.update_info_by_structure(st)
        self.solver.input.write_input(self.workdir)
        res = OpenMXInputFile(os.path.join(self.workdir, "Al.dat"))
        ref = OpenMXInputFile(os.path.join(self.datadir, "input", "Al.dat"))
        ref["System.CurrrentDirectory"] = [self.workdir + "/"]
        ref["DATA.PATH"] = [os.path.abspath(os.path.join(self.datadir, "bin", "..", "DFT_DATA19"))]

        self.assertEqual(res, ref)

    def test_cl_algs(self):
        self.solver.input.from_directory(os.path.join(self.datadir, "baseinput"))
        nprocs = 2
        nthreads = 4
        workdir = "work"
        res = self.solver.input.cl_args(nprocs, nthreads, workdir)
        self.assertEqual(res, [os.path.join(workdir, "Al.dat"), "-nt", str(nthreads)])

    def test_relative_data_path_is_resolved_in_parent(self):
        # An explicit relative path must retain the same meaning after cd.
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            data = Path(self.datadir) / "DFT_DATA19"
            relative = os.path.relpath(data, os.getcwd())
            original = (Path(self.datadir) / "baseinput" / "base.dat").read_text()
            (base / "base.dat").write_text(original + f"\nDATA.PATH {relative}\n")
            self.solver.input.from_directory(str(base))
            self.assertEqual(self.solver.input.base_openmx_input["DATA.PATH"],
                             [str(data.resolve())])

    def test_reused_directory_zero_exit_without_results(self):
        self.solver.input.from_directory(os.path.join(self.datadir, "baseinput"))
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            # First invocation had valid results.
            for name in ("Al.out", "Al.dat#", "Al.xyz"):
                shutil.copyfile(Path(self.datadir) / "output" / name, run / name)
            previous = self.solver.output.get_results(tmp)
            self.assertTrue(np.isfinite(previous.energy))
            for name in ("Al.dat", "restart.dat", "Other.out"):
                (run / name).touch()
            self.solver.input.prepare_run(tmp)
            # A solver reporting success without generating output.
            subprocess.run([shutil.which("true")], cwd=tmp, check=True)
            with self.assertRaisesRegex(RuntimeError, "did not produce"):
                self.solver.input.validate_run(tmp)
            with self.assertRaises(FileNotFoundError):
                self.solver.output.get_results(tmp)
            for name in ("Al.dat", "restart.dat", "Other.out"):
                self.assertTrue((run / name).exists())
            # Fresh, complete results are accepted; partial results are not.
            for name in ("Al.out", "Al.dat#", "Al.xyz"):
                shutil.copyfile(Path(self.datadir) / "output" / name, run / name)
            self.solver.input.validate_run(tmp)
            (run / "Al.xyz").write_text("")
            with self.assertRaisesRegex(RuntimeError, "Al.xyz"):
                self.solver.input.validate_run(tmp)

    def test_wrapper_rejects_zero_exit_in_reused_directory(self):
        from mpi4py import MPI
        from abics.applications.latgas_abinitio_interface.run_base_mpi import (
            RunMpispawnWrapper,
        )

        self.solver.input.from_directory(os.path.join(self.datadir, "baseinput"))
        runner = RunMpispawnWrapper(shutil.which("true"), 1, 1, MPI.COMM_SELF)
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("Al.out", "Al.dat#", "Al.xyz"):
                shutil.copyfile(Path(self.datadir) / "output" / name, Path(tmp) / name)
            # Execute the real shell wrapper, mocking only MPI spawn/abort.
            with patch("abics.applications.latgas_abinitio_interface.run_base_mpi.MPI") as mpi:
                mpi.COMM_SELF.Spawn.side_effect = (
                    lambda executable, args, maxprocs: subprocess.run(
                        [executable, *args], check=True
                    )
                )
                with self.assertRaisesRegex(RuntimeError, "did not produce"):
                    runner.submit("OpenMX", self.solver.input, tmp)
                mpi.COMM_WORLD.Abort.assert_called_once_with(1)
                mpi.COMM_SELF.Iprobe.assert_called()
            with self.assertRaises(FileNotFoundError):
                self.solver.output.get_results(tmp)
