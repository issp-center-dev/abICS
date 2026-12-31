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

import numpy as np

from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_solver import SolverOutputError, create_solver
from abics.applications.latgas_abinitio_interface.params import DFTParams
from abics.applications.latgas_abinitio_interface.qe import QESolver

from qe_tools.parsers import PwInputFile


class TestQE(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rootdir = os.path.dirname(__file__)
        workdir = os.path.join(rootdir, "res", "qe")
        if os.path.exists(workdir):
            shutil.rmtree(workdir)
        os.makedirs(workdir)

    def setUp(self):
        params = DFTParams.from_dict({"type": "qe", "path": "."})
        self.solver = create_solver(params.solver, params)
        self.rootdir = os.path.dirname(__file__)
        self.datadir = os.path.join(self.rootdir, "data", "qe")
        self.workdir = os.path.join(self.rootdir, "res", "qe")

    def test_create_solver(self):
        self.assertIsInstance(self.solver, QESolver)

    def test_get_results(self):
        res = self.solver.output.get_results(self.datadir)
        written = os.path.join(self.workdir, "pos.vasp")
        res.structure.to(fmt="POSCAR", filename=written)
        # guards the argument order: a swapped call writes ./POSCAR instead
        self.assertTrue(os.path.exists(written))
        ref = Structure.from_file(os.path.join(self.datadir, "..", "pos.vasp"))
        ref_energy = -1039.9018832347706
        self.assertTrue(res.structure.matches(ref))
        self.assertTrue(np.isclose(res.energy, ref_energy))

    def test_missing_output_raises(self):
        # a missing pwscf.save is reported as an exception, not by exiting the process
        with self.assertRaises(SolverOutputError) as cm:
            self.solver.output.get_results(os.path.join(self.workdir, "no_such_run"))
        self.assertIn("data-file-schema.xml", str(cm.exception))
        self.assertIsInstance(cm.exception.__cause__, FileNotFoundError)

    def test_broken_output_raises(self):
        # an unparseable data-file-schema.xml (an interrupted run) as well
        broken = os.path.join(self.workdir, "broken", "pwscf.save")
        os.makedirs(broken, exist_ok=True)
        with open(os.path.join(broken, "data-file-schema.xml"), "w") as f:
            f.write("<qes:espresso><output><atomic_struc")
        with self.assertRaises(SolverOutputError) as cm:
            self.solver.output.get_results(os.path.join(self.workdir, "broken"))
        self.assertIn("broken", str(cm.exception))

    def test_incomplete_but_well_formed_output_raises(self):
        broken = os.path.join(self.workdir, "incomplete", "pwscf.save")
        os.makedirs(broken, exist_ok=True)
        with open(os.path.join(broken, "data-file-schema.xml"), "w") as f:
            f.write("<espresso><output/></espresso>")
        with self.assertRaises(SolverOutputError) as cm:
            self.solver.output.get_results(os.path.join(self.workdir, "incomplete"))
        self.assertIn("incomplete", str(cm.exception))
        self.assertIsNotNone(cm.exception.__cause__)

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
        res = PwInputFile(os.path.join(self.workdir, "scf.in"))
        ref = PwInputFile(os.path.join(self.datadir, "scf.in"))

        res.namelists["CONTROL"]["pseudo_dir"] = ref.namelists["CONTROL"]["pseudo_dir"]
        res.namelists["CONTROL"]["outdir"] = ref.namelists["CONTROL"]["outdir"]

        self.assertEqual(res.namelists, ref.namelists)

        self.assertTrue(
            np.allclose(res.cell_parameters["cell"], ref.cell_parameters["cell"])
        )
        self.assertTrue(
            np.allclose(
                res.atomic_positions["positions"], ref.atomic_positions["positions"]
            )
        )
        self.assertEqual(
            res.atomic_positions["fixed_coords"], ref.atomic_positions["fixed_coords"]
        )

    def test_cl_algs(self):
        nprocs = 2
        nthreads = 4
        workdir = "work"
        res = self.solver.input.cl_args(nprocs, nthreads, workdir)
        self.assertEqual(res, ["-in", os.path.join(workdir, "scf.in")])
