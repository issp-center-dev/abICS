"""Regression for #107: the reader's System.Name must match the current stage."""
import os
import importlib
import shutil
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from abics.scripts import activelearn as script
from abics.applications.latgas_abinitio_interface.openmx import OpenMXSolver, OpenMXInputFile

DATA = Path(__file__).resolve().parent / "data" / "openmx"


def make_templates(root):
    """Use the real OpenMX parser and the repository's recorded outputs."""
    result = []
    source = (DATA / "baseinput" / "base.dat").read_text()
    for i, name in enumerate(("Al", "Second")):
        template = root / f"template{i}"
        template.mkdir()
        text = source.replace("System.Name                      Al",
                              f"System.Name                      {name}")
        (template / "base.dat").write_text(text + f"\nDATA.PATH {DATA / 'DFT_DATA19'}\n")
        result.append(str(template))
    return result


def copy_outputs(stage, name):
    stage.mkdir(parents=True, exist_ok=True)
    for suffix in (".out", ".dat#", ".xyz"):
        shutil.copyfile(DATA / "output" / ("Al" + suffix), stage / (name + suffix))


class TestStagedOpenMXNames(unittest.TestCase):
    def invoke(self, root, params):
        # Imported here: the integrated launcher test imports this module's
        # helpers and must not initialize MPI before it starts its solver runs.
        from mpi4py import MPI

        cwd = os.getcwd()
        try:
            os.chdir(root)
            mpi_module = script if hasattr(script, "RX_MPI_init") else importlib.import_module("abics.sampling.mc_mpi")
            with patch.object(mpi_module, "RX_MPI_init", return_value=MPI.COMM_SELF), \
                 patch.object(script.DFTConfigParams, "from_dict",
                              return_value=SimpleNamespace(supercell=[1, 1, 1])), \
                 patch.object(script, "defect_config"):
                with self.assertRaises(SystemExit) as stopped:
                    script.main_impl(params)
                self.assertEqual(stopped.exception.code, 0)
        finally:
            os.chdir(cwd)

    def check_cycle(self, step):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            templates = make_templates(root)
            solver = OpenMXSolver("")
            solver.input.from_directory(templates[0])
            ref = solver.output.get_results(str(DATA / "output"))
            replica = root / f"AL{step}" / "0"
            for i in range(2):
                inp = replica / f"input{i}"
                copy_outputs(inp / "baseinput0", "Al")
                ref.structure.to(fmt="POSCAR", filename=str(inp / "initial.vasp"))
            if step:
                mc = root / "MC0" / "0"
                mc.mkdir(parents=True)
                (root / "ALloop.progress").write_text("AL0\ntrain0\nMC0\n")
                (mc / "obs.dat").write_text("# $1: step\n# $2: kT\n# $3: energy_internal\n0 1 -1\n1 1 -2\n")
                np.save(mc / "obs_save.npy", np.array([[-1.], [-2.]]))
            params = {
                "mlref": {"nreplicas": 1, "ndata": 2, "solver": {
                    "type": "openmx", "base_input_dir": templates, "perturb": 0}},
                "sampling": {"solver": {"type": "openmx"}},
                "config": {}, "train": {"type": "aenet", "exe_command": "dummy"},
            }
            # First collection parses Al.* for BOTH samples and writes Second.dat.
            self.invoke(root, params)
            self.assertEqual((replica.parent / "baseinput.progress").read_text().strip(), "0")
            self.assertFalse((replica / "energy_corr.dat").exists())
            for i in range(2):
                stage = replica / f"input{i}" / "baseinput1"
                self.assertEqual(OpenMXInputFile(stage / "Second.dat")["System.Name"], ["Second"])
                self.assertFalse((stage / "Al.dat").exists())
                copy_outputs(stage, "Second")
            # A fresh invocation must load the final stage, not the first template.
            self.invoke(root, params)
            self.assertEqual((root / "ALloop.progress").read_text().splitlines()[-1], f"AL{step}")
            rows = np.loadtxt(replica / "energy_corr.dat")
            np.testing.assert_allclose(rows[:, 1], [ref.energy, ref.energy])
            np.testing.assert_array_equal(rows[:, 2], [0, 1])

    def test_al0_intermediate_and_final(self):
        self.check_cycle(0)

    def test_al1_intermediate_and_final(self):
        self.check_cycle(1)
