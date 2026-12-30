"""MACE training data and checkpoint deployment."""

import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np
from pymatgen.core import Structure
import yaml

from abics.applications.latgas_abinitio_interface.base_trainer import get_trainer_class


@unittest.skipUnless(importlib.util.find_spec("ase"), "ASE is optional")
class TestMaceTrainer(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(tmp.name)
        self.structures = [
            Structure(np.eye(3) * 8, ["Mg", "O"], [[0, 0, 0], [0.25 + i * 0.01, 0, 0]])
            for i in range(10)
        ]
        self.energies = [-10.0 + i * 0.05 for i in range(10)]
        self.forces = [[0.25, -0.5, 0.75], [-0.25, 0.5, -0.75]]
        self.structures[0].add_site_property("forces", self.forces)
        self.trainer = get_trainer_class("mace")(
            self.structures, self.energies, "inputs", "template", "",
            {"train": "mace_run_train"},
        )

    def generate(self, latgas_mode=True):
        self.trainer.prepare(latgas_mode=latgas_mode)
        self.trainer.generate_run()
        self.trainer.generate_wait()

    def test_on_lattice_energies_only(self):
        from ase.io import read

        self.generate()
        frames = read("generate/structure.xyz", index=":")
        self.assertEqual(len(frames), len(self.structures))
        for i, atoms in enumerate(frames):
            self.assertIsNone(read(f"maceXSF/structure.{i}.xsf").calc)
            self.assertEqual(set(atoms.calc.results), {"energy"})
            self.assertNotIn("REF_forces", atoms.arrays)
            self.assertAlmostEqual(atoms.get_potential_energy(), self.energies[i])
            for key in ("REF_energy", "energy_mace"):
                self.assertAlmostEqual(atoms.info[key], self.energies[i])
            np.testing.assert_allclose(atoms.positions, self.structures[i].cart_coords)

    def test_off_lattice_preserves_only_supplied_forces(self):
        from ase.io import read

        # A measured zero is different from a missing force label.
        self.structures[2].add_site_property("forces", np.zeros((2, 3)))
        self.generate(latgas_mode=False)
        frames = read("generate/structure.xyz", index=":")
        np.testing.assert_allclose(read("maceXSF/structure.0.xsf").get_forces(), self.forces)
        np.testing.assert_allclose(frames[0].get_forces(), self.forces)
        np.testing.assert_allclose(frames[0].arrays["REF_forces"], self.forces)
        self.assertAlmostEqual(frames[0].info["REF_energy"], self.energies[0])
        self.assertIsNone(read("maceXSF/structure.1.xsf").calc)
        self.assertEqual(set(frames[1].calc.results), {"energy"})
        self.assertNotIn("REF_forces", frames[1].arrays)
        np.testing.assert_array_equal(frames[2].arrays["REF_forces"], np.zeros((2, 3)))

    def test_invalid_labels(self):
        self.structures[0].add_site_property("forces", [[np.nan, 0, 0], [0, 0, 0]])
        with self.assertRaisesRegex(ValueError, "Invalid reference forces"):
            self.trainer.prepare(latgas_mode=False)
        self.energies[0] = np.nan
        with self.assertRaisesRegex(ValueError, "Non-finite reference energy"):
            self.generate()

    def test_custom_directories_and_optional_inputs(self):
        Path("inputs").mkdir()
        Path("inputs/extra").write_text("data")
        cwd = Path.cwd()
        self.trainer.prepare(st_dir="data/xsf")
        self.trainer.generate_run(xsfdir="data/xsf", generate_dir="data/generated")
        self.trainer.generate_wait()
        self.assertEqual(Path.cwd(), cwd)
        self.assertEqual(Path("data/generated/extra").read_text(), "data")
        self.assertTrue(Path("data/generated/structure.xyz").is_file())

    @unittest.skipUnless(shutil.which("mace_run_train"), "MACE is optional")
    def test_train_and_fine_tune(self):
        from abics.applications.latgas_abinitio_interface.mace import MaceSolver

        example = Path(__file__).resolve().parents[1] / "examples/active_learning_qe"
        config = yaml.safe_load((example / "mace_train_input/train/input.yaml").read_text())
        config.update(max_num_epochs=1, batch_size=3, valid_batch_size=1)
        # Fine-tune a small local checkpoint so the test needs no model download.
        scratch = dict(config, E0s="average", hidden_irreps="8x0e", r_max=3.5)
        del scratch["foundation_model"], scratch["multiheads_finetuning"]
        Path("template").mkdir()

        def train_and_reload(settings, destination):
            Path("template/input.yaml").write_text(yaml.safe_dump(settings))
            self.generate()
            log = Path("train/stdout").resolve()
            try:
                self.trainer.train()
            except subprocess.CalledProcessError:
                self.fail(log.read_text())
            self.trainer.new_baseinput(destination)
            solver = MaceSolver(None, False, False, 0.02, "cpu")
            solver.input.from_directory(destination)
            solver.input.update_info_by_structure(self.structures[0])
            solver.calculate_energy(None, ".")
            self.assertTrue(np.isfinite(solver.output.ene))

        train_and_reload(scratch, "scratch")
        config["foundation_model"] = str(Path("scratch/deployed.model").resolve())
        train_and_reload(config, "fine")
