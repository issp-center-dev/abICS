"""Energy-only training for on-lattice SevenNet models."""

import csv
import filecmp
import importlib.util
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import yaml
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_trainer import get_trainer_class


@unittest.skipUnless(importlib.util.find_spec("ase"), "ASE is optional")
class TestSevennetTrainer(unittest.TestCase):
    def setUp(self):
        example = Path(__file__).resolve().parents[1] / "examples/active_learning_qe"
        template = example / "sevennet_train_input/train/input.yaml"
        self.config = yaml.safe_load(template.read_text())
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(tmp.name)
        Path("template").mkdir()
        self.structures = [
            Structure(np.eye(3) * 6, ["Mg", "O"], [[0, 0, 0], [0.3 + i * 0.01, 0, 0]])
            for i in range(10)
        ]
        self.energies = [-10.0 + i * 0.05 for i in range(10)]
        self.trainer = get_trainer_class("sevennet")(
            self.structures, self.energies, "", "template", "", {"train": "sevenn"}
        )

    def generate(self, latgas_mode=True):
        self.trainer.prepare(latgas_mode=latgas_mode)
        self.trainer.generate_run()
        self.trainer.generate_wait()

    def test_off_lattice_forces_survive_conversion(self):
        from ase.io import read

        forces = [[0.25, -0.5, 0.75], [-0.25, 0.5, -0.75]]
        self.structures[0].add_site_property("forces", forces)
        self.generate(latgas_mode=False)
        frames = read("generate/structure.xyz", index=":")
        np.testing.assert_allclose(read("sevennetXSF/structure.0.xsf").get_forces(), forces)
        np.testing.assert_allclose(frames[0].get_forces(), forces)
        self.assertAlmostEqual(frames[0].get_potential_energy(), self.energies[0])
        self.assertEqual(set(frames[1].calc.results), {"energy"})

    def test_only_energy_is_written(self):
        from ase.io import read

        self.structures[0].add_site_property("forces", [[1, 0, 0], [-1, 0, 0]])
        self.generate()
        frames = read("generate/structure.xyz", index=":")
        self.assertEqual(len(frames), len(self.structures))
        for i, atoms in enumerate(frames):
            self.assertIsNone(read(f"sevennetXSF/structure.{i}.xsf").calc)
            self.assertEqual(set(atoms.calc.results), {"energy"})
            self.assertAlmostEqual(atoms.get_potential_energy(), self.energies[i])
            np.testing.assert_allclose(atoms.positions, self.structures[i].cart_coords)

    def test_missing_energy_is_rejected(self):
        self.energies[0] = np.nan
        with self.assertRaisesRegex(ValueError, "Non-finite reference energy"):
            self.generate()

    def test_incompatible_input_is_rejected_before_training(self):
        self.generate()
        self.config["train"].pop("continue")
        for section, key, value in [
            ("train", "epoch", 0),
            ("train", "force_loss_weight", 0.1),
            ("train", "is_train_stress", True),
            ("data", "data_format_args", {}),
            ("data", "scale", "force_rms"),
            ("data", "scale", 0.0),
        ]:
            with self.subTest(key=key):
                old = self.config[section][key]
                self.config[section][key] = value
                Path("template/input.yaml").write_text(yaml.safe_dump(self.config))
                with self.assertRaisesRegex(ValueError, key):
                    self.trainer.train()
                self.config[section][key] = old

    def test_constant_energy_per_atom_requires_fixed_scale(self):
        self.energies[:] = [-10.0] * len(self.energies)
        self.generate()
        self.config["train"].pop("continue")
        self.config["data"]["scale"] = "per_atom_energy_std"
        Path("template/input.yaml").write_text(yaml.safe_dump(self.config))
        with self.assertRaisesRegex(ValueError, "constant energy per atom"):
            self.trainer.train()

    def train_with_checkpoints(self, outputs, curve=None):
        self.generate()
        Path("template/input.yaml").write_text(yaml.safe_dump(self.config))

        def write_outputs(*args, cwd, **kwargs):
            for name, data in outputs.items():
                (cwd / f"checkpoint_{name}.pth").write_bytes(data)
            if curve is not None:
                (cwd / "lc0.csv").write_text(curve)

        with patch("subprocess.run", side_effect=write_outputs):
            self.trainer.train()

    def test_best_precedes_final_checkpoint(self):
        self.config["train"]["epoch"] = 3
        self.train_with_checkpoints({0: b"initial", "best": b"best", 3: b"final"})
        self.trainer.new_baseinput("baseinput")
        self.assertEqual(Path("baseinput/deployed.pth").read_bytes(), b"best")

    def test_final_checkpoint_fallback(self):
        # A checkpoint supplied for continuation is not a result of this run.
        Path("template/checkpoint_best.pth").write_bytes(b"old best")
        Path("template/lc.csv").write_text("epoch,lr\n2,0.01\n")
        del self.config["train"]["epoch"]
        self.train_with_checkpoints(
            {2: b"intermediate", 3: b"final"}, curve="epoch,lr\n2,0.01\n3,0.01\n"
        )
        with self.assertWarnsRegex(UserWarning, "checkpoint_3.pth"):
            self.trainer.new_baseinput("baseinput")
        self.assertEqual(Path("baseinput/deployed.pth").read_bytes(), b"final")

    def test_missing_checkpoint_preserves_deployment(self):
        self.config["train"].update(epoch=3, per_epoch=2)
        Path("template/checkpoint_3.pth").write_bytes(b"old final")
        self.train_with_checkpoints({0: b"initial", 2: b"intermediate"})
        base = Path("baseinput")
        base.mkdir()
        (base / "deployed.pth").write_bytes(b"previous model")
        (base / "input.yaml").write_bytes(b"previous settings")
        with self.assertRaisesRegex(RuntimeError, "per_epoch"):
            self.trainer.new_baseinput(base)
        self.assertEqual((base / "deployed.pth").read_bytes(), b"previous model")
        self.assertEqual((base / "input.yaml").read_bytes(), b"previous settings")

    @unittest.skipUnless(shutil.which("sevenn"), "SevenNet is optional")
    def test_one_epoch(self):
        self.config["train"]["epoch"] = 1
        for mode in ("fine-tune", "from scratch"):
            with self.subTest(mode=mode):
                if mode == "from scratch":
                    self.config["train"].pop("continue")
                    self.config["train"]["per_epoch"] = 5
                self.generate()
                Path("template/input.yaml").write_text(yaml.safe_dump(self.config))
                self.trainer.train()
                self.trainer.new_baseinput("baseinput")
                self.assertTrue(
                    filecmp.cmp(
                        "baseinput/deployed.pth", "train/checkpoint_best.pth", shallow=False
                    )
                )
                with open("train/lc.csv") as f:
                    row = next(csv.DictReader(f))
                for split in ("trainset", "validset"):
                    self.assertTrue(np.isfinite(float(row[f"{split}_TotalLoss"])))
