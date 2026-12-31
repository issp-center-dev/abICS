"""Energy-only training for on-lattice CHGNet models."""

import importlib.util
from itertools import product
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import yaml
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_trainer import get_trainer_class


@unittest.skipUnless(importlib.util.find_spec("chgnet"), "CHGNet is optional")
class TestCHGNetTrainer(unittest.TestCase):
    def setUp(self):
        example = Path(__file__).resolve().parents[1] / "examples/active_learning_qe"
        template = example / "chgnet_train_input/train/input.yaml"
        self.config = yaml.safe_load(template.read_text())
        self.config.update(epochs=1, train_ratio=0.8, val_ratio=0.1, learning_rate=1e-4)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(tmp.name)
        Path("template").mkdir()
        self.structures = [
            Structure(np.eye(3) * 5, ["Mg", "O"], [[0, 0, 0], [0.35 + i * 0.01, 0, 0]])
            for i in range(10)
        ]
        self.energies = [-10.0 + i * 0.05 for i in range(10)]

    def generate(self, latgas_mode=True):
        Path("template/input.yaml").write_text(yaml.safe_dump(self.config))
        trainer = get_trainer_class("chgnet")(
            self.structures, self.energies, "", "template", "", {}
        )
        trainer.prepare(latgas_mode=latgas_mode)
        trainer.generate_run()
        trainer.generate_wait()
        return trainer

    def test_off_lattice_forces_survive_conversion(self):
        from ase.io import read

        forces = [[0.25, -0.5, 0.75], [-0.25, 0.5, -0.75]]
        self.structures[0].add_site_property("forces", forces)
        self.generate(latgas_mode=False)
        frames = read("generate/structure.xyz", index=":")
        np.testing.assert_allclose(read("chgnetXSF/structure.0.xsf").get_forces(), forces)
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
            self.assertIsNone(read(f"chgnetXSF/structure.{i}.xsf").calc)
            self.assertEqual(set(atoms.calc.results), {"energy"})
            self.assertAlmostEqual(atoms.get_potential_energy(), self.energies[i])
            np.testing.assert_allclose(atoms.positions, self.structures[i].cart_coords)

    def test_nonfinite_energy_is_rejected(self):
        self.energies[0] = np.nan
        with self.assertRaisesRegex(ValueError, "Non-finite reference energy"):
            self.generate()

    def test_atomref_composition_rank_and_training_split(self):
        import torch
        from chgnet.model.model import CHGNet
        from torch.utils.data import DataLoader, SubsetRandomSampler

        from abics.applications.latgas_abinitio_interface import chgnet_trainer

        model = CHGNet()

        def record(numbers, energy):
            graph = SimpleNamespace(atomic_number=torch.tensor(numbers))
            return graph, {"e": energy}

        # The last record is held out. Including it would bias both fits.
        data = [record([12, 13, 13, 8, 8, 8], -6.0)] * 36
        data += [record([12, 13, 13], -4.0), record([12], -2.0), record([8], 100.0)]
        for size, rank in [(36, 1), (38, 3)]:
            with self.subTest(size=size):
                loader = DataLoader(data, sampler=SubsetRandomSampler(range(size)))
                with self.assertLogs(chgnet_trainer.logger, level="INFO") as log:
                    chgnet_trainer._fit_atomref(model, loader, finetuning=False)
                self.assertIn(f"rank {rank} for 3 elements", log.output[0])
                graphs, labels = zip(*data[:size])
                np.testing.assert_allclose(
                    model.composition_model(graphs).detach().numpy(),
                    [t["e"] for t in labels],
                    atol=1e-6,
                )

    def test_residual_fit_preserves_unconstrained_directions(self):
        import torch
        from chgnet.model.model import CHGNet
        from torch.utils.data import DataLoader, SubsetRandomSampler

        from abics.applications.latgas_abinitio_interface.chgnet_trainer import (
            _fit_atomref,
        )

        model = CHGNet.load(use_device="cpu")
        mg_o = self.structures[0]
        mg_al_o = mg_o.copy()
        mg_al_o.append("Al", [0.5, 0.5, 0.5])
        graphs = [model.graph_converter(s) for s in (mg_o, mg_al_o)]
        with torch.no_grad():
            predictions = model.predict_graph(graphs, task="e")
        data = [
            (graphs[0], {"e": float(predictions[0]["e"]) + 0.3}),
            (graphs[1], {"e": float(predictions[1]["e"]) + 0.1}),
            (graphs[0], {"e": 100.0}),  # held out
        ]
        weights = model.composition_model.fc.weight
        original = weights.detach().clone()
        for indices in ([0], [1, 0]):
            with self.subTest(indices=indices):
                with torch.no_grad():
                    weights.copy_(original)
                model.train()
                loader = DataLoader(data, sampler=SubsetRandomSampler(indices))
                _fit_atomref(model, loader, finetuning=True)
                self.assertTrue(model.training)
                # Mg and O always occur together, so their difference must be preserved.
                expected = original.clone()
                expected[0, [11, 7]] += 0.3
                if 1 in indices:
                    expected[0, 12] -= 0.3
                torch.testing.assert_close(weights, expected, rtol=0, atol=2e-6)

    def test_finetuning_requires_boolean(self):
        for value in ("false", "true", 0, 1, None):
            with self.subTest(value=value):
                self.config["finetuning"] = value
                with self.assertRaisesRegex(ValueError, "finetuning must be a boolean"):
                    self.generate()

    def test_fit_atomref_requires_boolean(self):
        self.config["fit_atomref"] = "False"
        with self.assertRaisesRegex(ValueError, "fit_atomref"):
            self.generate()

    def test_fit_atomref_defaults(self):
        self.config.pop("fit_atomref", None)
        for finetuning in (False, True):
            with self.subTest(finetuning=finetuning):
                self.config["finetuning"] = finetuning
                params = self.generate().chgnet_params
                self.assertIs(params["fit_atomref"], not finetuning)

    def test_incompatible_model_is_rejected(self):
        self.config["finetuning"] = False
        for key, value in [("is_intensive", False), ("composition_model", None)]:
            with self.subTest(key=key):
                self.config["model_params"][key] = value
                with self.assertRaisesRegex(ValueError, "per-atom energies"):
                    self.generate().train()
                del self.config["model_params"][key]

    def test_empty_validation_set_is_rejected(self):
        # CHGNet rounds 5% of the ten structures down to zero.
        self.config.update(train_ratio=0.9, val_ratio=0.05)
        trainer = self.generate()
        with self.assertRaisesRegex(ValueError, "Empty CHGNet validation set.*val_ratio"):
            trainer.train()
        self.assertFalse(trainer.is_trained)
        self.assertFalse(Path("train/chgnet_out").exists())

    def test_epochs_must_be_a_positive_integer(self):
        for value in (0, -1, True, False, 1.0, "1", None):
            with self.subTest(epochs=value):
                self.config["epochs"] = value
                with self.assertRaisesRegex(ValueError, "epochs must be a positive integer"):
                    self.generate()

    def test_training_requires_one_fresh_best_energy_checkpoint(self):
        from chgnet.trainer import Trainer

        self.config.update(finetuning=False, fit_atomref=False)
        stale = Path("template/chgnet_out/bestE_old.pth.tar")
        stale.parent.mkdir()
        stale.write_bytes(b"stale")
        for contents, error in [
            ([], "found 0"),
            ([b""], "nonempty"),
            ([b"first", b"second"], "found 2"),
        ]:
            with self.subTest(contents=contents):
                trainer = self.generate()

                def save(*args, save_dir, **kwargs):
                    output = Path(save_dir)
                    self.assertFalse(output.exists())
                    output.mkdir()
                    (output / "bestE_log.txt").touch()
                    (output / "bestF_epoch0.pth.tar").touch()
                    for i, data in enumerate(contents):
                        (output / f"bestE_epoch{i}.pth.tar").write_bytes(data)

                with patch.object(Trainer, "train", save):
                    with self.assertRaisesRegex(RuntimeError, error):
                        trainer.train()
                self.assertFalse(trainer.is_trained)
                self.assertEqual(stale.read_bytes(), b"stale")

    def test_deployment_rechecks_checkpoint_and_failed_retry(self):
        from chgnet.trainer import Trainer

        self.config.update(finetuning=False, fit_atomref=False)
        trainer = self.generate()
        cwd = Path.cwd()
        train = Path("nested/train")
        trainer.train(train)
        trainer.new_baseinput("baseinput", train)
        self.assertEqual(Path.cwd(), cwd)

        (checkpoint,) = (train / "chgnet_out").glob("bestE_*.pth.tar")
        deployed = Path("baseinput/deployed.pth.tar")
        config = Path("baseinput/input.yaml")
        self.assertEqual(deployed.read_bytes(), checkpoint.read_bytes())
        deployed.write_bytes(b"previous model")
        config.write_text("previous config")
        with self.assertRaisesRegex(ValueError, "training directory"):
            trainer.new_baseinput("baseinput", "another_train")
        extra = checkpoint.with_name("bestE_extra.pth.tar")
        extra.write_bytes(b"extra")
        with self.assertRaisesRegex(RuntimeError, "found 2"):
            trainer.new_baseinput("baseinput", train)
        extra.unlink()
        checkpoint.write_bytes(b"replacement")
        with self.assertRaisesRegex(RuntimeError, "changed since training"):
            trainer.new_baseinput("baseinput", train)
        checkpoint.unlink()
        with self.assertRaisesRegex(RuntimeError, "found 0"):
            trainer.new_baseinput("baseinput", train)

        trainer.generate_run()
        trainer.generate_wait()
        with patch.object(Trainer, "train", side_effect=RuntimeError("training failed")):
            with self.assertRaisesRegex(RuntimeError, "training failed"):
                trainer.train(train)
        self.assertFalse(trainer.is_trained)
        with self.assertRaisesRegex(RuntimeError, "have to train"):
            trainer.new_baseinput("baseinput", train)
        self.assertEqual(deployed.read_bytes(), b"previous model")
        self.assertEqual(config.read_text(), "previous config")
        self.assertEqual(Path.cwd(), cwd)

    def test_one_epoch(self):
        import torch
        from chgnet.model.model import CHGNet

        from abics.applications.latgas_abinitio_interface import chgnet_trainer

        for finetuning, fit_atomref in product((False, True), repeat=2):
            with self.subTest(finetuning=finetuning, fit_atomref=fit_atomref):
                self.config["finetuning"] = finetuning
                self.config["fit_atomref"] = fit_atomref
                trainer = self.generate()
                loader = chgnet_trainer.get_train_val_test_loader
                with patch.object(
                    chgnet_trainer, "get_train_val_test_loader", wraps=loader
                ) as load, patch.object(
                    chgnet_trainer, "_fit_atomref", wraps=chgnet_trainer._fit_atomref
                ) as fit:
                    trainer.train()
                dataset = load.call_args.args[0]
                self.assertEqual(len(dataset), len(self.structures))
                for i, (_, labels) in enumerate(dataset):
                    self.assertEqual(set(labels), {"e"})
                    self.assertAlmostEqual(
                        labels["e"], self.energies[i] / len(self.structures[i])
                    )
                trainer.new_baseinput("baseinput")
                path = "baseinput/deployed.pth.tar"
                checkpoint = torch.load(path, map_location="cpu", weights_only=True)
                self.assertEqual(checkpoint["trainer_args"]["targets"], "e")
                history = checkpoint["training_history"]
                self.assertEqual(set(history), {"e"})
                for split in ("train", "val", "test"):
                    self.assertTrue(np.isfinite(history["e"][split]).all())
                model = CHGNet.from_file(path)
                weights = model.composition_model.fc.weight.detach().cpu()
                if not fit_atomref:
                    fit.assert_not_called()
                    initial = CHGNet.load(use_device="cpu") if finetuning else CHGNet()
                    self.assertTrue(
                        torch.equal(weights, initial.composition_model.fc.weight)
                    )
                else:
                    fit.assert_called_once()
                    indices = fit.call_args.args[1].sampler.indices
                    expected = np.mean([self.energies[i] / 2 for i in indices])
                    if finetuning:
                        initial = CHGNet.load(use_device="cpu")
                        with torch.no_grad():
                            pred = initial.predict_graph(
                                [dataset[i][0] for i in indices], task="e"
                            )
                        shift = expected - np.mean([float(p["e"]) for p in pred])
                        expected = (
                            initial.composition_model.fc.weight[0, [11, 7]] + shift
                        )
                    np.testing.assert_allclose(weights[0, [11, 7]], expected, atol=1e-5)
                result = model.predict_structure(self.structures[0], task="e")
                self.assertTrue(np.isfinite(result["e"]))
