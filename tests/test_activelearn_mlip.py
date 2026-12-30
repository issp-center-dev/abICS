"""Exercise native references without installing any ML packages."""

import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
import toml
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface import activelearn_integrated as integrated
from abics.applications.latgas_abinitio_interface import activelearn_mlip as mlip
from abics.applications.latgas_abinitio_interface.params import ALParams
from abics.applications.latgas_abinitio_interface.pretrained import pretrained_models
from abics.scripts import activelearn
from tests.test_activelearn import write_mc_replica


class TestNativeReferences(unittest.TestCase):
    def setUp(self):
        config = Path(__file__).parent / "integration/active_learn_aenet/input.toml"
        self.root = toml.load(config)
        self.options = {"type": "mace", "pretrained": "small", "perturb": 0.01}
        self.root["mlref"].update(exec_mode="integrated", nreplicas=1, ndata=2,
                                  solver=self.options, integrated={"retries": 0})
        temp = tempfile.TemporaryDirectory(prefix="native references ")
        self.addCleanup(temp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(temp.name)
        self.checkpoint = Path("small.model")
        self.checkpoint.write_bytes(b"weights")
        self.solver = Mock()
        self.seen = []
        self.solver.input.update_info_by_structure.side_effect = self.update
        self.solver.output.get_results.side_effect = lambda directory: (-7.5, self.seen[-1].copy())
        for obj, attr, value in (
            (mlip, "create_solver", Mock(return_value=self.solver)),
            (mlip, "resolve_pretrained_checkpoint", Mock(return_value=str(self.checkpoint))),
            (integrated, "launched_by_mpi", lambda: False),
            (integrated, "require_libensemble", Mock(side_effect=AssertionError)),
        ):
            context = patch.object(obj, attr, value)
            context.start()
            self.addCleanup(context.stop)

    def update(self, structure):
        structure = structure.copy()
        if self.options.get("ignore_species"):
            structure.remove_species(self.options["ignore_species"])
        self.seen.append(structure)

    def step(self):
        return integrated.run_integrated_step(self.root)

    def test_shared_model_and_relaxation_settings(self):
        stages = [{"optimizer": "fire", "optimizer_options": {"dt": 0.03}},
                  {"optimizer": "BFGS", "fmax": 0.04}]
        params = ALParams.from_dict({"type": "sevennet", "pretrained": "7net-mf-0",
                                     "modal": "PBE", "relax_cell": True, "relaxation_stages": stages})
        self.assertEqual(params.modal, "PBE")
        self.assertTrue(params.relax_cell)
        self.assertEqual(params.relaxation_stages[0].optimizer, "FIRE")
        self.assertEqual(params.relaxation_stages[1].fmax, 0.04)
        for invalid in ({"use_pretrained": False}, {"base_input_dir": ["a", "b"]},
                        {"run_scheme": "subprocess"}, {"relax": "false"}, {"only_input": True}):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                ALParams.from_dict({"type": "chgnet", **invalid})

    def test_independent_models(self):
        self.assertEqual(pretrained_models(self.root), [])
        self.assertEqual(pretrained_models(self.root, include_reference=True), [("mace", "small")])
        self.root["observer"] = {"solver": [dict(self.options)]}
        self.assertEqual(pretrained_models(self.root, include_reference=True), [("mace", "small")])
        self.options.clear()
        self.options.update(type="chgnet", use_pretrained=False, checkpoint="small.model")
        self.step()
        mlip.resolve_pretrained_checkpoint.assert_not_called()
        params = mlip.create_solver.call_args.args[1]
        self.assertEqual(params.checkpoint, str(self.checkpoint.resolve()))

    def test_invalid_execution_and_missing_checkpoint(self):
        self.root["mlref"]["exec_mode"] = "staged"
        with self.assertRaisesRegex(SystemExit, "integrated"):
            activelearn.main_impl(self.root)
        for option in ("nworkers", "timeout", "scratch_dir"):
            self.root["mlref"]["integrated"] = {option: 2}
            with self.assertRaisesRegex(ValueError, option):
                self.step()
        self.root["mlref"]["integrated"] = {}
        mlip.resolve_pretrained_checkpoint.side_effect = FileNotFoundError("missing model")
        with self.assertRaisesRegex(FileNotFoundError, "missing model"):
            self.step()
        self.assertFalse(Path("AL0").exists())
        mlip.create_solver.assert_not_called()

    def test_one_model_per_step(self):
        self.root["mlref"]["nreplicas"] = 2
        self.assertEqual(self.step(), 0)
        self.solver.input.from_directory.assert_called_once()
        self.assertEqual(len(self.seen), 4)
        for rank in range(2):
            rows = np.loadtxt(f"AL0/{rank}/energy_corr.dat")
            self.assertTrue(np.isnan(rows[:, 0]).all())
            np.testing.assert_equal(rows[:, 1:], [[-7.5, 0], [-7.5, 1]])
        self.assertFalse(Path("baseinput").exists())
        self.assertEqual(Path("ALloop.progress").read_text(), "AL0\n")

    def test_seed_reproduces_prepared_inputs(self):
        self.step()
        Path("repeat").mkdir()
        os.chdir("repeat")
        try:
            self.checkpoint.write_bytes(b"weights")
            self.step()
        finally:
            os.chdir("..")
        for i in range(2):
            np.testing.assert_array_equal(self.seen[i].frac_coords, self.seen[i + 2].frac_coords)

    def fail_second(self):
        self.solver.path_to_solver.side_effect = [None, RuntimeError("did not converge")]
        with self.assertRaises(integrated.IntegratedStepError):
            self.step()
        self.assertFalse(Path("ALloop.progress").exists())
        self.assertFalse(Path("AL0/0/energy_corr.dat").exists())
        self.solver.path_to_solver.side_effect = None

    def test_resume_reuses_only_complete_results_and_exact_positions(self):
        self.fail_second()
        self.step()
        self.assertEqual(len(self.seen), 3)
        np.testing.assert_array_equal(self.seen[1].frac_coords, self.seen[2].frac_coords)
        np.testing.assert_array_equal(self.seen[1].site_properties["seldyn"], self.seen[2].site_properties["seldyn"])

    def test_restart_rejects_changed_model_settings_or_input(self):
        self.fail_second()
        self.checkpoint.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            self.step()
        self.checkpoint.write_bytes(b"weights")
        self.options["fmax"] = 0.5
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            self.step()
        del self.options["fmax"]
        Path("AL0/0/input1/baseinput0/input.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            self.step()
        self.assertEqual(len(self.seen), 2)

    def test_damaged_result_is_recomputed(self):
        self.fail_second()
        Path("AL0/0/input0/baseinput0/result.json").unlink()
        self.step()
        self.assertEqual(len(self.seen), 4)

    def test_result_from_another_task_is_recomputed(self):
        self.fail_second()
        for name in (integrated.DONE_MARKER, "result.json"):
            shutil.copy(Path("AL0/0/input0/baseinput0") / name, "AL0/0/input1/baseinput0")
        self.step()
        self.assertEqual(len(self.seen), 3)

    def test_retry_uses_same_input_and_calculator(self):
        self.root["mlref"]["integrated"]["retries"] = 1
        self.solver.path_to_solver.side_effect = [RuntimeError("temporary failure"), None, None]
        self.step()
        self.solver.input.from_directory.assert_called_once()
        self.assertEqual(len(self.seen), 3)
        np.testing.assert_array_equal(self.seen[0].frac_coords, self.seen[1].frac_coords)

    def test_missing_constraints_stop_before_evaluation(self):
        write_mc_replica("MC0/0", [-10, -11, -12])
        Path("ALloop.progress").write_text("AL0\ntrain\nMC0\n")
        base = self.root["config"]["base_structure"][0]
        base["relaxation"] = [[False] * 3] * len(base["coords"])
        with self.assertRaisesRegex(ValueError, "Missing Cartesian constraints"):
            self.step()
        self.assertEqual(self.seen, [])

    def test_restart_rejects_changed_mc_energy(self):
        write_mc_replica("MC0/0", [-10, -11, -12])
        Path("ALloop.progress").write_text("AL0\ntrain\nMC0\n")
        self.solver.path_to_solver.side_effect = [None, RuntimeError("interrupted")]
        with self.assertRaises(integrated.IntegratedStepError):
            self.step()
        obs = Path("MC0/0/obs.dat")
        obs.write_text(obs.read_text().replace("-12", "-13"))
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            self.step()
        self.assertEqual(len(self.seen), 2)
        self.assertEqual(Path("ALloop.progress").read_text(), "AL0\ntrain\nMC0\n")

    def test_nonfinite_result_does_not_complete(self):
        self.solver.output.get_results.side_effect = lambda directory: (float("nan"), self.seen[-1])
        with self.assertRaises(integrated.IntegratedStepError):
            self.step()
        self.assertFalse(list(Path("AL0").rglob(integrated.DONE_MARKER)))
        self.assertFalse(Path("ALloop.progress").exists())

    def test_mc_selection_constraints_energy_offset_and_ignored_species(self):
        write_mc_replica("MC0/0", [-10, -11, -12])
        Path("ALloop.progress").write_text("AL0\ntrain\nMC0\n")
        # Only printed samples are reference candidates.
        np.save("MC0/0/obs_save.npy", np.zeros((6, 2)))
        self.root["train"]["energy_ref"] = 1.5
        base = self.root["config"]["base_structure"][0]
        base["relaxation"] = [[False] * 3] * len(base["coords"])
        for i in range(3):
            np.save(f"MC0/0/structure_norel.{i}.seldyn.npy",
                    np.array([[True] * 3, [True] * 3, [False] * 3]))
        self.options["ignore_species"] = ["Mg"]
        self.assertEqual(self.step(), 1)
        np.testing.assert_equal(np.loadtxt("AL1/0/energy_corr.dat"),
                                [[-8.5, -7.5, 0], [-10.5, -7.5, 2]])
        self.assertEqual(self.seen[0].symbol_set, ("Al", "O"))
        np.testing.assert_allclose(self.seen[0][1].coords, [1, 1, 1])
        final = Structure.from_file("AL1/0/structure.2.vasp")
        self.assertEqual([s.species_string for s in final], ["Al", "Mg", "O"])
        np.testing.assert_allclose(np.loadtxt("AL1/0/relax_max.dat")[:, 1], 0.01)
        self.assertTrue(Path("AL1/convergence.dat").exists())
