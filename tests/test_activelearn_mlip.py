"""Exercise native references without installing any ML packages."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
import toml
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface import activelearn_integrated as integrated
from abics.applications.latgas_abinitio_interface import activelearn_mlip as mlip
from abics.applications.latgas_abinitio_interface import al_driver as driver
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
            (mlip, "version", Mock(return_value="1.0")),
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

    def test_orb_reference(self):
        name = "orb-v3-conservative-20-omat"
        self.options.update(type="orb", pretrained=name)
        self.assertEqual(pretrained_models(self.root, include_reference=True), [("orb", name)])
        self.assertEqual(self.step(), 0)
        mlip.resolve_pretrained_checkpoint.assert_called_once_with("orb", name)
        self.assertEqual(mlip.create_solver.call_args.args[0], "orb")

    def test_orb_batch_with_local_checkpoint(self):
        self.options.clear()
        self.options.update(type="orb", use_pretrained=False, checkpoint=str(self.checkpoint))
        self.assertEqual(pretrained_models(self.root, include_reference=True), [])
        backend = self.batch()
        backend.calculate.side_effect = lambda group: [(-1.0, s, []) for s in group]
        self.assertEqual(self.step(), 0)
        mlip.resolve_pretrained_checkpoint.assert_not_called()
        backend.load.assert_called_once_with(str(self.checkpoint.resolve()))
        backend.calculate.assert_called_once()
        mlip.create_solver.assert_not_called()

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

    def test_resume_after_moving_run_with_relative_checkpoint(self):
        self.options.clear()
        self.options.update(type="mace", use_pretrained=False, checkpoint="small.model")
        self.fail_second()
        manifest = Path("AL0/mlip.json").read_bytes()
        Path("moved").mkdir()
        for path in (Path("AL0"), self.checkpoint):
            path.rename(Path("moved") / path)
        os.chdir("moved")
        self.assertEqual(self.step(), 0)
        self.assertEqual(len(self.seen), 3)
        self.assertEqual(mlip.create_solver.call_args.args[1].checkpoint, str(self.checkpoint.resolve()))
        self.assertEqual(Path("AL0/mlip.json").read_bytes(), manifest)

    def test_resume_after_changing_checkpoint_path_checks_contents(self):
        self.options.clear()
        self.options.update(type="sevennet", use_pretrained=False, checkpoint="small.model", modal="mpa")
        self.fail_second()
        self.options["checkpoint"] = "copy.model"
        Path("copy.model").write_bytes(b"different weights")
        with self.assertRaisesRegex(ValueError, "checkpoint has different contents"):
            self.step()
        shutil.copyfile(self.checkpoint, "copy.model")
        self.options["modal"] = "omat"
        with self.assertRaisesRegex(ValueError, 'modal changed from "mpa" to "omat"'):
            self.step()
        self.options["modal"] = "mpa"
        self.assertEqual(self.step(), 0)
        self.assertEqual(len(self.seen), 3)
        self.assertEqual(self.options["checkpoint"], "copy.model")

    def test_restart_rejects_changed_model_settings_or_input(self):
        self.options["fmax"] = 0.02
        self.fail_second()
        self.checkpoint.write_bytes(b"changed")
        self.options["fmax"] = 0.05
        with self.assertRaises(integrated.ReferenceRestartError) as error:
            self.step()
        message = str(error.exception)
        self.assertIn("Cannot resume the reference calculation in AL0.", message)
        self.assertIn("The model checkpoint has different contents.", message)
        self.assertIn("[mlref.solver] fmax changed from 0.02 to 0.05.", message)
        self.assertIn("separate directory", message)
        self.assertNotIn("sha256", message)
        self.assertNotRegex(message, r"[0-9a-f]{64}")
        self.checkpoint.write_bytes(b"weights")
        del self.options["fmax"]
        with self.assertRaisesRegex(ValueError, "fmax changed from 0.02 to unset"):
            self.step()
        self.options["fmax"] = 0.02
        files = [Path("AL0/0/input0/initial.vasp"), Path("AL0/0/input1/baseinput0/input.json")]
        for path in files:
            path.write_text("{}")
        with self.assertRaises(integrated.ReferenceRestartError) as error:
            self.step()
        for path in files:
            self.assertIn(f"{path} changed.", str(error.exception))
        self.assertNotIn("checkpoint", str(error.exception))
        self.assertEqual(len(self.seen), 2)

    def test_unreadable_restart_files(self):
        self.fail_second()
        Path("AL0/0/input1/baseinput0/input.json").unlink()
        with self.assertRaisesRegex(ValueError, "Cannot read AL0/0/input1/baseinput0/input.json"):
            self.step()
        Path("AL0/mlip.json").write_text("{")
        with self.assertRaisesRegex(ValueError, "AL0/mlip.json is incomplete or invalid"):
            self.step()
        Path("AL0/mlip.json").unlink()
        with self.assertRaisesRegex(ValueError, "Cannot read AL0/mlip.json"):
            self.step()

    def test_restart_error_on_both_commands(self):
        self.options.clear()
        self.options.update(type="mace", use_pretrained=False, checkpoint="small.model")
        self.fail_second()
        self.checkpoint.write_bytes(b"changed")
        Path("input.toml").write_text(toml.dumps(self.root))
        env = os.environ.copy()
        source = Path(__file__).resolve().parents[1]
        env["PYTHONPATH"] = str(source) + os.pathsep + env.get("PYTHONPATH", "")
        Path("al_driver").mkdir()
        stage_log = Path("al_driver/mlref_0.log")
        stage_log.write_text("activelearn ERROR previous attempt\n")
        for script in ("activelearn", "aldriver"):
            with self.subTest(script=script):
                result = subprocess.run(
                    [sys.executable, "-m", f"abics.scripts.{script}", "input.toml"],
                    capture_output=True, text=True, env=env, timeout=60,
                )
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn("checkpoint has different contents", result.stderr)
                output = result.stdout + result.stderr
                self.assertEqual(output.count("Cannot resume the reference calculation"), 1)
                self.assertNotIn("Traceback", output)
                self.assertNotIn("previous attempt", output)
        self.assertIn("previous attempt", stage_log.read_text())
        self.assertIn("checkpoint has different contents", stage_log.read_text())
        self.assertFalse(Path("al_driver/stage.pid").exists())
        log = next(Path("al_driver").glob("abics_al_*.log"))
        self.assertIn("checkpoint has different contents", log.read_text())
        self.assertFalse(Path("ALloop.progress").exists())

    def test_driver_resumes_native_step_in_child_without_exec_mode(self):
        # Completed results can be collected in a fresh interpreter without ML packages.
        self.options.clear()
        self.options.update(type="mace", use_pretrained=False, checkpoint="small.model")
        self.step()
        Path("ALloop.progress").unlink()
        del self.root["mlref"]["exec_mode"]
        self.root["log"] = dict(console="none", logfile_path="shared.log")
        Path("shared.log").write_text("preserve me")
        path = Path("custom input.toml").resolve()
        path.write_text(toml.dumps(self.root))
        Path("al_driver").mkdir()
        source = Path(__file__).resolve().parents[1]
        with patch.dict(os.environ, PYTHONPATH=str(source) + os.pathsep + os.environ.get("PYTHONPATH", "")), \
                patch.object(driver, "run_integrated_step", side_effect=AssertionError):
            driver.run_mlref(driver.DriverParams(), self.root, str(path), 0, "al_driver", os.getcwd())
        self.assertEqual(Path("ALloop.progress").read_text(), "AL0\n")
        self.assertEqual(Path("shared.log").read_text(), "preserve me")
        self.assertNotIn("exec_mode", toml.load(path)["mlref"])
        self.assertIn("Writing ALloop.progress", Path("al_driver/mlref_0.log").read_text())
        self.assertFalse(Path("al_driver/stage.pid").exists())

    def test_driver_checks_native_step_progress(self):
        params = driver.DriverParams(progress_wait=0)
        Path("al_driver").mkdir()
        Path("ALloop.progress").write_text("AL0\ntrain\nMC0\n")
        with patch.object(driver, "run_child", return_value=0) as child:
            with self.assertRaisesRegex(driver.DriverError, "does not record AL1"):
                driver.run_mlref(params, self.root, "input.toml", 1, "al_driver", os.getcwd())
        self.assertEqual(child.call_args.args[-1], "mlref")
        self.assertIsInstance(child.call_args.args[-2], driver.StageRecord)

    def test_missing_package_metadata(self):
        mlip.version.side_effect = ["1.0", "1.0", mlip.PackageNotFoundError("mace-torch")]
        with self.assertRaisesRegex(ImportError, "version of mace-torch"):
            self.step()
        self.assertFalse(Path("AL0").exists())
        mlip.version.side_effect = None
        self.fail_second()
        mlip.version.side_effect = ["1.0", mlip.PackageNotFoundError("torch")]
        with self.assertRaisesRegex(integrated.ReferenceRestartError, "version of torch"):
            self.step()

    def test_restart_checks_package_versions_before_loading(self):
        self.fail_second()
        mlip.create_solver.reset_mock()
        for package in ("ase", "torch", "mace-torch"):
            mlip.version.side_effect = lambda name: "2.0" if name == package else "1.0"
            with self.subTest(package=package), self.assertRaisesRegex(
                integrated.ReferenceRestartError, f"Package {package} changed from 1.0 to 2.0"
            ):
                self.step()
        mlip.create_solver.assert_not_called()
        self.assertFalse(Path("ALloop.progress").exists())
        mlip.version.side_effect = None
        self.step()
        self.assertEqual(len(self.seen), 3)
        Path("ALloop.progress").unlink()
        mlip.version.side_effect = AssertionError("All results are already available")
        self.step()

    def test_legacy_manifest_preserves_completed_results_and_other_checks(self):
        write = mlip._write_json

        def legacy_write(path, data):
            if path.name == "mlip.json":
                data.pop("versions")
            write(path, data)

        with patch.object(mlip, "_write_json", legacy_write):
            self.fail_second()
        path = Path("AL0/mlip.json")
        original = path.read_bytes()
        self.options["fmax"] = 0.08
        with self.assertRaisesRegex(integrated.ReferenceRestartError, "fmax changed"):
            self.step()
        del self.options["fmax"]
        with self.assertLogs("main", level="WARNING") as log:
            self.step()
        self.assertIn("no package version record", " ".join(log.output))
        self.assertEqual(len(self.seen), 3)
        self.assertEqual(path.read_bytes(), original)

    def test_ase_restart_checks_accelerator_version(self):
        self.options.update(device="cuda", accelerator="cueq")
        with patch.object(mlip, "accelerator_versions", return_value={"cuequivariance": "1"}) as versions:
            self.fail_second()
            versions.return_value = {"cuequivariance": "2"}
            with self.assertRaisesRegex(ValueError, "Accelerator package versions"):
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

    def test_unconverged_relaxation_is_not_repeated_by_default(self):
        del self.root["mlref"]["integrated"]
        self.fail_second()
        self.assertEqual(self.solver.path_to_solver.call_count, 2)
        self.step()
        self.assertEqual(self.solver.path_to_solver.call_count, 3)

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
        with self.assertRaisesRegex(ValueError, "sampled energy for replica 0, sample 2"):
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

    def batch(self, size=3):
        self.root["mlref"]["batch"] = dict(backend="torchsim", size=size)
        backend = Mock(info={"backend": "torchsim", "dtype": "float64"}, stats={})
        context = patch.object(mlip, "_batch_backend", return_value=backend)
        context.start()
        self.addCleanup(context.stop)
        return backend

    def test_batch_preflight(self):
        ref = self.root["mlref"]
        for invalid in (False, {}, {"backend": "ase"}, {"backend": "torchsim", "workers": 4},
                        *[{"backend": "torchsim", "size": n} for n in (0, -1, True, "3", 2.5)]):
            ref["batch"] = invalid
            with self.subTest(batch=invalid), self.assertRaisesRegex(ValueError, "mlref.batch"):
                self.step()
        ref["batch"] = {"backend": "torchsim"}
        for solver in ("chgnet", "user"):
            self.options["type"] = solver
            with self.assertRaisesRegex(ValueError, "SevenNet, MACE or Orb"):
                self.step()
        self.options["type"] = "mace"
        base = self.root["config"]["base_structure"][0]
        for cell, flags in ((True, [False] * 3), (False, [False, True, False])):
            self.options["relax_cell"] = cell
            base["relaxation"] = [flags] * len(base["coords"])
            with self.assertRaisesRegex(ValueError, "ASE"):
                self.step()
        ref["exec_mode"] = "staged"
        with self.assertRaisesRegex(SystemExit, "integrated"):
            activelearn.main_impl(self.root)
        self.assertFalse(Path("AL0").exists())

    def test_batch_across_replicas_and_retry_one(self):
        backend = self.batch()
        self.root["mlref"].update(nreplicas=2, integrated={"retries": 1})
        self.options["ignore_species"] = ["Mg"]
        calls = []

        def calculate(structures):
            calls.append([s.copy() for s in structures])
            for s in structures:
                self.assertNotIn("Mg", s.symbol_set)
            if len(calls) == 1:
                a, b, c = structures
                return [(1, a, []), RuntimeError("unconverged"), (3, c, [])]
            return [(2 if len(calls) == 2 else 4, structures[0], [])]

        backend.calculate.side_effect = calculate
        self.step()
        backend.load.assert_called_once()
        mlip.create_solver.assert_not_called()
        self.assertEqual(list(map(len, calls)), [3, 1, 1])
        np.testing.assert_array_equal(calls[0][1].cart_coords, calls[1][0].cart_coords)
        self.assertEqual(backend.stats["retries"], 1)
        for r in range(2):
            data = np.loadtxt(f"AL0/{r}/energy_corr.dat")
            np.testing.assert_equal(data[:, 1:], [[1 + 2*r, 0], [2 + 2*r, 1]])
            self.assertIn("Mg", Structure.from_file(f"AL0/{r}/structure.0.vasp").symbol_set)

    def test_batch_resume_after_partial_failure(self):
        del self.root["mlref"]["integrated"]
        backend = self.batch()
        ref = self.root["mlref"]
        ref["ndata"] = 3
        backend.calculate.side_effect = lambda group: [
            (e, s, []) for e, s in zip([float("nan"), 2, float("inf")], group)
        ]
        with self.assertRaises(integrated.IntegratedStepError):
            self.step()
        self.assertFalse(Path("ALloop.progress").exists())
        self.assertFalse(Path("AL0/0/energy_corr.dat").exists())
        marker = Path("AL0/0/input1/baseinput0") / integrated.DONE_MARKER
        self.assertEqual(list(Path("AL0").rglob(integrated.DONE_MARKER)), [marker])
        versions = json.loads(Path("AL0/mlip.json").read_text())["versions"]
        self.assertEqual(versions, {"ase": "1.0", "torch": "1.0"})
        with patch.object(mlip, "version", return_value="2.0"):
            with self.assertRaisesRegex(integrated.ReferenceRestartError, "Package torch changed"):
                self.step()
        moved = self.checkpoint.rename("relocated.model")
        mlip.resolve_pretrained_checkpoint.return_value = str(moved)
        del ref["batch"]
        with self.assertRaisesRegex(ValueError, "ASE and TorchSim"):
            self.step()
        ref["batch"] = {"backend": "torchsim"}  # default size 1
        values = iter([1, 3])
        backend.calculate.side_effect = lambda group: [(next(values), group[0], [])]
        self.step()
        backend.load.assert_called_with(str(moved))
        np.testing.assert_equal(np.loadtxt("AL0/0/energy_corr.dat")[:, 1], [1, 2, 3])
        self.assertEqual(backend.calculate.call_count, 3)
        Path("ALloop.progress").unlink()
        backend.load.reset_mock()
        self.step()
        backend.load.assert_not_called()

    def test_batch_split_and_interrupted_write(self):
        del self.root["mlref"]["integrated"]
        backend = self.batch()
        sizes = []

        def calculate(group):
            sizes.append(len(group))
            if len(group) > 1:
                raise MemoryError("simulated out of memory")
            return [(1, group[0], [])]

        backend.calculate.side_effect = calculate
        write = mlip._write_json

        def interrupt(path, data):
            if path.name == "result.json" and "input0" in path.parts:
                raise OSError("interrupted")
            write(path, data)

        with patch.object(mlip, "_write_json", interrupt), self.assertRaises(integrated.IntegratedStepError):
            self.step()
        self.assertEqual(backend.stats["splits"], 1)
        self.assertEqual(sizes, [2, 1, 1])
        self.assertFalse((Path("AL0/0/input0/baseinput0") / integrated.DONE_MARKER).exists())
        self.step()
        self.assertEqual(sizes, [2, 1, 1, 1])
