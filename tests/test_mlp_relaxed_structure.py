"""Test model selection and relaxation without loading ML models."""
import importlib.util
import io
import sys
import tempfile
import warnings
from pathlib import Path
import unittest
from unittest.mock import MagicMock, patch

import numpy as np
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.params import ALParams, DFTParams
from abics.applications.latgas_abinitio_interface.util import backup_solver_inputs


def load_wrapper(name, fakes):
    package = "abics.applications.latgas_abinitio_interface"
    path = Path(__file__).resolve().parents[1] / "abics" / "applications" / "latgas_abinitio_interface" / (name + ".py")
    spec = importlib.util.spec_from_file_location(package + "._test_" + name, path)
    module = importlib.util.module_from_spec(spec)
    # Restore only the fake ML packages. Removing newly imported ASE or NumPy
    # extensions from sys.modules can break subsequent imports in this process.
    original = {key: sys.modules[key] for key in fakes if key in sys.modules}
    sys.modules.update(fakes)
    try:
        spec.loader.exec_module(module)
    finally:
        for key in fakes:
            sys.modules.pop(key, None)
        sys.modules.update(original)
    return module


def wrappers():
    for name, classname, fakes in (
        ("mace", "MaceSolver", ("mace", "mace.calculators")),
        ("sevennet", "SevennetSolver", ("sevenn", "sevenn.sevennet_calculator")),
        ("chgnet", "CHGNetSolver", ("chgnet", "chgnet.model", "chgnet.model.model")),
    ):
        module = load_wrapper(name, {k: MagicMock() for k in fakes})
        yield name, module, getattr(module, classname)


def solvers(**options):
    from ase.calculators.emt import EMT

    from abics.applications.latgas_abinitio_interface.orb import OrbSolver

    classes = [(name, cls) for name, _, cls in wrappers()]
    classes.append(("orb", OrbSolver))
    for name, cls in classes:
        params = DFTParams.from_dict({"type": name, **options})
        solver = cls.create(params)
        if name == "chgnet" and not params.relax:
            solver.input.calculator = MagicMock()
        else:
            solver.input.calculator = EMT()
            if name == "chgnet":
                solver.input.calculator.get_magnetic_moments = MagicMock(
                    return_value=np.arange(3, dtype=float)
                )
        yield name, solver


@unittest.skipUnless(importlib.util.find_spec("ase"), "ASE is optional")
class TestModelSelection(unittest.TestCase):
    def test_direct_input_defaults_and_sevennet_positional_arguments(self):
        classes = {name: cls for name, _, cls in wrappers()}
        chgnet = classes["chgnet"].Input()
        self.assertTrue(chgnet.use_pretrained)
        self.assertTrue(chgnet.relax)

        sevennet = classes["sevennet"]
        self.assertEqual(sevennet.Input().pretrained, "7net-0")
        for constructor in (sevennet.Input, sevennet):
            with self.subTest(constructor=constructor):
                obj = constructor(None, True, False, 0.05, "cpu", "7net-mf-0", True, modal="PBE")
                settings = obj.input if isinstance(obj, sevennet) else obj
                self.assertEqual(settings.pretrained, "7net-mf-0")
                self.assertTrue(settings.relax_cell)
                self.assertEqual(settings.modal, "PBE")

    def test_orb_loaders(self):
        from abics.applications.latgas_abinitio_interface import orb
        from abics.applications.latgas_abinitio_interface.base_solver import create_solver

        for params_class, options, path, modern in (
            (ALParams, {"pretrained": "orb-v3-direct-inf-omat"}, "/cached/model", True),
            (DFTParams, {"pretrained": "orb-v3-direct-inf-omat"}, "/cached/model", True),
            (DFTParams, {"use_pretrained": False}, "base/deployed.ckpt", False),
            (DFTParams, {"use_pretrained": False, "checkpoint": "local.ckpt"},
             str(Path.cwd() / "local.ckpt"), True),
        ):
            params = params_class.from_dict({"type": "orb", "device": "cuda:1", **options})
            solver = create_solver("orb", params)
            args = (object(), object()) if modern else (object(),)
            loader = MagicMock(return_value=args if modern else args[0])
            module = MagicMock()
            package = "orb_models.forcefield." + ("inference." if modern else "") + "calculator"
            with self.subTest(options=options), patch.dict(sys.modules, {package: module}), \
                    patch.object(orb, "orb_loader", return_value=loader) as select, \
                    patch.object(orb, "resolve_pretrained_checkpoint", return_value=path) as resolve:
                solver.input.from_directory("base")
                if params.use_pretrained:
                    resolve.assert_called_once_with("orb", params.pretrained)
                else:
                    resolve.assert_not_called()
                select.assert_called_once_with(params.pretrained or orb.DEFAULT_ORB_MODEL)
                precision = "float32-highest" if params_class is ALParams else "float32-high"
                loader.assert_called_once_with(weights_path=path, device="cuda:1", precision=precision, compile=False)
                module.ORBCalculator.assert_called_once_with(*args, device="cuda:1")

    def test_independent_solver_accelerators(self):
        from mpi4py import MPI
        from abics.applications.latgas_abinitio_interface import ase_model, default_observer

        def calculator(enable_flash=False, enable_oeq=False, enable_cueq=False, **kwargs):
            return enable_flash, enable_oeq, enable_cueq

        with patch.object(ase_model, "accelerator_versions", return_value={}):
            for name, module, cls in wrappers():
                if name == "chgnet":
                    continue
                seven = name == "sevennet"
                factory = "SevenNetCalculator" if seven else "MACECalculator"
                options = dict(type=name, device="cuda", use_pretrained=False, relax=False)
                params = DFTParams.from_dict(dict(options, accelerator="flash" if seven else "cueq"))
                with patch.object(module, factory, calculator):
                    sampling = cls.create(params)
                    sampling.input.from_directory(".")
                    self.assertEqual(sampling.input.calculator, (seven, False, not seven))
                    observer = dict(options, name="energy2", accelerator="oeq" if seven else "none")
                    with patch.object(default_observer, "create_solver", side_effect=lambda _, p: cls.create(p)), \
                            patch.object(default_observer, "Runner") as runner:
                        default_observer.DefaultObserver(MPI.COMM_SELF, params={"solver": [observer]})
                        obs = runner.call_args.kwargs["Solver"]
                        obs.input.from_directory(".")
                        self.assertEqual(obs.input.calculator, (False, seven, False))

    def test_named_models_and_package_defaults(self):
        names = {"sevennet": "7net-mf-0", "mace": "small", "chgnet": "r2scan"}
        for name, module, cls in wrappers():
            for named in (False, True):
                with self.subTest(name=name, named=named):
                    options = {"pretrained": names[name]} if named else {}
                    if named and name == "sevennet":
                        options["modal"] = "PBE"
                    params = DFTParams.from_dict({"type": name, **options})
                    solver = cls.create(params)
                    if name == "chgnet":
                        solver.input.from_directory("baseinput")
                        args = module.CHGNet.load.call_args.kwargs
                        self.assertEqual(args.get("model_name"), options.get("pretrained"))
                        continue
                    with patch.object(
                        module, "resolve_pretrained_checkpoint", return_value="/cached/model"
                    ) as resolve:
                        solver.input.from_directory("baseinput")
                    resolve.assert_called_once_with(name, params.pretrained)
                    if name == "sevennet":
                        args = module.SevenNetCalculator.call_args.kwargs
                        self.assertEqual(args["model"], "/cached/model")
                        self.assertEqual(args.get("modal"), options.get("modal"))
                    else:
                        args = module.MACECalculator.call_args.kwargs
                        self.assertEqual(args["model_paths"], ["/cached/model"])

    def test_pretrained_model_ignores_base_input_directory(self):
        for name, solver in solvers(use_pretrained=True):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                base = Path(tmp) / "base"
                solver.input.base_input_dir = str(base)
                output = Path(tmp) / "work"
                solver.input.write_input(output)
                self.assertTrue(output.is_dir())
                self.assertFalse(base.exists())

                base.mkdir()
                (base / "unrelated").write_text("other solver")
                other = Path(tmp) / "other"
                solver.input.write_input(other)
                self.assertTrue(other.is_dir())
                self.assertFalse((other / "unrelated").exists())

    def test_local_models(self):
        filenames = {
            "sevennet": "deployed.pth", "mace": "deployed.model", "chgnet": "deployed.pth.tar"
        }
        for name, module, cls in wrappers():
            for explicit in (False, True):
                with self.subTest(name=name, explicit=explicit), tempfile.TemporaryDirectory() as tmp:
                    base = Path(tmp) / "base"
                    options = {"type": name, "use_pretrained": False, "relax": False}
                    if name == "sevennet":
                        options["modal"] = "R2SCAN"
                    if explicit:
                        options["checkpoint"] = "models/custom.pth"
                        expected = str(Path.cwd() / options["checkpoint"])
                    else:
                        expected = str(base / filenames[name])
                    solver = cls.create(DFTParams.from_dict(options))
                    solver.input.from_directory(str(base))
                    if explicit:
                        output = Path(tmp) / "work"
                        solver.input.write_input(output)
                        self.assertTrue(output.is_dir())
                        self.assertFalse(base.exists())
                    if name == "sevennet":
                        module.SevenNetCalculator.assert_called_with(
                            model=expected, device="cpu", modal="R2SCAN"
                        )
                    elif name == "mace":
                        paths = module.MACECalculator.call_args.kwargs["model_paths"]
                        self.assertEqual(paths, [expected])
                    else:
                        module.CHGNet.from_file.assert_called_with(expected)


class TestModelSettings(unittest.TestCase):
    def test_ambiguous_or_invalid_selection(self):
        for options in (
            {"checkpoint": "a.model"},
            {"use_pretrained": "false"},
            {"use_pretrained": False, "pretrained": "small"},
            {"use_pretrained": False, "checkpoint": "a.model", "base_input_dir": ["a", "b"]},
            {"modal": "PBE"},
            {"pretrained": ""},
            {"pretrained": 0.3},
            {"use_pretrained": False, "checkpoint": " "},
        ):
            with self.subTest(options=options), self.assertRaises(ValueError):
                DFTParams.from_dict({"type": "mace", "relax": False, **options})

    def test_active_learning_backups(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            checkpoint = root / "custom.model"
            checkpoint.write_text("selected")
            params = DFTParams.from_dict({
                "type": "mace", "use_pretrained": False, "checkpoint": str(checkpoint)
            })
            backup_solver_inputs(params, root)
            self.assertEqual((root / "baseinput0/custom.model").read_text(), "selected")
            mc = root / "MC1"
            dirs = [root / "a", root / "b"]
            for directory in dirs:
                directory.mkdir()
                (directory / "deployed.model").write_text(directory.name)
            params = DFTParams.from_dict({
                "type": "mace", "use_pretrained": False, "base_input_dir": list(map(str, dirs))
            })
            backup_solver_inputs(params, mc)
            for index, directory in enumerate(dirs):
                saved = mc / f"baseinput{index}" / "deployed.model"
                self.assertEqual(saved.read_text(), directory.name)


@unittest.skipUnless(importlib.util.find_spec("ase"), "ASE is optional")
class TestRelaxedStructure(unittest.TestCase):
    def setUp(self):
        # A skewed cell with fully fixed, partially fixed and free atoms.
        self.movable = np.array([[False] * 3, [True, False, True], [True] * 3])
        self.initial = Structure(
            [[5, 0, 0], [1, 5, 0], [0, 0, 5]],
            ["Al"] * 3,
            [[.1, .1, .1], [.4, .3, .2], [.6, .7, .8]],
            site_properties={"seldyn": self.movable},
        )

    def check_relaxation(self, **options):
        from ase.filters import FrechetCellFilter
        from pymatgen.io.ase import AseAtomsAdaptor

        relax_cell = options.get("relax_cell", False)
        scale = 1.1 if relax_cell else 1.0
        original = self.initial.cart_coords.copy()

        # Simulate one optimizer step. ASE applies the constraints in set_positions.
        def optimize(target):
            self.assertEqual(isinstance(target, FrechetCellFilter), relax_cell)
            atoms = target.atoms if relax_cell else target
            if relax_cell:
                atoms.set_cell(atoms.cell.array * scale, scale_atoms=True)
            atoms.set_positions(atoms.positions + 0.2)
            return MagicMock()

        for name, solver in solvers(**options):
            with self.subTest(name=name):
                solver.input.update_info_by_structure(self.initial)
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always", UserWarning)
                    with patch("ase.optimize.BFGS", optimize):
                        solver.calculate_energy(None, ".")
                messages = [w for w in caught if "relax_cell" in str(w.message)]
                self.assertEqual(len(messages), int(relax_cell and not self.movable.all()))
                final = solver.output.st
                np.testing.assert_allclose(final.lattice.matrix, self.initial.lattice.matrix * scale)
                np.testing.assert_allclose(final.cart_coords, original * scale + 0.2 * self.movable)
                np.testing.assert_array_equal(final.site_properties["seldyn"], self.movable)
                np.testing.assert_allclose(solver.input.st.cart_coords, original)
                if name == "chgnet":
                    np.testing.assert_array_equal(final.site_properties["magmom"], [0, 1, 2])
                atoms = AseAtomsAdaptor.get_atoms(final)
                atoms.calc = solver.input.calculator
                self.assertAlmostEqual(solver.output.ene, atoms.get_potential_energy())

    def test_fixed_cell_by_default(self):
        self.check_relaxation()

    def test_relax_cell_with_fixed_atoms(self):
        self.check_relaxation(relax_cell=True)

    def test_relax_cell_with_only_one_fixed_component(self):
        self.movable[0] = True
        self.initial.add_site_property("seldyn", self.movable)
        self.check_relaxation(relax_cell=True)

    def test_relax_cell_without_constraints(self):
        self.movable[:] = True
        self.initial.add_site_property("seldyn", self.movable)
        self.check_relaxation(relax_cell=True)

    def test_static_calculation_ignores_relax_cell(self):
        for name, solver in solvers(relax=False, relax_cell=True, max_steps=0):
            with self.subTest(name=name):
                solver.input.update_info_by_structure(self.initial)
                if name == "chgnet":
                    solver.input.calculator.predict_structure.return_value = {"e": -1.}
                with warnings.catch_warnings():
                    warnings.filterwarnings("error", message=".*relax_cell.*")
                    with patch("ase.optimize.BFGS") as optimizer:
                        solver.calculate_energy(None, ".")
                        optimizer.assert_not_called()
                if name == "chgnet":
                    solver.input.calculator.relax.assert_not_called()
                self.assertEqual(solver.output.st, self.initial)
                self.assertTrue(np.isfinite(solver.output.ene))

    def test_chgnet_static_total_energy(self):
        solver = next(s for name, s in solvers(relax=False) if name == "chgnet")
        solver.input.update_info_by_structure(self.initial)
        model = solver.input.calculator
        for intensive, prediction in ((True, -2.0), (False, -6.0)):
            with self.subTest(is_intensive=intensive):
                model.is_intensive = intensive
                model.predict_structure.return_value = {"e": np.array(prediction)}
                solver.calculate_energy(None, ".")
                self.assertEqual(solver.output.ene, -6.0)
                model.predict_structure.assert_called_with(solver.input.st, task="e")

    def test_default_convergence_settings(self):
        for name, solver in solvers():
            with self.subTest(name=name), patch("ase.optimize.BFGS") as optimizer:
                solver.input.update_info_by_structure(self.initial)
                solver.calculate_energy(None, ".")
                optimizer.return_value.run.assert_called_once_with(fmax=0.02, steps=500)

    def test_optimizer_options_and_nonconvergence(self):
        for method, options in (
            ("BFGS", {"maxstep": 0.1, "alpha": 50.0}),
            ("LBFGS", {"memory": 10, "damping": 0.7}),
            ("FIRE", {"dt": 0.05, "dtmax": 0.5}),
        ):
            for name, solver in solvers(
                optimizer=method.lower(), optimizer_options=options, fmax=0.03, max_steps=7
            ):
                with self.subTest(name=name, method=method), patch(
                    "ase.optimize." + method
                ) as optimizer:
                    solver.input.update_info_by_structure(self.initial)
                    optimizer.return_value.run.return_value = False
                    message = f"{name} relaxation did not converge.*{method}.*max_steps=7.*0.03"
                    with self.assertRaisesRegex(RuntimeError, message):
                        solver.calculate_energy(None, ".")
                    self.assertEqual(optimizer.call_args.kwargs, options)
                    optimizer.return_value.run.assert_called_once_with(fmax=0.03, steps=7)
                    self.assertFalse(hasattr(solver.output, "ene"))

    def test_stages_share_geometry_and_keep_optimizer_options_separate(self):
        from ase.filters import FrechetCellFilter

        stages = [
            {
                "optimizer": "fire", "max_steps": 1, "fmax": 0.2,
                "optimizer_options": {"dt": 0.05},
            },
            {"optimizer": "LBFGS", "optimizer_options": {"memory": 8}},
            {"optimizer": "BFGS", "max_steps": 1000, "fmax": 0.04},
        ]
        for name, solver in solvers(relax_cell=True, relaxation_stages=stages):
            with self.subTest(name=name), patch("ase.optimize.FIRE") as fire, patch(
                "ase.optimize.LBFGS"
            ) as lbfgs, patch("ase.optimize.BFGS") as bfgs:
                solver.input.update_info_by_structure(self.initial)

                def first_step(fmax, steps):
                    target = fire.call_args.args[0]
                    self.assertIsInstance(target, FrechetCellFilter)
                    atoms = target.atoms
                    atoms.set_cell(atoms.cell.array * 1.1, scale_atoms=True)
                    atoms.set_positions(atoms.positions + 0.2)
                    return False  # Hand off the current structure at the step limit.

                fire.return_value.run.side_effect = first_step
                lbfgs.return_value.run.return_value = True
                bfgs.return_value.run.return_value = True
                with self.assertWarnsRegex(UserWarning, "relax_cell"):
                    solver.calculate_energy(None, ".")
                target = fire.call_args.args[0]
                self.assertIs(target.atoms.calc, solver.input.calculator)
                fire.assert_called_once_with(target, dt=0.05)
                lbfgs.assert_called_once_with(target, memory=8)
                bfgs.assert_called_once_with(target)
                fire.return_value.run.assert_called_once_with(fmax=0.2, steps=1)
                lbfgs.return_value.run.assert_called_once_with(fmax=0.02, steps=500)
                bfgs.return_value.run.assert_called_once_with(fmax=0.04, steps=1000)
                final = solver.output.st
                np.testing.assert_allclose(final.lattice.matrix, self.initial.lattice.matrix * 1.1)
                np.testing.assert_allclose(
                    final.cart_coords, self.initial.cart_coords * 1.1 + 0.2 * self.movable
                )
                self.assertAlmostEqual(solver.output.ene, target.atoms.get_potential_energy())

    def test_repeated_optimizer_starts_fresh(self):
        stages = [{"max_steps": 1}, {"max_steps": 10}]
        for name, solver in solvers(relaxation_stages=stages):
            with self.subTest(name=name), patch("ase.optimize.BFGS") as bfgs:
                solver.input.update_info_by_structure(self.initial)
                first, last = MagicMock(), MagicMock()
                first.run.return_value = False
                last.run.return_value = True
                bfgs.side_effect = [first, last]
                solver.calculate_energy(None, ".")
                first.run.assert_called_once_with(fmax=0.02, steps=1)
                last.run.assert_called_once_with(fmax=0.02, steps=10)
                self.assertIs(bfgs.call_args_list[0].args[0], bfgs.call_args_list[1].args[0])

    def test_final_stage_must_converge(self):
        stages = [
            {"optimizer": "FIRE", "fmax": 10.0},
            {"optimizer": "BFGS", "fmax": 1e-8, "max_steps": 1},
        ]
        for name, solver in solvers(relaxation_stages=stages):
            with self.subTest(name=name):
                solver.input.update_info_by_structure(self.initial)
                with self.assertRaisesRegex(RuntimeError, "did not converge in stage 2 with BFGS"):
                    solver.calculate_energy(None, ".")
                self.assertFalse(hasattr(solver.output, "ene"))

    def test_intermediate_optimizer_errors_propagate(self):
        stages = [{"optimizer": "FIRE"}, {"optimizer": "BFGS"}]
        for name, solver in solvers(relaxation_stages=stages):
            with self.subTest(name=name), patch("ase.optimize.FIRE") as fire, patch(
                "ase.optimize.BFGS"
            ) as bfgs:
                solver.input.update_info_by_structure(self.initial)
                fire.return_value.run.side_effect = RuntimeError("calculator failed")
                with self.assertRaisesRegex(RuntimeError, "calculator failed"):
                    solver.calculate_energy(None, ".")
                bfgs.assert_not_called()

    def test_real_ase_step_limit(self):
        for name, solver in solvers(max_steps=1, fmax=1e-8):
            with self.subTest(name=name):
                solver.input.update_info_by_structure(self.initial)
                with self.assertRaisesRegex(RuntimeError, "did not converge"):
                    solver.calculate_energy(None, ".")

    def test_cell_stress_can_prevent_convergence_even_with_all_atoms_fixed(self):
        self.initial.add_site_property("seldyn", [[False] * 3] * len(self.initial))
        for name, solver in solvers(max_steps=1, fmax=1e-8, relax_cell=True):
            with self.subTest(name=name), self.assertWarnsRegex(UserWarning, "relax_cell"):
                solver.input.update_info_by_structure(self.initial)
                with self.assertRaisesRegex(RuntimeError, "did not converge"):
                    solver.calculate_energy(None, ".")


class TestRelaxationParams(unittest.TestCase):
    def test_relaxation_flags_require_booleans(self):
        for solver in ("sevennet", "mace", "chgnet", "orb"):
            for key in ("relax", "relax_cell"):
                for value in ('"false"', '"true"', "0", "1"):
                    with self.subTest(solver=solver, key=key, value=value):
                        source = f'[sampling.solver]\ntype = "{solver}"\n{key} = {value}\n'
                        with self.assertRaisesRegex(ValueError, f"{key} must be true or false"):
                            DFTParams.from_toml(io.StringIO(source))
            with self.subTest(solver=solver, relax=False):
                with self.assertRaisesRegex(ValueError, "relax_cell must be true or false"):
                    DFTParams.from_dict({"type": solver, "relax": False, "relax_cell": "false"})

    def test_relaxation_stages_from_toml(self):
        params = DFTParams.from_toml(io.StringIO("""
            [sampling.solver]
            type = "sevennet"
            relax_cell = true

            [[sampling.solver.relaxation_stages]]
            optimizer = "fire"
            optimizer_options = { dt = 0.05 }

            [[sampling.solver.relaxation_stages]]
            fmax = 0.04
        """))
        first, last = params.relaxation_stages
        self.assertTrue(params.relax_cell)
        self.assertEqual((first.optimizer, first.optimizer_options), ("FIRE", {"dt": 0.05}))
        self.assertEqual((last.optimizer, last.optimizer_options, last.fmax), ("BFGS", {}, 0.04))

    def test_invalid_stages(self):
        for stages in (
            [], {}, "FIRE", [1], [{"relax_cell": True}], [{"max_step": 1}],
            [{"optimizer": "unknown"}], [{}, {"max_steps": 0}],
            [{"optimizer": "BFGS", "optimizer_options": {"dt": 0.05}}],
        ):
            with self.subTest(stages=stages), self.assertRaisesRegex(ValueError, "stage"):
                DFTParams.from_dict({"type": "mace", "relaxation_stages": stages})
        for key in ("optimizer", "optimizer_options", "fmax", "max_steps"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                DFTParams.from_dict({"type": "chgnet", "relaxation_stages": [{}], key: 1})

    def test_stages_ignored_for_static_calculations(self):
        params = DFTParams.from_dict({
            "type": "sevennet", "relax": False, "relaxation_stages": [{"optimizer": "FIRE"}]
        })
        self.assertIsNone(params.relaxation_stages)

    def test_invalid_settings(self):
        for options in (
            {"optimizer": "unknown"},
            {"max_steps": 0},
            {"max_steps": True},
            {"max_steps": 1.5},
            {"fmax": -1.0},
            {"fmax": float("nan")},
            {"optimizer_options": "maxstep=0.1"},
            {"optimizer_options": {"dt": 0.1}},
            {"optimizer_options": {"restart": "state.json"}},
            {"optimizer": "FIRE", "optimizer_options": {"dt": 0}},
            {"optimizer": "LBFGS", "optimizer_options": {"memory": 1.2}},
        ):
            with self.subTest(options=options), self.assertRaises(ValueError):
                DFTParams.from_dict({"type": "sevennet", **options})

    def test_unrelated_solver_ignores_relaxation_controls(self):
        DFTParams.from_dict({
            "type": "vasp", "optimizer": "custom", "max_steps": 0,
            "relax": "false", "relax_cell": 1,
        })


if __name__ == "__main__":
    unittest.main()
