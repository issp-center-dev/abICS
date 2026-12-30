"""Test the wrappers' geometry/energy consistency without loading ML models."""
import importlib.util
import sys
import warnings
from pathlib import Path
import unittest
from unittest.mock import MagicMock, patch

import numpy as np
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.params import DFTParams


def load_wrapper(name, fakes):
    package = "abics.applications.latgas_abinitio_interface"
    path = Path(__file__).resolve().parents[1] / "abics" / "applications" / "latgas_abinitio_interface" / (name + ".py")
    spec = importlib.util.spec_from_file_location(package + "._test_" + name, path)
    module = importlib.util.module_from_spec(spec)
    with patch.dict(sys.modules, fakes):
        spec.loader.exec_module(module)
    return module


def solvers(**options):
    from ase.calculators.emt import EMT

    for name, classname, fakes in (
        ("mace", "MaceSolver", ("mace", "mace.calculators")),
        ("sevennet", "SevennetSolver", ("sevenn", "sevenn.sevennet_calculator")),
        ("chgnet", "CHGNetSolver", ("chgnet", "chgnet.model", "chgnet.model.model")),
    ):
        module = load_wrapper(name, {k: MagicMock() for k in fakes})
        params = DFTParams.from_dict({"type": name, **options})
        solver = getattr(module, classname).create(params)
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
        DFTParams.from_dict({"type": "vasp", "optimizer": "custom", "max_steps": 0})


if __name__ == "__main__":
    unittest.main()
