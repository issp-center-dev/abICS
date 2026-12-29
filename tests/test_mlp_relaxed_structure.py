"""Test the wrappers' geometry/energy consistency without loading ML models."""
import importlib.util
import sys
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch

import numpy as np
from pymatgen.core import Structure


def load_wrapper(name, fakes):
    package = "abics.applications.latgas_abinitio_interface"
    path = Path(__file__).resolve().parents[1] / "abics" / "applications" / "latgas_abinitio_interface" / (name + ".py")
    spec = importlib.util.spec_from_file_location(package + "._test_" + name, path)
    module = importlib.util.module_from_spec(spec)
    with patch.dict(sys.modules, fakes):
        spec.loader.exec_module(module)
    return module


class TestRelaxedStructure(unittest.TestCase):
    def setUp(self):
        self.initial = Structure(np.eye(3)*4, ["Al"], [[0.1, 0.2, 0.3]])

    def test_chgnet_returns_relaxed_geometry(self):
        module = load_wrapper("chgnet", {k: MagicMock() for k in
                             ("chgnet", "chgnet.model", "chgnet.model.model")})
        relaxed = self.initial.copy()
        relaxed.translate_sites(0, [0.1, 0, 0], frac_coords=False)
        calc = MagicMock()
        calc.relax.return_value = {"final_structure": relaxed,
                                  "trajectory": SimpleNamespace(energies=[-1., -2.])}
        solver = SimpleNamespace(input=SimpleNamespace(st=self.initial, relax=True, calculator=calc, fmax=.1),
                                 output=SimpleNamespace())
        module.CHGNetSolver.calculate_energy(solver, None, ".")
        self.assertIs(solver.output.st, relaxed)
        self.assertEqual(solver.output.ene, -2.0)

    def test_ase_wrappers_return_relaxed_geometry(self):
        try:
            from ase.calculators.emt import EMT
        except ImportError:
            self.skipTest("ASE is optional")
        for name, classname, fakes in (
            ("mace", "MaceSolver", ("mace", "mace.calculators")),
            ("sevennet", "SevennetSolver", ("sevenn", "sevenn.sevennet_calculator")),
        ):
            with self.subTest(name=name):
                module = load_wrapper(name, {k: MagicMock() for k in fakes})
                class FakeOptimizer:
                    def __init__(self, atoms):
                        self.atoms = atoms
                    def run(self, fmax):
                        self.atoms.positions[0, 0] += .2
                        return True
                solver = SimpleNamespace(input=SimpleNamespace(st=self.initial, relax=True, calculator=EMT(), fmax=.1),
                                         output=SimpleNamespace(), name=lambda: name)
                cls = getattr(module, classname)
                with patch.object(module, "BFGS", FakeOptimizer):
                    cls.calculate_energy(solver, None, ".")
                np.testing.assert_allclose(solver.output.st.cart_coords,
                                           self.initial.cart_coords + [[.2, 0, 0]])
                self.assertTrue(np.isfinite(solver.output.ene))
                np.testing.assert_allclose(self.initial.cart_coords, [[.4, .8, 1.2]])
                with patch.object(module, "BFGS") as optimizer:
                    optimizer.return_value.run.return_value = False
                    with self.assertRaisesRegex(RuntimeError, "did not converge"):
                        cls.calculate_energy(solver, None, ".")


if __name__ == "__main__":
    unittest.main()
