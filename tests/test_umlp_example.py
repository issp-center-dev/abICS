"""Check native tutorial settings, the DOI observer and standalone output handling.

Output tests use ASE with mocked optimizers; no GPU packages or weights are needed.
"""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import toml
from pymatgen.core import Structure


EXAMPLE = Path(__file__).resolve().parents[1] / 'examples' / 'active_learning_umlp'


def load_module(name, filename):
    spec = importlib.util.spec_from_file_location(name, EXAMPLE / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TestUmlpInputs(unittest.TestCase):
    def test_native_workflow(self):
        from abics.applications.latgas_abinitio_interface.al_driver import DriverParams, sampling_nprocs
        from abics.applications.latgas_abinitio_interface.params import ALParams, reference_batch_size
        from abics.applications.latgas_abinitio_interface.pretrained import pretrained_models

        config = toml.load(EXAMPLE / 'input.toml')
        driver = DriverParams.from_dict(config['al'])
        self.assertEqual(driver.max_iterations, 2)
        self.assertTrue(driver.generate_train_input)
        self.assertFalse(driver.evaluate_final_model)
        self.assertEqual(sampling_nprocs(config), (8, 8))
        ref = config['mlref']
        self.assertEqual(ref['exec_mode'], 'integrated')
        self.assertEqual(ref['nreplicas'] * ref['ndata'], 40)
        self.assertIsNone(reference_batch_size(ref))
        self.assertEqual(pretrained_models(config, include_reference=True),
                         [('sevennet', '7net-omni')])
        solver = ALParams.from_dict(ref['solver'])
        self.assertEqual(solver.modal, 'mpa')
        self.assertNotIn('accelerator', ref['solver'])
        self.assertTrue(solver.relax)
        self.assertTrue(solver.relax_cell)
        self.assertEqual(config['sampling']['solver']['perturb'], 0.0)
        self.assertEqual(solver.perturb, 0.01)
        self.assertEqual([(s.optimizer, s.fmax, s.max_steps) for s in solver.relaxation_stages],
                         [('FIRE', 0.2, 200), ('BFGS', 0.04, 1000)])
        self.assertEqual(config['train']['type'], 'aenet')
        self.assertEqual(config['sampling']['solver']['type'], 'aenet')
        self.assertEqual(config['observer']['solver'][0]['function'], 'calc_DOI.calc_DOI')

    def test_spinel192_workflow(self):
        from abics.applications.latgas_abinitio_interface.al_driver import DriverParams, sampling_nprocs
        from abics.applications.latgas_abinitio_interface.params import ALParams, reference_batch_size

        config = toml.load(EXAMPLE / 'spinel192/input.toml')
        driver = DriverParams.from_dict(config['al'])
        self.assertEqual(driver.max_iterations, 1)
        self.assertTrue(driver.evaluate_final_model)
        self.assertEqual(sampling_nprocs(config), (15, 15))
        ref = config['mlref']
        self.assertEqual(ref['nreplicas'], config['sampling']['nreplicas'])
        self.assertEqual(ref['nreplicas'] * ref['ndata'], 300)
        self.assertEqual(reference_batch_size(ref), 4)
        solver = ALParams.from_dict(ref['solver'])
        self.assertEqual((solver.pretrained, solver.modal, solver.accelerator), ('7net-omni', 'mpa', 'cueq'))
        self.assertEqual([s.optimizer for s in solver.relaxation_stages], ['FIRE', 'LBFGS'])
        self.assertEqual(config['config']['supercell'], [2, 2, 2])
        groups = config['config']['defect_structure'][0]['groups']
        self.assertEqual({g['name']: g['num'] for g in groups}, {'Al': 128, 'Mg': 64})

    def test_standalone_uses_same_spinel(self):
        config = toml.load(EXAMPLE / 'input.toml')
        standalone = toml.load(EXAMPLE / 'standalone/input.toml')
        self.assertEqual(standalone['mlref']['solver']['type'], 'user')
        for section in ('config', 'sampling', 'train', 'observer'):
            self.assertEqual(config[section], standalone[section])


class TestUmlpObserver(unittest.TestCase):
    def test_doi_and_import_from_another_directory(self):
        with tempfile.TemporaryDirectory() as temporary:
            previous = os.getcwd()
            try:
                os.chdir(temporary)
                observer = load_module('umlp_observer', 'calc_DOI.py')
            finally:
                os.chdir(previous)
        structure = Structure.from_file(EXAMPLE / 'MgAl2O4.vasp')
        self.assertEqual(observer.calc_DOI(structure), 0.0)
        mg = structure.indices_from_symbol('Mg')
        al = structure.indices_from_symbol('Al')
        for i, j in zip(mg, al):
            structure.replace(i, 'Al')
            structure.replace(j, 'Mg')
        self.assertEqual(observer.calc_DOI(structure), 1.0)

    def test_spinel192_doi(self):
        config = toml.load(EXAMPLE / 'spinel192/input.toml')
        module, function = config['observer']['solver'][0]['function'].split('.')
        observer = load_module('spinel192_observer', module + '.py')
        doi = getattr(observer, function)
        structure = Structure.from_file(EXAMPLE / 'MgAl2O4.vasp') * config['config']['supercell']
        self.assertEqual(len(structure), 448)
        self.assertEqual(doi(structure), 0.0)
        mg = structure.indices_from_symbol('Mg')
        al = structure.indices_from_symbol('Al')
        for n, (i, j) in enumerate(zip(mg, al), 1):
            structure.replace(i, 'Al')
            structure.replace(j, 'Mg')
            if n in (1, 32, 64):
                self.assertEqual(doi(structure), n / 64)


# The example uses zip(strict=True), available from Python 3.10.
HAS_ASE = sys.version_info >= (3, 10) and importlib.util.find_spec('ase') is not None


@unittest.skipUnless(HAS_ASE, 'requires Python >=3.10 and ASE (no GPU packages)')
class TestUmlpReferenceOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runner = load_module('umlp_torchsim_runner', 'standalone/run_umlp_torchsim.py')

    def setUp(self):
        import ase.io
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.dirs = [self.root / 'first', self.root / 'second']
        self.atoms = []
        for i, directory in enumerate(self.dirs):
            directory.mkdir()
            atoms = ase.io.read(EXAMPLE / 'MgAl2O4.vasp')
            atoms.positions += i * 0.03
            ase.io.write(directory / 'structure.vasp', atoms, format='vasp')
            self.atoms.append(atoms)
        self.initial = [(p / 'structure.vasp').read_bytes() for p in self.dirs]
        self.rundirs = self.root / 'rundirs.txt'
        self.rundirs.write_text(''.join(str(p) + '\n' for p in self.dirs))
        self.summary = self.root / 'summary.json'
        self.argv = ['run_umlp_torchsim.py', '--rundirs', str(self.rundirs),
                     '--summary', str(self.summary), '--device', 'cpu']
        self.model = SimpleNamespace(device=SimpleNamespace(type='cpu'), max_batch_seen=2,
                                     forward_calls=4)

    def run_with_results(self, converged=(True, True), energy=-10.0):
        final = [a.copy() for a in self.atoms]
        for a in final:
            a.positions += 0.01
        records = [{'converged': ok, 'energy_eV': energy - i,
                    'atomic_fmax': 0.01, 'cell_fmax': 0.02}
                   for i, ok in enumerate(converged)]
        with patch.object(sys, 'argv', self.argv), \
             patch.object(self.runner, 'load_model', return_value=self.model), \
             patch.object(self.runner, 'relax_batch', return_value=(final, records)), \
             patch.object(self.runner.importlib.metadata, 'version', return_value='test'), \
             contextlib.redirect_stdout(io.StringIO()):
            self.runner.main()

    def test_converged_results_keep_input_order(self):
        import ase.io
        import numpy as np
        self.run_with_results()
        for i, directory in enumerate(self.dirs):
            self.assertEqual(float((directory / 'energy.dat').read_text()), -10.0 - i)
            actual = ase.io.read(directory / 'structure.vasp')
            np.testing.assert_allclose(actual.positions, self.atoms[i].positions + .01)
            original = ase.io.read(directory / 'structure_norel.vasp')
            np.testing.assert_allclose(original.positions, self.atoms[i].positions)
        self.assertEqual(len(json.loads(self.summary.read_text())['structures']), 2)

    def test_unconverged_structure_gets_no_reference_energy(self):
        with self.assertRaisesRegex(SystemExit, '1 unconverged references'):
            self.run_with_results(converged=(True, False))
        self.assertTrue((self.dirs[0] / 'energy.dat').exists())
        self.assertFalse((self.dirs[1] / 'energy.dat').exists())
        self.assertEqual((self.dirs[1] / 'structure.vasp').read_bytes(), self.initial[1])
        report = json.loads((self.dirs[1] / 'torchsim_relaxation.json').read_text())
        self.assertFalse(report['converged'])
        self.assertTrue((self.dirs[1] / 'structure_unconverged.vasp').exists())

    def test_nonfinite_energy_cannot_be_collected(self):
        with self.assertRaisesRegex(RuntimeError, 'Non-finite'):
            self.run_with_results(energy=float('nan'))
        for directory, original in zip(self.dirs, self.initial):
            self.assertFalse((directory / 'energy.dat').exists())
            self.assertEqual((directory / 'structure.vasp').read_bytes(), original)

    def test_existing_outputs_are_not_overwritten(self):
        energy = self.dirs[1] / 'energy.dat'
        energy.write_text('123.0\n')
        with patch.object(sys, 'argv', self.argv), \
             patch.object(self.runner, 'load_model') as loader, \
             contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.runner.main()
        loader.assert_not_called()
        self.assertEqual(energy.read_text(), '123.0\n')
        self.assertFalse((self.dirs[0] / 'energy.dat').exists())

    def test_nonfinite_tolerance_is_rejected_before_loading(self):
        with patch.object(sys, 'argv', self.argv + ['--fmax', 'nan']), \
             patch.object(self.runner, 'load_model') as loader, \
             contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.runner.main()
        loader.assert_not_called()


@unittest.skipUnless(HAS_ASE, 'requires Python >=3.10 and ASE (no GPU packages)')
class TestAseReferenceOutputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runner = load_module('umlp_ase_runner', 'standalone/run_umlp_ase.py')

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.initial = (EXAMPLE / 'MgAl2O4.vasp').read_bytes()
        (self.directory / 'structure.vasp').write_bytes(self.initial)

    def run_with_energy(self, energy, converged=True):
        import ase.io
        from ase.calculators.singlepoint import SinglePointCalculator
        atoms = ase.io.read(self.directory / 'structure.vasp')
        calculator = SinglePointCalculator(atoms, energy=energy)
        with patch.object(sys, 'argv', ['run_umlp_ase.py', str(self.directory)]), \
             patch.object(self.runner, 'load_calculator', return_value=calculator), \
             patch.object(self.runner, 'FIRE'), \
             patch.object(self.runner, 'BFGS') as optimizer:
            optimizer.return_value.run.return_value = converged
            self.runner.main()

    def assert_failure_outputs(self, reason):
        self.assertFalse((self.directory / 'energy.dat').exists())
        self.assertEqual((self.directory / 'structure.vasp').read_bytes(), self.initial)
        self.assertTrue((self.directory / 'structure_unconverged.vasp').exists())
        result = json.loads((self.directory / 'ase_relaxation.json').read_text())
        self.assertFalse(result['converged'])
        self.assertEqual(result['failure_reason'], reason)
        return result

    def test_nonfinite_energy_leaves_diagnostics(self):
        for energy in (float('nan'), float('inf'), float('-inf')):
            for converged in (False, True):
                with self.subTest(energy=energy, optimizer_converged=converged):
                    # Each subcase starts with fresh reference inputs.
                    for path in self.directory.iterdir():
                        if path.name != 'structure.vasp':
                            path.unlink()
                    with self.assertRaisesRegex(SystemExit, 'Non-finite potential energy'):
                        self.run_with_energy(energy, converged=converged)
                    result = self.assert_failure_outputs('Non-finite potential energy')
                    self.assertIsNone(result['energy_eV'])

    def test_finite_unconverged_energy_is_not_published(self):
        with self.assertRaisesRegex(SystemExit, 'BFGS did not converge'):
            self.run_with_energy(-10.0, converged=False)
        result = self.assert_failure_outputs('BFGS did not converge')
        self.assertEqual(result['energy_eV'], -10.0)

    def test_converged_finite_energy_is_published(self):
        self.run_with_energy(-10.0)
        self.assertEqual(float((self.directory / 'energy.dat').read_text()), -10.0)
        result = json.loads((self.directory / 'ase_relaxation.json').read_text())
        self.assertTrue(result['converged'])
        self.assertNotIn('failure_reason', result)

    def test_existing_outputs_are_not_overwritten(self):
        energy = self.directory / 'energy.dat'
        energy.write_text('123.0\n')
        with patch.object(sys, 'argv', ['run_umlp_ase.py', str(self.directory)]), \
             patch.object(self.runner, 'load_calculator') as loader, \
             contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.runner.main()
        loader.assert_not_called()
        self.assertEqual(energy.read_text(), '123.0\n')
