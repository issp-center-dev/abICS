"""Exercise actual TorchSim optimizers without downloading any weights."""

import importlib.util
import unittest

import numpy as np
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.params import ALParams


def sample(*positions):
    return Structure(
        np.eye(3) * 8, ["H"] * len(positions), [[x, 0, 0] for x in positions],
        coords_are_cartesian=True,
        site_properties={"seldyn": [[False] * 3] + [[True] * 3] * (len(positions) - 1)},
    )


@unittest.skipUnless(importlib.util.find_spec("torch_sim"), "optional TorchSim dependency")
class TestTorchSim(unittest.TestCase):
    def setUp(self):
        import torch
        from abics.applications.latgas_abinitio_interface.activelearn_torchsim import TorchSimBatch

        self.batch = TorchSimBatch.__new__(TorchSimBatch)
        self.batch.device = torch.device("cpu")
        self.batch.dtype = torch.float64
        self.batch.stats = dict(max_systems=0, forward_calls=0)
        self.calls = []

        def harmonic(state):
            self.calls.append(state.n_systems)
            x = state.positions
            energy = x.new_zeros(state.n_systems).scatter_add_(0, state.system_idx, x.square().sum(1) / 2)
            return dict(energy=energy, forces=-x, stress=x.new_zeros((state.n_systems, 3, 3)))

        self.batch.model = harmonic

    def calculate(self, inputs, **options):
        self.batch.params = ALParams.from_dict(dict(type="sevennet", **options))
        return self.batch.calculate(inputs)

    def test_static(self):
        inputs = [sample(2, 1), sample(3)]
        out = self.calculate(inputs, relax=False)
        self.assertEqual(self.calls, [2])
        self.assertEqual([r[0] for r in out], [2.5, 4.5])
        self.assertEqual([r[1] for r in out], inputs)

    def test_shrink_and_fixed_atoms(self):
        inputs = [sample(2, 0.1), sample(3, 0.001, 0.01), sample(4, 0.2)]
        for optimizer, options in (
            ("FIRE", dict(dt=0.1, dtmax=0.5)),
            ("BFGS", dict(alpha=70)),
            ("LBFGS", dict(alpha=70, memory=5, damping=1.0)),
        ):
            with self.subTest(optimizer=optimizer):
                self.calls.clear()
                out = self.calculate(inputs, optimizer=optimizer, optimizer_options=dict(options, maxstep=0.15))
                self.assertEqual(self.calls[:2], [3, 2])
                self.assertEqual(out[1][2][0]["steps"], 0)
                for s, (energy, relaxed, log) in zip(inputs, out):
                    np.testing.assert_allclose(relaxed[0].coords, s[0].coords)
                    self.assertEqual(relaxed.site_properties, s.site_properties)
                    self.assertLess(log[0]["fmax"], 0.02)
                    self.assertAlmostEqual(energy, (relaxed.cart_coords ** 2).sum() / 2)

    def test_final_step_and_unconverged_member(self):
        out = self.calculate([sample(2, 0.03), sample(3, 0.4)], max_steps=1,
                             optimizer_options=dict(alpha=1, maxstep=0.1))
        self.assertEqual(out[0][2][0]["steps"], 1)
        self.assertIsInstance(out[1], RuntimeError)

    def test_cell_filter_and_stage_handoff(self):
        inputs = [sample(0.3, 0.4), sample(0.5)]
        for s in inputs:
            s.remove_site_property("seldyn")
        stages = [dict(optimizer="FIRE", max_steps=1), dict(optimizer="BFGS", max_steps=20)]
        out = self.calculate(inputs, relax_cell=True, relaxation_stages=stages)
        for _, _, log in out:
            self.assertGreater(log[0]["fmax"], 0.02)
            self.assertLess(log[1]["fmax"], 0.02)

    def test_orb_requires_atoms_adapter(self):
        from unittest.mock import patch

        from abics.applications.latgas_abinitio_interface import activelearn_torchsim as backend, orb

        params = ALParams.from_dict(dict(type="orb", device="cpu"))
        with patch.object(backend, "version", return_value="test"), \
                patch.object(orb, "load_orb_model", return_value=object()):
            batch = backend.TorchSimBatch(params)
            with self.assertRaisesRegex(ValueError, "omit .*mlref.batch"):
                batch.load("checkpoint")

    def test_accelerator_selection(self):
        import sys
        from types import SimpleNamespace
        from unittest.mock import patch

        from abics.applications.latgas_abinitio_interface import activelearn_torchsim as backend

        def adapter(model, enable_cueq=False, **kwargs):
            self.assertTrue(enable_cueq)
            return SimpleNamespace(device=kwargs["device"], dtype=kwargs["dtype"])

        p = ALParams.from_dict(dict(type="mace", device="cuda", accelerator="cueq"))
        info = {"cuequivariance": "0.9.1"}
        with patch.dict(sys.modules, {"torch_sim.models.mace": SimpleNamespace(MaceModel=adapter)}), \
                patch.object(backend.torch.cuda, "device_count", return_value=1), \
                patch.object(backend, "version", return_value="test"), \
                patch.object(backend, "accelerator_versions", return_value=info):
            batch = backend.TorchSimBatch(p)
            batch.load("checkpoint")
            self.assertEqual(batch.info["cuequivariance"], "0.9.1")
