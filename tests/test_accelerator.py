"""Solver-specific accelerator selection without GPU or MLIP dependencies."""

import os
import sys
import unittest
import warnings
from types import SimpleNamespace
from unittest.mock import patch

from abics.applications.latgas_abinitio_interface.accelerator import (
    accelerator_versions, build_calculator, check_accelerators,
)
from abics.applications.latgas_abinitio_interface.params import ALParams, DFTParams


class TestAccelerator(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ, {f"SEVENNET_ENABLE_{key}": "0" for key in ("CUEQ", "OEQ", "FLASH")})
        env.start()
        self.addCleanup(env.stop)

    def test_selection(self):
        for params in (DFTParams, ALParams):
            for solver in ("sevennet", "mace"):
                for key in (("cueq", "oeq", "flash") if solver == "sevennet" else ("cueq",)):
                    with self.subTest(params=params, solver=solver, key=key):
                        p = params.from_dict(dict(type=solver, accelerator=key, device="cuda:1", relax=False))
                        self.assertEqual(p.accelerator, key)
                self.assertIsNone(params.from_dict(dict(type=solver, accelerator="none")).accelerator)
                with self.assertRaisesRegex(ValueError, "CUDA"):
                    params.from_dict(dict(type=solver, accelerator="cueq"))

    def test_invalid_options(self):
        for solver, key in (("sevennet", True), ("sevennet", "auto"), ("mace", "flash"),
                            ("mace", "oeq"), ("chgnet", "cueq"), ("orb", "oeq")):
            with self.subTest(solver=solver, key=key), self.assertRaisesRegex(ValueError, "accelerator"):
                DFTParams.from_dict(dict(type=solver, device="cuda", accelerator=key))

    def test_environment(self):
        os.environ["SEVENNET_ENABLE_FLASH"] = "1"
        opts = dict(type="sevennet", device="cuda")
        self.assertEqual(ALParams.from_dict(opts).accelerator, "flash")
        self.assertEqual(DFTParams.from_dict(dict(opts, accelerator="flash")).accelerator, "flash")
        self.assertIsNone(DFTParams.from_dict(dict(type="mace")).accelerator)
        for key in ("none", "cueq"):
            with self.assertRaisesRegex(ValueError, "SEVENNET_ENABLE_FLASH"):
                DFTParams.from_dict(dict(opts, accelerator=key))
        os.environ["SEVENNET_ENABLE_OEQ"] = "1"
        with self.assertRaisesRegex(ValueError, "only one"):
            ALParams.from_dict(opts)

    def test_all_ranks_stop_when_one_cannot_use_the_accelerator(self):
        class Comm:
            def __init__(self, others):
                self.others, self.calls = others, 0

            def allgather(self, value):
                self.calls += 1
                return [value, *self.others]

        root = dict(sampling=dict(solver=dict(type="mace", accelerator="cueq", device="cuda:1")),
                    observer=dict(solver=[dict(type="chgnet", name="x")]))
        cuda = SimpleNamespace(device_count=lambda: 2)
        modules = dict(torch=SimpleNamespace(device=lambda _: SimpleNamespace(index=1), cuda=cuda),
                       cuequivariance_torch=SimpleNamespace(__version__="1"),
                       cuequivariance_ops_torch=SimpleNamespace(__version__="1"))
        with patch.dict(sys.modules, modules):
            comm = Comm([None])
            check_accelerators(comm, root)
            self.assertEqual(comm.calls, 1)
            # The local check passes, but another rank reports a failure.
            with self.assertRaisesRegex(RuntimeError, "rank 1: ValueError: no CUDA"):
                check_accelerators(Comm(["ValueError: no CUDA"]), root)
            # The local failure is exchanged, not raised before the collective.
            cuda.device_count = lambda: 1
            comm = Comm([None])
            with self.assertRaisesRegex(RuntimeError, "rank 0: ValueError: CUDA device"):
                check_accelerators(comm, root)
            self.assertEqual(comm.calls, 1)
        # Without a SevenNet or MACE solver no rank enters the collective.
        comm = Comm([None])
        check_accelerators(comm, dict(sampling=dict(solver=dict(type="chgnet"))))
        check_accelerators(comm, {})
        self.assertEqual(comm.calls, 0)

    def test_runtime_checks(self):
        p = ALParams.from_dict(dict(type="mace", accelerator="cueq", device="cuda:1"))
        cuda = SimpleNamespace(device_count=lambda: 1)
        modules = dict(torch=SimpleNamespace(device=lambda _: SimpleNamespace(index=1), cuda=cuda),
                       cuequivariance_torch=None, cuequivariance_ops_torch=SimpleNamespace(__version__="1"))
        with patch.dict(sys.modules, modules):
            with self.assertRaisesRegex(ValueError, "CUDA device"):
                accelerator_versions(p)
            cuda.device_count = lambda: 2
            with self.assertRaisesRegex(ValueError, "installation"):
                accelerator_versions(p)
            sys.modules["cuequivariance_torch"] = SimpleNamespace(__version__="2")
            self.assertEqual(accelerator_versions(p), {"cuequivariance": "2", "cuequivariance_ops": "1"})

    def test_unsupported_calculator_and_model(self):
        def legacy(**kwargs):
            return kwargs

        def fallback(enable_cueq=False):
            if enable_cueq:
                warnings.warn_explicit("Unsupported model, fallback to e3nn", UserWarning,
                                       "cue_helper.py", 1, module="sevenn.nn.cue_helper")

        self.assertEqual(build_calculator(legacy, None, device="cpu"), {"device": "cpu"})
        with self.assertRaisesRegex(ValueError, "does not support"):
            build_calculator(legacy, "flash")
        with self.assertRaisesRegex(ValueError, "fallback"):
            build_calculator(fallback, "cueq")
