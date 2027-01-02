"""Check offline model selection and the explicit download command without ML packages."""

import io
import os
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import MagicMock, call, patch

from abics.applications.latgas_abinitio_interface.pretrained import (
    resolve_pretrained_checkpoint as resolve,
)
from abics.scripts import download_model
from abics.util import launched_by_mpi


class TestPretrainedModels(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        # The resolver returns resolved paths; the temporary directory may be a symlink.
        self.root = Path(directory.name).resolve()

    def test_mace_cache_and_default(self):
        models = MagicMock()
        models.local_model_path = str(self.root / "bundled")
        models.get_cache_dir.return_value = self.root
        models.mace_mp_urls = {"small": "https://example.org/a-1_b.model"}
        cached = self.root / "a1_bmodel"

        def download(name):
            cached.write_bytes(b"x")
            return str(cached)

        models.download_mace_mp_checkpoint.side_effect = download
        packages = {"mace.calculators": SimpleNamespace(foundations_models=models)}
        with patch.dict(sys.modules, packages):
            Path(models.local_model_path).write_bytes(b"default")
            self.assertEqual(resolve("mace"), models.local_model_path)
            with self.assertRaisesRegex(FileNotFoundError, "abics_download_model mace small"):
                resolve("mace", "small")
            with self.assertRaises(ValueError):
                resolve("mace", "unknown", allow_download=True)
            models.download_mace_mp_checkpoint.assert_not_called()
            self.assertEqual(resolve("mace", "small", allow_download=True), str(cached))
            self.assertEqual(resolve("mace", "small"), str(cached))
            models.download_mace_mp_checkpoint.assert_called_once_with("small")
            cached.write_bytes(b"")
            with self.assertRaisesRegex(ValueError, "Empty checkpoint"):
                resolve("mace", "small")

    def test_legacy_mace_default(self):
        models = SimpleNamespace(local_model_path=str(self.root / "bundled"))
        packages = {"mace.calculators": SimpleNamespace(foundations_models=models)}
        cache = self.root / ".cache/mace"
        cache.mkdir(parents=True)
        with patch.dict(sys.modules, packages), patch.object(Path, "home", return_value=self.root):
            for version, filename in (
                ("0.3.8", "20231203mace128L1_epoch199model"),
                ("0.3.13", "macempa0mediummodel"),
            ):
                with patch("importlib.metadata.version", return_value=version):
                    (cache / filename).write_bytes(b"x")
                    self.assertEqual(resolve("mace"), str(cache / filename))

    def test_sevennet_package_and_user_cache(self):
        bundled = self.root / "default.pth"
        bundled.write_bytes(b"default")
        const = SimpleNamespace(
            _prefix=str(self.root),
            SEVENNET_0_11Jul2024=str(bundled),
            SEVENNET_omat=str(self.root / "OMat" / "model.pth"),
            CHECKPOINT_DOWNLOAD_LINKS={str(self.root / "OMat" / "model.pth"): "url"},
        )
        util = MagicMock()
        packages = {"sevenn": SimpleNamespace(_const=const), "sevenn.util": util}
        with patch.dict(sys.modules, packages), patch.object(Path, "home", return_value=self.root):
            self.assertEqual(resolve("sevennet"), str(bundled))
            self.assertEqual(resolve("sevennet", "SevenNet-0_11July2024"), str(bundled))
            const.SEVENNET_0_11July2024 = const.SEVENNET_0_11Jul2024
            del const.SEVENNET_0_11Jul2024
            self.assertEqual(resolve("sevennet"), str(bundled))
            with self.assertRaisesRegex(FileNotFoundError, "abics_download_model sevennet 7net-omat"):
                resolve("sevennet", "7net-omat")
            util.pretrained_name_to_path.assert_not_called()
            cached = self.root / ".cache/sevennet/OMat/model.pth"
            cached.parent.mkdir(parents=True)

            def download(name):
                cached.write_bytes(b"x")
                return str(cached)

            util.pretrained_name_to_path.side_effect = download
            self.assertEqual(resolve("sevennet", "7net-omat", allow_download=True), str(cached))
            self.assertEqual(resolve("sevennet", "7net-omat"), str(cached))
            util.pretrained_name_to_path.assert_called_once_with("7net-omat")

    def test_orb_uses_local_cache_during_sampling(self):
        def load(weights_path="https://example.org/model.ckpt"):
            raise AssertionError("Checkpoint lookup should not initialize Orb")

        registry = {"orb-v3-conservative-20-omat": load}
        cache = MagicMock()
        cache.get_cache_dir.return_value = self.root
        cache.resource_to_filename.return_value = "hash"
        cache.find_latest_cached.return_value = None
        path = self.root / "hash.etag"
        cache.cached_path.return_value = path
        packages = {
            "orb_models.forcefield.pretrained": SimpleNamespace(ORB_PRETRAINED_MODELS=registry),
            "cached_path": cache,
        }
        with patch.dict(sys.modules, packages):
            with self.assertRaisesRegex(FileNotFoundError, "abics_download_model orb"):
                resolve("orb")
            with self.assertRaisesRegex(ValueError, "unsupported Orb"):
                resolve("orb", "unknown", allow_download=True)
            cache.cached_path.assert_not_called()
            path.write_bytes(b"checkpoint")
            self.assertEqual(resolve("orb", allow_download=True), str(path))
            cache.find_latest_cached.return_value = path
            self.assertEqual(resolve("orb"), str(path))
            cache.cached_path.assert_called_once_with("https://example.org/model.ckpt")

    def test_chgnet_is_bundled(self):
        package = SimpleNamespace(__file__=str(self.root / "__init__.py"))
        with patch.dict(sys.modules, {"chgnet": package}):
            with self.assertRaisesRegex(FileNotFoundError, "Reinstall chgnet"):
                resolve("chgnet", allow_download=True)
            path = self.root / "pretrained/r2scan/model.pth.tar"
            path.parent.mkdir(parents=True)
            path.write_bytes(b"x")
            self.assertEqual(resolve("chgnet", "r2scan"), str(path))

    @patch.dict(sys.modules, {"mpi4py": None})
    @patch.object(download_model, "resolve_pretrained_checkpoint")
    def test_command_rejects_mpi_launch_before_download(self, lookup):
        for env in (
            {"OMPI_COMM_WORLD_SIZE": "1"},
            {"PMI_SIZE": "2"},
            {"SLURM_JOB_ID": "123", "PMIX_RANK": "0"},
            {"SLURM_JOB_ID": "123", "PMI_SIZE": "1", "PMI_RANK": "0"},
        ):
            with self.subTest(env=env), patch.dict(os.environ, env, clear=True):
                self.assertTrue(launched_by_mpi())
                stderr = io.StringIO()
                with patch("sys.stderr", stderr), self.assertRaises(SystemExit) as error:
                    download_model.main(["sevennet"])
                self.assertEqual(error.exception.code, 2)
                message = stderr.getvalue()
                for name, value in env.items():
                    if name != "SLURM_JOB_ID":
                        self.assertIn(f"{name}={value}", message)
                self.assertNotIn("SLURM_JOB_ID", message)
                self.assertIn("Run abics_download_model once from a regular shell", message)
                self.assertIn("outside mpiexec, mpirun, or an MPI-enabled srun session", message)
        lookup.assert_not_called()

    @patch.dict(sys.modules, {"mpi4py": None})
    @patch.dict(os.environ, {"SLURM_JOB_ID": "123"}, clear=True)
    @patch("sys.stdout", new_callable=io.StringIO)
    @patch.object(download_model, "resolve_pretrained_checkpoint", return_value="/cache/model")
    def test_command_by_name_and_input(self, lookup, output):
        self.assertFalse(launched_by_mpi())
        download_model.main(["sevennet", "7net-omat"])
        lookup.assert_called_once_with("sevennet", "7net-omat", allow_download=True)
        self.assertIn("/cache/model", output.getvalue())
        lookup.reset_mock()
        download_model.main(["orb"])
        lookup.assert_called_once_with("orb", None, allow_download=True)
        lookup.reset_mock()
        config = self.root / "input.toml"
        config.write_text("""
[sampling.solver]
type = "mace"
pretrained = "small"
[[observer.solver]]
type = "sevennet"
pretrained = "7net-mf-0"
modal = "PBE"
[[observer.solver]]
type = "mace"
pretrained = "small"
[[observer.solver]]
type = "chgnet"
use_pretrained = false
checkpoint = "my-model"
[[observer.solver]]
type = "User"
""")
        download_model.main([str(config)])
        self.assertEqual(lookup.call_args_list, [
            call("mace", "small", allow_download=True),
            call("sevennet", "7net-mf-0", allow_download=True),
        ])

    @patch("sys.stderr", new_callable=io.StringIO)
    @patch.object(download_model, "resolve_pretrained_checkpoint")
    def test_local_only_input_does_not_download(self, lookup, output):
        config = self.root / "input.toml"
        config.write_text('[sampling.solver]\ntype = "mace"\nuse_pretrained = false\n')
        with self.assertRaises(SystemExit):
            download_model.main([str(config)])
        lookup.assert_not_called()
        self.assertIn("No pretrained", output.getvalue())
