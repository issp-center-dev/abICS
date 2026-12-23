"""Regression tests for replaying lattice-gas observables from saved samples."""

import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from mpi4py import MPI
import numpy as np
from pymatgen.core import Structure
import toml

from abics.applications.latgas_abinitio_interface.default_observer import DefaultObserver
from abics.exception import InputError
from abics.scripts.postproc_dft_latgas import postproc_dft_latgas


SPINEL = Path(__file__).resolve().parents[1] / "examples/spinel/MgAl2O4.vasp"


def first_site(structure):
    # Sensitive to species order, cell and displacement from the ideal site.
    return structure[0].specie.Z + structure[0].x


def first_position(structure):
    return structure[0].coords


class TestPostproc(unittest.TestCase):
    def setUp(self):
        self.params = toml.load(Path(__file__).parent / "integration/mock/input.toml")
        self.params["sampling"].update(nreplicas=1, kTs=[1200.0])
        self.params["sampling"]["solver"] = {"type": "user", "use_tmpdir": False}
        self.params["observer"] = {
            "solver": [
                {
                    "name": "first_site",
                    "type": "user",
                    "perturb": 0.0,
                    "function": f"{__name__}.first_site",
                    "use_tmpdir": False,
                }
            ],
        }
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        self.addCleanup(setattr, sys, "path", sys.path.copy())
        self.addCleanup(np.random.set_state, np.random.get_state())
        os.chdir(tmp.name)
        Path("0").mkdir()
        np.save("0/kT_hist.npy", [0.1, 0.1])
        np.save("0/Trank_hist.npy", [0, 0])
        np.save("0/obs_save.npy", [[-1, -2, 0], [-3, -4, 0]])

    def test_replay_matches_live_observer(self):
        self.params["observer"]["similarity"] = {
            "reference_structure": str(SPINEL),
            "ignored_species": ["Al", "O"],
        }
        observer = DefaultObserver(
            MPI.COMM_SELF, params=self.params["observer"], with_energy=False
        )
        expected = []
        os.chdir("0")
        for i in range(2):
            before = Structure.from_file(SPINEL)
            before.sort(key=lambda site: site.species_string)
            before.translate_sites([0], [0.01 * (i + 1), 0, 0])
            after = before.copy()
            after.remove_species(["O"])
            after.translate_sites([0], [0.03, 0, 0])
            config = SimpleNamespace(structure=after, structure_norel=before)
            state = SimpleNamespace(config=config)
            expected.append(observer.logfunc(state))
            observer.lprintcount = i
            observer.writefile(state)
        os.chdir("..")
        with patch("abics.scripts.postproc_dft_latgas.rxmc.postproc") as aggregate:
            postproc_dft_latgas(self.params)
            result = aggregate.call_args.kwargs
            self.assertEqual(
                result["obsnames"],
                ["energy_internal", "energy", "first_site", "similarity_Mg"],
            )
            np.testing.assert_allclose(result["obs_save"][:, :2], [[-1, -2], [-3, -4]])
            np.testing.assert_allclose(result["obs_save"][:, 2:], expected)

            for path in Path("0").glob("structure.*.vasp"):
                path.unlink()
            postproc_dft_latgas(self.params)
            np.testing.assert_allclose(
                aggregate.call_args.kwargs["obs_save"], result["obs_save"]
            )

    def test_vector_and_scalar_from_norel_only(self):
        solver = self.params["observer"]["solver"][0]
        self.params["observer"]["solver"].insert(
            0, dict(solver, name="position", function=f"{__name__}.first_position")
        )
        structure = Structure.from_file(SPINEL)
        expected = []
        for i in range(2):
            structure.translate_sites([0], [0.01, 0, 0])
            structure.to(fmt="POSCAR", filename=f"0/structure_norel.{i}.vasp")
            expected.append([*structure[0].coords, first_site(structure)])

        with patch("abics.scripts.postproc_dft_latgas.rxmc.postproc") as aggregate:
            postproc_dft_latgas(self.params)
        result = aggregate.call_args.kwargs
        self.assertEqual(result["obslengths"], [1, 1, 3, 1])
        np.testing.assert_allclose(result["obs_save"][:, 2:], expected)

    def test_missing_snapshot(self):
        with self.assertRaisesRegex(InputError, r"0/structure_norel\.0\.vasp"):
            postproc_dft_latgas(self.params)

    def test_malformed_snapshot(self):
        Path("0/structure_norel.0.vasp").write_text("invalid POSCAR")
        with self.assertRaisesRegex(InputError, r"0/structure_norel\.0\.vasp"):
            postproc_dft_latgas(self.params)

    def test_inconsistent_histories(self):
        np.save("0/kT_hist.npy", [0.1])
        with self.assertRaisesRegex(InputError, "kT_hist.*obs_save"):
            postproc_dft_latgas(self.params)
