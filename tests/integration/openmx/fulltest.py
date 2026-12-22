import os
import unittest
import sys

import toml

from mpi4py import MPI
import numpy as np

sys.path.insert(0, "../../../")

from abics.scripts.main import main_impl


class TestAbics(unittest.TestCase):
    def test_hoge(self):
        main_impl(toml.load("input.toml"))
        if MPI.COMM_WORLD.Get_rank() == 0:
            # Reference values obtained with OpenMX 3.9.
            ref_T = np.array([[0.08617333262, 0.08617333262], [0.103407999144, 0.103407999144]])
            ref_E = np.array(
                [[-5966.224257538437, -5966.224257538437], [-5963.873264469013, -5963.873264469013]]
            )
            T = np.zeros((2, 2))
            E = np.zeros((2, 2))
            for i in (0, 1):
                with open(os.path.join(str(i), "obs.dat")) as f:
                    rows = [line.split() for line in f if not line.startswith("#")]
                for j in (0, 1):
                    # columns: step, temperature, energy_internal, energy, ...
                    T[i, j] = float(rows[j][1])
                    E[i, j] = float(rows[j][2])

            # print()
            # print(T)
            # print(E)
            # print()
            # print(ref_T)
            # print(ref_E)
            # print()

            self.assertTrue(np.allclose(T, ref_T))
            self.assertTrue(np.allclose(E, ref_E))


if __name__ == "__main__":
    unittest.main()
