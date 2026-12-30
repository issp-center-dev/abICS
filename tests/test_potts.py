# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see http://www.gnu.org/licenses/.

import itertools
import unittest

import numpy as np

from abics.mc import CanonicalMonteCarlo
from abics.util import global_rng
from abics.applications.lattice_model.potts import Potts, Configuration


def run(multistep, Q, Ls, kT, nblocks, nsub, seed=5):
    np.random.seed(seed)
    config = Configuration(Q, Ls)
    mc = CanonicalMonteCarlo(Potts(multistep=multistep), kT, config)
    mc.energy = config.energy
    energies = []
    for _ in range(nblocks):
        mc.MCstep(nsub)
        energies.append(mc.energy)
    return mc, np.array(energies)


def exact(Q, Ls, kT):
    """Mean energy and heat capacity by enumeration of all configurations."""
    config = Configuration(Q, Ls)
    E = []
    for s in itertools.product(range(Q), repeat=config.N):
        config.spins = np.array(s).reshape(Ls)
        config.calc_energy()
        E.append(config.energy)
    E = np.array(E)
    w = np.exp(-(E - E.min()) / kT)
    w /= w.sum()
    mean = (w * E).sum()
    return mean, ((w * E * E).sum() - mean**2) / kT**2


class TestPotts(unittest.TestCase):
    def test_global_rng_shares_the_state_of_numpy_random(self):
        np.random.seed(3)
        ref = [np.random.random() for _ in range(4)]
        np.random.seed(3)
        rng = global_rng()
        self.assertEqual([np.random.random(), rng.random(), np.random.random(), rng.random()], ref)

    def test_multistep_gives_the_chain_of_single_steps(self):
        for Q, Ls, kT in ((2, [8, 8], 1.1), (3, [6, 5], 1.0), (4, [4, 3, 5], 1.5), (2, [16], 0.7)):
            nsub = int(np.prod(Ls))
            ref, E_ref = run(False, Q, Ls, kT, 100, nsub)
            next_random = np.random.random()
            self.assertIsNone(getattr(ref.model, "multistep", None))
            for multistep in ("python", True):
                mc, E = run(multistep, Q, Ls, kT, 100, nsub)
                self.assertEqual(np.random.random(), next_random)
                np.testing.assert_array_equal(E, E_ref)
                np.testing.assert_array_equal(mc.config.spins, ref.config.spins)
                self.assertEqual(
                    (mc.naccepted, mc.ntrials, mc.nfail), (ref.naccepted, ref.ntrials, ref.nfail)
                )
                # energy and magnetization kept by the configuration
                check = Configuration(Q, Ls)
                check.spins = mc.config.spins.copy()
                check.calc_energy()
                check.calc_mag()
                self.assertEqual(mc.config.energy, check.energy)
                self.assertEqual(mc.energy, check.energy)
                self.assertEqual(mc.config.N_zero, check.N_zero)

    def test_exact_energy_and_heat_capacity(self):
        """Against the enumeration of all configurations of a small lattice (within 4 standard errors)."""
        try:
            import numba  # noqa: F401
            nsweeps = 100000
        except ImportError:
            nsweeps = 10000
        for Q, Ls, kT in ((2, [4, 4], 1.13), (3, [3, 3], 1.0)):
            mean, cv = exact(Q, Ls, kT)
            mc, E = run(True, Q, Ls, kT, 500 + nsweeps, int(np.prod(Ls)), seed=1)
            blocks = E[500:].reshape(20, -1)
            cvs = blocks.var(axis=1) / kT**2
            self.assertLess(abs(blocks.mean() - mean), 4 * blocks.mean(axis=1).std(ddof=1) / np.sqrt(20))
            self.assertLess(abs(cvs.mean() - cv), 4 * cvs.std(ddof=1) / np.sqrt(20))

    def test_mcstep_uses_multistep_of_a_model(self):
        class Blocks:
            def multistep(self, config, energy, kT, nsteps, rng):
                assert rng is global_rng()
                return config + nsteps, energy - 0.5 * nsteps, nsteps - 1, 1

        mc = CanonicalMonteCarlo(Blocks(), 2.0, config=0)
        mc.energy = 1.0
        mc.MCstep(10)
        mc.MCstep(4)
        self.assertEqual((mc.config, mc.energy), (14, -6.0))
        self.assertEqual((mc.ntrials, mc.naccepted, mc.nfail), (14, 12, 2))

    def test_multistep_option(self):
        with self.assertRaises(ValueError):
            Potts(multistep="fast")


if __name__ == "__main__":
    unittest.main()
