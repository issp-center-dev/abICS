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

import unittest
from unittest.mock import Mock, patch

import numpy as np
import numpy.random as random


from abics.mc import Model, CanonicalMonteCarlo
from abics.sampling.wl import WangLandauMonteCarlo

random.seed(12345)


class TestMC(unittest.TestCase):
    class MyModel(Model):
        def energy(self, config):
            return config[0] * config[1]

        def newconfig(self, config, dconfig):
            ret = config[:]
            ret[dconfig] *= -1.0
            return ret

        def trialstep(self, config, energy):
            dconfig = random.randint(0, 1)
            dE = self.energy(self.newconfig(config, dconfig)) - energy
            return dconfig, dE

    def test_mc(self):
        self.mc = CanonicalMonteCarlo(TestMC.MyModel(), 1.0, [1.0,1.0])
        # self.mc = CanonicalMonteCarlo(TestMC.dmodel, 1.0, 1)
        N = 100
        S = 0.0
        S2 =0.0
        for i in range(N):
            E = self.mc.run(100, sample_frequency=1)[0]
            S += E
            S2 += E*E
        m = S/N
        er = np.sqrt((S2 - S*S/N)/(N-1)/N)
        self.assertTrue(np.isclose(-np.tanh(1.0), m, atol=3*er, rtol=0.0))


class TestWangLandauTrials(unittest.TestCase):
    def setUp(self):
        self.model = Mock(spec=Model)
        self.model.energy.return_value = 0.0
        self.model.newconfig.return_value = "new"
        self.mc = WangLandauMonteCarlo(
            self.model, finit=1.0, emin=0.0, emax=2.0, n_interval=2, config="old"
        )
        self.mc.initialize()

    def test_two_value_trial(self):
        self.model.trialstep.return_value = ("new", 1.0)
        self.mc.MCstep()
        self.assertEqual(self.mc.config, "new")
        np.testing.assert_array_equal(self.mc.hist, [0, 1])

    def test_proposal_weight_changes_acceptance(self):
        # With equal entropies the proposal ratio reduces acceptance to 1/4.
        self.model.trialstep.return_value = ("new", 1.0, np.log(0.25))
        with patch("abics.sampling.wl.rand.random", return_value=0.5):
            self.mc.MCstep()
        self.model.newconfig.assert_not_called()
        self.assertEqual(self.mc.nfail, 0)
        np.testing.assert_array_equal(self.mc.hist, [1, 0])

    def test_failed_trial_updates_current_bin(self):
        self.model.trialstep.return_value = (None, 0.0, np.nan)
        self.mc.MCstep()
        self.model.newconfig.assert_not_called()
        self.assertEqual(self.mc.ntrials, 1)
        self.assertEqual(self.mc.nfail, 1)
        self.assertEqual(self.mc.naccepted, 0)
        np.testing.assert_array_equal(self.mc.hist, [1, 0])
        np.testing.assert_array_equal(self.mc.entropy, [1.0, 0.0])
