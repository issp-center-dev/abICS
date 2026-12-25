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

import os
import pickle
import tempfile
import unittest
from io import StringIO
from itertools import product
from unittest.mock import Mock, patch

import numpy as np
import numpy.random as random


from abics.applications.lattice_model.potts import Configuration, Potts
from abics.mc import Model, CanonicalMonteCarlo
from abics.observer import ObserverBase
from abics.replica_params import ParallelWLParams
from abics.sampling.wl import WangLandauMonteCarlo
from abics.sampling.wl_mpi import ParallelWL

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


def read_wl_output(save):
    output = StringIO()
    save(output)
    output.seek(0)
    return np.loadtxt(output, unpack=True)


class TestWangLandauCoverage(unittest.TestCase):
    def walker(self, **kwargs):
        model = Mock(spec=Model)
        model.energy.return_value = 0.0
        mc = WangLandauMonteCarlo(
            model, finit=1.0, emin=0.0, emax=4.0, n_interval=4, config="old",
            ffactor=0.5, check_interval=2, **kwargs,
        )
        mc.initialize()
        return mc

    def test_invalid_mode(self):
        with self.assertRaisesRegex(ValueError, "coverage_mode"):
            self.walker(coverage_mode="unknown")

    def test_output_before_first_visit(self):
        mc = self.walker()
        for save in (mc.save_dos, mc.save_entropy):
            energy, values = read_wl_output(save)
            np.testing.assert_array_equal(energy, mc.energies)
            self.assertTrue(np.isnan(values).all())

    def test_output_after_histogram_reset(self):
        mc = self.walker()
        for index in (0, 3, 0):
            mc._record_visit(index)
        np.testing.assert_array_equal(mc.hist, 0)
        # A shifted log DOS must still normalize over visited bins only.
        mc.entropy[[0, 3]] = [-3.0, -2.0]
        for save, expected in (
            (mc.save_dos, [np.exp(-1.0), np.nan, np.nan, 1.0]),
            (mc.save_entropy, [-3.0, np.nan, np.nan, -2.0]),
        ):
            energy, values = read_wl_output(save)
            np.testing.assert_array_equal(energy, mc.energies)
            np.testing.assert_allclose(values, expected, equal_nan=True)
        np.testing.assert_array_equal(mc.entropy, [-3.0, 0.0, 0.0, -2.0])

    def test_one_bin_never_refines(self):
        for mode in ("fixed", "adaptive"):
            with self.subTest(mode=mode):
                mc = self.walker(coverage_mode=mode)
                mc.model.trialstep.return_value = ("outside", 4.0)
                mc.MCstep(6)
                self.assertEqual(mc.fcurrent, 1.0)
                np.testing.assert_array_equal(mc.hist, [6, 0, 0, 0])

    def test_fixed_requires_both_edges_but_allows_gaps(self):
        for bins in ((0, 2), (1, 3), (0, 3)):
            with self.subTest(bins=bins):
                mc = self.walker()
                for index in (*bins, bins[0]):
                    mc._record_visit(index)
                self.assertEqual(mc.fcurrent, 0.5 if bins == (0, 3) else 1.0)

    def test_adaptive_refines_interior_and_requires_revisits(self):
        mc = self.walker(coverage_mode="adaptive")
        for index in (1, 2, 1):
            mc._record_visit(index)
        self.assertEqual(mc.fcurrent, 0.5)
        np.testing.assert_array_equal(mc.hist, [0, 0, 0, 0])
        mc._record_visit(1)
        mc._record_visit(1)
        self.assertEqual(mc.fcurrent, 0.5)

    def test_late_discovery_restarts_check_interval(self):
        mc = self.walker()
        mc._ever_visited[[0, 3]] = True
        mc.entropy[:] = [1010, 0, 0, 1000]
        mc.hist[:] = [5, 0, 0, 4]
        mc._steps_since_check = 1
        mc.fcurrent = 1e-6
        mc.model.trialstep.return_value = ("new", 1.0)
        with patch.object(mc, "_check_flatness") as check:
            mc.MCstep()
            check.assert_not_called()
            self.assertEqual(mc.fcurrent, 1e-6)
            np.testing.assert_array_equal(mc.hist, [0, 1, 0, 0])
            np.testing.assert_array_equal(mc.entropy, [1010, 1000 + 1e-6, 0, 1000])
            mc.model.trialstep.return_value = ("outside", 3.0)
            mc.MCstep()
            check.assert_called_once_with()
            np.testing.assert_array_equal(mc.hist, [0, 2, 0, 0])


class TestWangLandauStopping(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(tmp.name)
        self.addCleanup(random.set_state, random.get_state())
        # Alternate between two bins. The second bin is discovered on trial 2,
        # so the first flat histogram occurs on trial 3, then again on trial 5.
        self.model = Mock(spec=Model)
        self.model.energy.side_effect = lambda config: config
        self.model.trialstep.side_effect = lambda c, e: (1 - c, 1 - 2 * c)
        self.model.newconfig.side_effect = lambda c, new: new

    def walker(self, ffinal=0.0):
        return WangLandauMonteCarlo(
            self.model, 1.0, 0.0, 2.0, 2, 0, ffactor=0.5,
            check_interval=2, ffinal=ffinal,
        )

    def test_threshold_stops_substeps_and_observations(self):
        mc = self.walker(ffinal=0.25)
        mc.run(20, sample_frequency=1, nsubsteps_in_step=4,
               observer=ObserverBase(), save_obs=True)
        self.assertEqual(mc.ntrials, 5)
        self.assertEqual(mc.fcurrent, 0.25)
        self.assertEqual(len(mc.obs_save), 2)
        self.assertTrue(os.path.isfile("dos.dat"))
        self.assertTrue(os.path.isfile("entropy.dat"))
        self.assertIsNone(mc.run(20, sample_frequency=1))
        self.assertEqual(mc.ntrials, 5)

    def test_step_limit_and_disabled_threshold(self):
        for threshold in (0.0, 1e-8):
            with self.subTest(ffinal=threshold):
                mc = self.walker(threshold)
                mc.run(6, observer=ObserverBase())
                self.assertEqual(mc.ntrials, 6)
                self.assertFalse(mc.finished())

    def test_nonwriter_skips_observer_and_files_but_runs_solver(self):
        comm = Mock()
        comm.Get_rank.return_value = 0
        comm.Get_size.return_value = 1
        comm.allgather.side_effect = lambda local: [local]
        worker = ParallelWL(
            comm, WangLandauMonteCarlo, self.model, [0], (0, 2), 2, 1.0,
            ffactor=0.5, check_interval=2, ffinal=0.25, write_node=False,
        )
        observer = Mock(spec=ObserverBase)
        for _ in range(2):  # The second call starts at ffinal.
            result = worker.run(20, 1, 1, nsubsteps_in_step=4, observer=observer)
            self.assertIsNone(result)
            self.assertEqual(worker.mycalc.ntrials, 5)
            self.assertEqual(os.listdir("0"), [])
        self.model.energy.assert_called_once_with(0)
        self.assertEqual(self.model.trialstep.call_count, 5)
        self.assertEqual(observer.mock_calls, [])
        self.assertEqual(comm.allgather.call_count, 2)

    def test_ensemble_tracks_writer_with_random_observer_and_solver(self):
        comm = Mock()
        comm.Get_rank.return_value = 0
        comm.Get_size.return_value = 1
        comm.allgather.side_effect = lambda local: [local]
        ensemble = Mock()
        ensemble.Get_size.return_value = 2
        states = []
        # Record the writer's broadcasts and replay them on the other member.
        class RandomObserver(ObserverBase):
            def logfunc(self, calc):
                return (random.random(),)

        def run_member(rank):
            ensemble.Get_rank.return_value = rank
            proposals = []

            def trial(config, energy):
                new = random.randint(2)
                proposals.append(new)
                random.random(rank + 1)
                return new, new - config

            self.model.trialstep.side_effect = trial
            walker = ParallelWL(
                comm, WangLandauMonteCarlo, self.model, [0], (0, 2), 2, 1.0,
                write_node=rank == 0, ensemble_comm=ensemble,
            )
            walker.run(12, 1, 1, nsubsteps_in_step=2, observer=RandomObserver())
            return proposals, walker.histogram.tolist(), random.random()

        random.seed(123)
        ensemble.bcast.side_effect = lambda state, root: states.append(state)
        expected = run_member(0)
        ensemble.bcast.side_effect = lambda state, root: states.pop(0)
        self.assertEqual(run_member(1), expected)
        self.assertEqual(states, [])
        self.assertEqual(np.loadtxt("0/obs.dat").shape[0], 12)

    def test_parallel_stop_before_first_sample(self):
        params = dict(nreplicas=2, nsteps=20, energy_window=[0, 2],
                      n_interval=2, finit=1.0)
        self.assertEqual(ParallelWLParams.from_dict(params).ffinal, 0.0)
        p = ParallelWLParams.from_dict(dict(params, ffinal=0.3))
        comm = Mock()
        comm.Get_rank.return_value = 0
        comm.Get_size.return_value = 2
        comm.allgather.side_effect = lambda local: [local, (False, [0.5])]
        parallel = ParallelWL(
            comm, WangLandauMonteCarlo, self.model, [0, 0], p.energy_window,
            p.n_interval, p.finit, ffactor=0.5, check_interval=2, ffinal=p.ffinal,
        )
        result = parallel.run(p.nsteps, sample_frequency=10, observer=ObserverBase())
        self.assertEqual(parallel.mycalc.ntrials, 5)
        np.testing.assert_allclose(result, [[np.nan], [0.5]], equal_nan=True)
        comm.allgather.side_effect = lambda local: [local, local]
        parallel.reload()
        self.assertIsNone(parallel.run(p.nsteps, sample_frequency=1))
        self.assertEqual(parallel.mycalc.ntrials, 5)


class TestWangLandauRestart(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(tmp.name)
        self.addCleanup(random.set_state, random.get_state())
        self.comm = Mock()
        self.comm.Get_rank.return_value = 0
        self.comm.Get_size.return_value = 1
        self.comm.allgather.side_effect = lambda local: [local]
        saved = self.walker()
        saved.mycalc.MCstep(3)
        saved._save_state("wl_state.pickle")
        with open("wl_state.pickle", "rb") as f:
            self.state = pickle.load(f)
        self.saved = saved

    def walker(self, window=(0, 2), bins=2):
        model = Mock(spec=Model)
        model.energy.return_value = 0.5
        model.trialstep.return_value = (None, 0.0, np.nan)
        walker = ParallelWL(
            self.comm, WangLandauMonteCarlo, model, [0] * self.comm.Get_size(),
            window, bins, 1.0,
        )
        walker.mycalc.initialize()
        return walker

    def test_reject_changed_grid_before_restoring_state(self):
        for window, bins in [((-1, 3), 2), ((-1, 1), 2), ((0, 2), 4)]:
            with self.subTest(window=window, bins=bins):
                walker = self.walker(window, bins)
                with self.assertRaisesRegex(ValueError, "energy_window|n_interval"):
                    walker.reload(subdirs=False)
                self.assertFalse(walker.Lreload)
                self.assertEqual(walker.mycalc.ntrials, 0)
                np.testing.assert_array_equal(walker.entropy, 0)

    def test_reject_energy_at_excluded_upper_bound(self):
        with open("wl_state.pickle", "wb") as f:
            pickle.dump({**self.state, "energy": 2.0}, f)
        with self.assertRaisesRegex(ValueError, "outside"):
            self.walker().reload(subdirs=False)

    def test_reject_malformed_bin_arrays(self):
        for key in ("entropy", "hist", "ever_visited"):
            with self.subTest(key=key):
                with open("wl_state.pickle", "wb") as f:
                    pickle.dump({**self.state, key: self.state[key].reshape(1, 2)}, f)
                with self.assertRaisesRegex(ValueError, key):
                    self.walker().reload(subdirs=False)

    def test_other_walker_mismatch_prevents_local_restore(self):
        self.comm.Get_size.return_value = 2
        self.comm.allgather.side_effect = lambda local: [local, "walker 1: wrong grid"]
        walker = self.walker()
        with self.assertRaisesRegex(ValueError, "walker 1"):
            walker.reload(subdirs=False)
        self.assertFalse(walker.Lreload)
        self.assertEqual(walker.mycalc.ntrials, 0)

    def test_legacy_checkpoint_needs_matching_bin_centers(self):
        self.state.pop("energy_window")
        self.state.pop("n_interval")
        with open("wl_state.pickle", "wb") as f:
            pickle.dump(self.state, f)
        with self.assertRaisesRegex(ValueError, "cannot verify"):
            self.walker().reload(subdirs=False)
        self.saved.mycalc.save_dos()
        with self.assertRaisesRegex(ValueError, "dos.dat"):
            self.walker((-1, 3)).reload(subdirs=False)
        restored = self.walker()
        restored.reload(subdirs=False)
        np.testing.assert_array_equal(restored.entropy, self.saved.entropy)


class TestWangLandauPotts(unittest.TestCase):
    def test_density_of_states(self):
        # Enumerate all 512 configurations of a periodic 3x3 two-state lattice.
        # Count each aligned bond once, independently of the Potts move code.
        spins = np.array(list(product(range(2), repeat=9))).reshape(-1, 3, 3)
        energies = -sum(
            (spins == np.roll(spins, 1, axis=axis)).sum(axis=(1, 2))
            for axis in (1, 2)
        )
        levels, counts = np.unique(energies, return_counts=True)

        self.addCleanup(random.set_state, random.get_state())
        for mode, padding in (("fixed", 0), ("adaptive", 2)):
            with self.subTest(mode=mode):
                # Only adaptive mode gets unreachable bins at both ends.
                random.seed(12345)
                emin = levels[0] - padding - 0.5
                emax = levels[-1] + padding + 0.5
                mc = WangLandauMonteCarlo(
                    Potts(),
                    finit=1.0,
                    emin=emin,
                    emax=emax,
                    n_interval=int(emax - emin),
                    config=Configuration(2, [3, 3]),
                    ffactor=0.5,
                    flatness=0.85,
                    check_interval=500,
                    coverage_mode=mode,
                )
                mc.initialize()
                mc.MCstep(30_000)

                self.assertLess(mc.fcurrent, mc.finit)
                energy, dos = read_wl_output(mc.save_dos)
                sampled = ~np.isnan(dos)
                np.testing.assert_array_equal(energy[sampled], levels)
                dos = dos[sampled]
                np.testing.assert_allclose(
                    dos / dos.sum(), counts / counts.sum(), rtol=0.15
                )
