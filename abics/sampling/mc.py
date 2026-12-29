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

from __future__ import annotations

from typing import Any, Optional

from abc import ABCMeta, abstractmethod

# import SFMT_cython.sfmt_random as sfmt_random
# from multiprocessing import Process, Queue, Pool, TimeoutError
import os
import sys
import numpy as np
import numpy.random as rand

from abics import __version__
from abics.observer import ObserverBase
from abics.model import Model

import logging

from abics.util import global_rng
logger = logging.getLogger("main")

verylargeint = sys.maxsize


def binning(x, nlevels: int):
    """

    Parameters
    ----------
    x: list
        Coordinates
    nlevels: int
        Number to determine the number of measurements

    Returns
    -------
    error_estimate: list
        error estimation
    """
    error_estimate = []
    x = np.array(x, dtype=np.float64)
    # assert 2**nlevels*10 < len(x)
    throwout = len(x) % (2**nlevels)
    if throwout != 0:
        # The number of measurements must be divisible by 2**nlevels
        # If not, throw out initial measurements
        x = x[throwout:]
    error_estimate.append(np.sqrt(np.var(x, ddof=1) / len(x)))
    for lvl in range(1, nlevels + 1):
        x_tmp = x
        x = (x_tmp[0::2] + x_tmp[1::2]) / 2.0
        error_estimate.append(np.sqrt(np.var(x, ddof=1) / len(x)))
    return error_estimate


class MCAlgorithm(metaclass=ABCMeta):

    model: Model
    config: Optional[Any]
    obs_save: list[np.ndarray]
    kT: float
    naccepted: int
    ntrials: int
    nfail: int

    @abstractmethod
    def __init__(self, *args):
        self.naccepted = 0
        self.ntrials = 0
        self.nfail = 0

    @abstractmethod
    def MCstep(self, nsubstep_in_step: int = 1) -> None:
        """perform one MC step"""
        ...

    @abstractmethod
    def parameters(self) -> list:
        """returns parameters (e.g., temperature)"""
        ...

    @abstractmethod
    def param_names(self) -> list:
        """returns names of parameters (e.g., temperature)"""
        ...

    def _trial_energy(self, dconfig: Any, dE: float) -> float:
        """Use the model's trial energy when available to avoid roundoff."""
        energy = getattr(dconfig, "trial_energy", None)
        return self.energy + dE if energy is None else energy

    def run(
        self,
        nsteps: int,
        sample_frequency: int = verylargeint,
        print_frequency: int = verylargeint,
        nsubsteps_in_step: int = 1,
        observer: ObserverBase = ObserverBase(),
        save_obs: bool = False,
    ):
        """

        Parameters
        ----------
        nsteps: int
            The number of Monte Carlo steps for running.
        sample_frequency: int
            The number of Monte Carlo steps for observation of physical quantities.
        print_frequency: int
            The number of Monte Carlo steps for saving physical quantities.
        nsubsteps_in_step: int
            The number of Monte Carlo substeps in one MC step
        observer: observer object
        save_obs: boolean

        Returns
        -------
        observables: list
        """

        nsample = 0
        self.energy = self.model.energy(self.config)

        output = open("obs.dat", "a")
        nobs = 0
        with open(os.devnull, "w") as f:
            o = observer.observe(self, f)
            nobs = np.atleast_1d(o).flatten().size
        observables = np.zeros(nobs)
        for i in range(1, nsteps + 1):
            self.MCstep(nsubsteps_in_step)
            sys.stdout.flush()
            if i % sample_frequency == 0:
                obs_step = observer.observe(self, output, i % print_frequency == 0)
                observables += np.atleast_1d(obs_step).flatten()
                nsample += 1
                if save_obs:
                    self.obs_save.append(obs_step)
        output.close()

        logger.info("MCAlgorithm: acceptance = {}".format(self.naccepted/self.ntrials))
        logger.info("MCAlgorithm: ntrials = {}, naccepted = {}, nfail = {}".format(
            self.ntrials, self.naccepted, self.nfail))

        if save_obs:
            np.save(open("obs_save.npy", "wb"), np.array(self.obs_save))
        if nsample > 0:
            observables /= nsample
            obs_info = observer.obs_info(self)
            return obs_info.decode(observables)
        else:
            return None


class CanonicalMonteCarlo(MCAlgorithm):
    def __init__(self, model: Model, kT: float, config):
        """

        Parameters
        ----------
        model: Model
        kT: float
            Temperature
        config: config object
            Configuration
        """
        super().__init__()
        self.model = model
        self.config = config
        self.kT = kT
        self.obs_save = []

        logger.info("CanonicalMonteCarlo: parameters")
        logger.info("  kT = {}".format(self.kT))


    # @profile
    def MCstep(self, nsubsteps_in_step: int = 1):
        # A model may provide multistep() to make all substeps itself
        # (see Model.multistep); the loop below is then not used.
        multistep = getattr(self.model, "multistep", None)
        if multistep is not None:
            self.config, self.energy, naccepted, nfail = multistep(
                self.config, self.energy, self.kT, nsubsteps_in_step, global_rng()
            )
            self.naccepted += naccepted
            self.nfail += nfail
            self.ntrials += nsubsteps_in_step
            logger.debug("MCstep: multistep: {} substeps, {} accepted, {} failed".format(
                nsubsteps_in_step, naccepted, nfail))
            return

        for istep in range(nsubsteps_in_step):
            # trialstep may return (dconfig, dE) or (dconfig, dE, dW)
            # where dW is the log of the proposal weight ratio.
            # dW = NaN means that no move could be proposed;
            # such a trial is counted in nfail and never accepted.
            dconfig, dE, *opt = self.model.trialstep(self.config, self.energy)
            dW = opt[0] if len(opt) > 0 else 0.0

            if np.isnan(dW):
                dG = float("nan")
                accepted = False
                self.nfail += 1
            else:
                dG = dE/self.kT - dW

                if dG >= 0.0:
                    accept_probability = np.exp(-dG)
                    trial_rand = rand.random()
                    accepted = trial_rand <= accept_probability
                else:
                    accepted = True

            if accepted:
                trial_energy = self._trial_energy(dconfig, dE)
                self.config = self.model.newconfig(self.config, dconfig)
                self.energy = trial_energy
                self.naccepted += 1

            self.ntrials += 1

            logger.debug("MCstep: dE/kT = {:e}".format(dE/self.kT))
            logger.debug("MCstep: dG    = {:e}".format(dG))
            if dG >= 0.0:
                logger.debug("MCstep: prob  = {}".format(accept_probability))
                logger.debug("MCstep: rand  = {}".format(trial_rand))
            logger.debug("MCstep: {}".format("accepted" if accepted else "rejected"))

    def parameters(self):
        return [self.kT]

    def param_names(self):
        return ["Temperature"]


class WeightedCanonicalMonteCarlo(CanonicalMonteCarlo):
    """Kept for backward compatibility; CanonicalMonteCarlo handles dW itself."""

    def __init__(self, model: Model, kT: float, config):
        super().__init__(model, kT, config)

class RandomSampling(CanonicalMonteCarlo):
    def MCstep(self, nsubsteps_in_step: int = 1):
        if self.config is None:
            raise RuntimeError("config is not set")
        self.config.shuffle()
        self.energy = self.model.energy(self.config)
        self.ntrials += 1
        self.naccepted += 1


def write_obs_header(output, calc_state: MCAlgorithm, observer: ObserverBase):
    output.write("# $1: step\n")
    i = 2
    for name in calc_state.param_names():
        output.write(f"# ${i}: {name}\n")
        i+=1
    for name in observer.obs_names():
        output.write(f"# ${i}: {name}\n")
        i+=1


def write_acceptance_ratio(filename: str, Ts, ntrials, naccepted, nfail):
    """
    Write the acceptance ratio and the trial counts for each temperature.

    Columns: temperature, acceptance ratio (naccepted / ntrials),
    ntrials, naccepted, nfail. nfail is the number of trials for which
    no move could be proposed; they are included in ntrials and never accepted.
    """
    with open(filename, "w") as f:
        f.write("# $1: temperature\n")
        f.write("# $2: acceptance ratio (naccepted / ntrials)\n")
        f.write("# $3: ntrials\n")
        f.write("# $4: naccepted\n")
        f.write("# $5: nfail (trials with no move to propose)\n")
        for T, trial, acc, fail in zip(Ts, ntrials, naccepted, nfail):
            ratio = acc / trial if trial > 0 else float("nan")
            f.write(f"{T} {ratio} {trial} {acc} {fail}\n")
