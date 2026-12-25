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

from typing import Any, Callable, Optional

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
from abics.sampling.mc import MCAlgorithm

import logging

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





class WangLandauMonteCarlo(MCAlgorithm):
    def __init__(
        self,
        model: Model,
        finit: float,
        emin: float,
        emax: float,
        n_interval: int,
        config,
        ffactor: float = 0.9,
        flatness: float = 0.8,
        check_interval: int = 1000,
        ffinal: float = 0.0,
        coverage_mode: str = "fixed",
    ):
        super().__init__()

        if emin >= emax:
            raise ValueError("emin must be smaller than emax")
        if finit <= 0.0:
            raise ValueError("finit must be positive")
        if not np.isfinite(ffinal) or ffinal < 0.0:
            raise ValueError("ffinal must be finite and non-negative")
        if ffinal > 0.0 and ffinal >= finit:
            raise ValueError("ffinal must be smaller than finit")
        if not 0.0 < ffactor < 1.0:
            raise ValueError("ffactor must be between zero and one")
        if not 0.0 < flatness <= 1.0:
            raise ValueError("flatness must be in (0, 1]")
        if check_interval < 1:
            raise ValueError("check_interval must be positive")
        if n_interval < 2:
            raise ValueError("n_interval must be at least 2")
        if coverage_mode not in ("fixed", "adaptive"):
            raise ValueError("coverage_mode must be 'fixed' or 'adaptive'")

        self.model = model
        self.config = config
        self.emin = float(emin)
        self.emax = float(emax)
        self.n_interval = int(n_interval)
        self.bin_width = (self.emax - self.emin) / self.n_interval
        self.energies = self.emin + (
            np.arange(self.n_interval) + 0.5
        ) * self.bin_width

        self.finit = float(finit)
        self.fcurrent = float(finit)
        self.ffinal = float(ffinal)
        self.ffactor = float(ffactor)
        self.flatness = float(flatness)
        self.check_interval = int(check_interval)
        self.coverage_mode = coverage_mode
        self._steps_since_check = 0

        self.hist = np.zeros(self.n_interval, dtype=np.int64)
        self.entropy = np.zeros(self.n_interval, dtype=np.float64)
        # bins ever visited across the whole run; unlike self.hist, never reset
        self._ever_visited = np.zeros(self.n_interval, dtype=bool)
        self.obs_save = []
        self.sync_random_state: Optional[Callable[[], None]] = None

        logger.info("Wang Landau: finit = %s", self.finit)
        logger.info("Wang Landau: ffinal = %s", self.ffinal)
        logger.info("Wang Landau: emin = %s", self.emin)
        logger.info("Wang Landau: emax = %s", self.emax)
        logger.info("Wang Landau: n_interval = %s", self.n_interval)
        logger.info("Wang Landau: coverage_mode = %s", self.coverage_mode)

    def initialize(self) -> None:
        self.energy = self.model.energy(self.config)
        if self._energy_index(self.energy) is None:
            raise ValueError(
                f"Initial energy {self.energy} is outside "
                f"[{self.emin}, {self.emax})"
            )

    def finished(self) -> bool:
        return self.ffinal > 0.0 and self.fcurrent <= self.ffinal

    def _energy_index(self, energy: float) -> Optional[int]:
        if energy < self.emin or energy >= self.emax:
            return None
        index = int((energy - self.emin) / self.bin_width)
        return min(index, self.n_interval - 1)

    def _record_visit(self, index: int) -> None:
        if not self._ever_visited[index]:
            # Wüst and Landau, J. Chem. Phys. 137, 064903 (2012), Sec. II A.
            # Start a newly discovered bin on the scale of the existing log DOS.
            if self._ever_visited.any():
                self.entropy[index] = self.entropy[self._ever_visited].min()
            self._ever_visited[index] = True
            self.hist.fill(0)
            self._steps_since_check = 0

        self.hist[index] += 1
        self.entropy[index] += self.fcurrent
        self._steps_since_check += 1
        if self._steps_since_check >= self.check_interval:
            self._check_flatness()
            self._steps_since_check = 0

    def _check_flatness(self) -> None:
        # Both modes allow gaps, but every discovered bin must be revisited.
        visited_hist = self.hist[self._ever_visited]
        if visited_hist.size < 2 or np.any(visited_hist == 0):
            return
        if self.coverage_mode == "fixed" and (
            self.hist[0] == 0 or self.hist[-1] == 0
        ):
            return

        histogram_flatness = visited_hist.min() / visited_hist.mean()
        if histogram_flatness >= self.flatness:
            logger.info(
                "Histogram is sufficiently flat: %.3f",
                histogram_flatness,
            )
            self.fcurrent *= self.ffactor
            self.hist.fill(0)

    def MCstep(self, nsubsteps_in_step: int = 1):
        # The writer may have drawn random numbers in an observer.
        if self.sync_random_state is not None:
            self.sync_random_state()
        for _ in range(nsubsteps_in_step):
            if self.finished():
                break
            current_index = self._energy_index(self.energy)
            if current_index is None:
                raise ValueError(
                    f"Current energy {self.energy} is outside "
                    f"[{self.emin}, {self.emax})"
                )

            dconfig, dE, *opt = self.model.trialstep(self.config, self.energy)
            # Ensemble solvers can consume different random numbers, e.g.
            # when perturbing positions. All members must agree on acceptance.
            if self.sync_random_state is not None:
                self.sync_random_state()
            # Optional log proposal ratio log(Q(reverse) / Q(forward)).
            dW = opt[0] if opt else 0.0
            accepted = False
            if np.isnan(dW):
                # No move was proposed. Count a visit to the current bin below.
                self.nfail += 1
            else:
                proposed_energy = self.energy + dE
                proposed_index = self._energy_index(proposed_energy)
                if proposed_index is not None:
                    log_probability = (
                        self.entropy[current_index]
                        - self.entropy[proposed_index]
                        + dW
                    )
                    accepted = np.log(rand.random()) < min(0.0, log_probability)

            if accepted:
                self.config = self.model.newconfig(self.config, dconfig)
                self.energy = proposed_energy
                visited_index = proposed_index
                self.naccepted += 1
            else:
                visited_index = current_index

            self._record_visit(visited_index)
            self.ntrials += 1

            logger.debug(
                "MCstep: %s", "accepted" if accepted else "rejected"
            )

    def save_entropy(self, filename: str = "entropy.dat"):
        entropy = np.where(self._ever_visited, self.entropy, np.nan)
        np.savetxt(
            filename,
            np.column_stack((self.energies, entropy)),
            header="Energy Entropy",
        )

    def save_dos(self, filename: str = "dos.dat"):
        # Unvisited bins may be physical gaps or states yet to be discovered.
        dos = np.full_like(self.entropy, np.nan)
        sampled = self.entropy[self._ever_visited]
        if sampled.size:
            dos[self._ever_visited] = np.exp(sampled - sampled.max())
        np.savetxt(
            filename,
            np.column_stack((self.energies, dos)),
            header="Energy DOS",
        )

    def run(
        self,
        nsteps: int,
        sample_frequency: int = verylargeint,
        print_frequency: int = verylargeint,
        nsubsteps_in_step: int = 1,
        observer: ObserverBase = ObserverBase(),
        save_obs: bool = False,
    ):
        logger.info("WangLandauMonteCarlo: run")
        result = None
        # A reloaded walker may already satisfy the requested threshold.
        if not self.finished():
            result = super().run(
                nsteps,
                sample_frequency,
                print_frequency,
                nsubsteps_in_step,
                observer,
                save_obs,
            )
        logger.info(
            "Wang Landau: %s after %d total trials (fcurrent = %s)",
            "reached ffinal" if self.finished() else "reached nsteps",
            self.ntrials,
            self.fcurrent,
        )
        self.save_dos()
        self.save_entropy()
        return result

    def parameters(self):
        return [self.fcurrent]

    def param_names(self):
        return ["Modification factor"]


def write_obs_header(output, calc_state: MCAlgorithm, observer: ObserverBase):
    output.write("# $1: step\n")
    i = 2
    for name in calc_state.param_names():
        output.write(f"# ${i}: {name}\n")
        i+=1
    for name in observer.obs_names():
        output.write(f"# ${i}: {name}\n")
        i+=1


