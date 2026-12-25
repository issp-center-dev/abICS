from __future__ import annotations

import logging
import os
import pickle

from mpi4py import MPI

import numpy as np
import numpy.random as rand

from abics.model import Model
from abics.observer import ObserverBase
from abics.sampling.mc import verylargeint
from abics.sampling.wl import WangLandauMonteCarlo
from abics.util import pickle_dump, pickle_load

logger = logging.getLogger("main")


class ParallelWL:
    """Run independent Wang-Landau walkers on MPI ranks.

    Each rank of comm identifies a walker. When multiple solver processes
    share a walker, only the one with write_node=True runs the observer and
    writes the walker's files. Walkers keep independent density estimates.
    """

    comm: MPI.Comm
    rank: int
    procs: int
    model: Model
    mycalc: WangLandauMonteCarlo
    energy_window: tuple[float, float]
    write_node: bool
    Lreload: bool

    def __init__(
        self,
        comm,
        MCalgo: type[WangLandauMonteCarlo],
        model: Model,
        configs,
        energy_window: tuple[float, float],
        n_interval: int,
        finit: float,
        ffactor: float = 0.9,
        flatness: float = 0.8,
        check_interval: int = 1000,
        write_node: bool = True,
        coverage_mode: str = "fixed",
        ffinal: float = 0.0,
        ensemble_comm: MPI.Comm | None = None,
    ):
        self.comm = comm
        self.rank = comm.Get_rank()
        self.procs = comm.Get_size()
        self.model = model
        self.write_node = write_node
        self.Lreload = False

        if len(configs) != self.procs:
            raise ValueError("configs must contain one configuration per MPI rank")
        if n_interval < 2:
            raise ValueError("n_interval must be at least 2")

        if len(energy_window) != 2:
            raise ValueError("energy_window must contain (emin, emax)")
        emin, emax = map(float, energy_window)
        if emin >= emax:
            raise ValueError("energy_window must have emin < emax")
        self.energy_window = (emin, emax)
        self.mycalc = MCalgo(
            model,
            finit,
            emin,
            emax,
            n_interval,
            configs[self.rank],
            ffactor=ffactor,
            flatness=flatness,
            check_interval=check_interval,
            coverage_mode=coverage_mode,
            ffinal=ffinal,
        )
        self.ensemble_comm = ensemble_comm
        if ensemble_comm is not None and ensemble_comm.Get_size() > 1:
            if write_node != (ensemble_comm.Get_rank() == 0):
                raise ValueError("Only ensemble rank 0 should have write_node=True")
            self.mycalc.sync_random_state = self._sync_random_state

    def _sync_random_state(self) -> None:
        state = rand.get_state() if self.write_node else None
        state = self.ensemble_comm.bcast(state, root=0)
        if not self.write_node:
            rand.set_state(state)

    @property
    def entropy(self):
        return self.mycalc.entropy

    @property
    def histogram(self):
        return self.mycalc.hist

    def _validate_restart(self, state: dict, state_dir: str) -> None:
        bins = self.mycalc.n_interval
        if "energy_window" not in state and "n_interval" not in state:
            # Older checkpoints stored the bin centers only in the text output.
            verified = False
            for name in ("entropy.dat", "dos.dat"):
                path = os.path.join(state_dir, name)
                if os.path.isfile(path):
                    centers = np.loadtxt(path, usecols=0)
                    if not np.array_equal(centers, self.mycalc.energies):
                        raise ValueError(f"energy grid differs from {path}")
                    verified = True
            if not verified:
                raise ValueError(
                    "cannot verify legacy energy grid without the original "
                    "entropy.dat or dos.dat"
                )
        elif (
            state.get("energy_window") != self.energy_window
            or state.get("n_interval") != bins
        ):
            raise ValueError(
                f"saved energy_window={state.get('energy_window')}, "
                f"n_interval={state.get('n_interval')} differ from "
                f"requested energy_window={self.energy_window}, n_interval={bins}"
            )

        for key in ("entropy", "hist", "ever_visited"):
            shape = np.shape(state[key])
            if shape != (bins,):
                raise ValueError(f"expected {key} with shape ({bins},), got {shape}")
        emin, emax = self.energy_window
        if not emin <= state["energy"] < emax:
            raise ValueError(
                f"saved energy {state['energy']} is outside [{emin}, {emax})"
            )
        saved_mode = state.get("coverage_mode", self.mycalc.coverage_mode)
        if saved_mode != self.mycalc.coverage_mode:
            raise ValueError("coverage_mode differs from the saved Wang-Landau run")

    def reload(self, subdirs: bool = True) -> None:
        """Collectively validate the checkpoints before restoring any walker."""
        state_dir = str(self.rank) if subdirs else "."
        error = None
        try:
            state = pickle_load(os.path.join(state_dir, "wl_state.pickle"))
            self._validate_restart(state, state_dir)
        except (
            OSError, EOFError, pickle.UnpicklingError, KeyError, TypeError, ValueError
        ) as exc:
            error = f"walker {self.rank}: {exc}"

        # No walker should resume and overwrite output if another grid is invalid.
        errors = [msg for msg in self.comm.allgather(error) if msg]
        if errors:
            raise ValueError("Cannot restart Wang-Landau sampling: " + "; ".join(errors))

        self.mycalc.config = state["config"]
        self.mycalc.energy = state["energy"]
        self.mycalc.entropy = state["entropy"]
        self.mycalc.hist = state["hist"]
        self.mycalc._ever_visited = state["ever_visited"]
        self.mycalc.fcurrent = state["fcurrent"]
        self.mycalc.naccepted = state["naccepted"]
        self.mycalc.ntrials = state["ntrials"]
        self.mycalc.nfail = state.get("nfail", 0)
        self.mycalc._steps_since_check = state["steps_since_check"]
        rand.set_state(state["random_state"])
        self.Lreload = True

    def _save_state(self, filename: str) -> None:
        state = {
            "energy_window": self.energy_window,
            "n_interval": self.mycalc.n_interval,
            "config": self.mycalc.config,
            "energy": self.mycalc.energy,
            "entropy": self.mycalc.entropy,
            "hist": self.mycalc.hist,
            "ever_visited": self.mycalc._ever_visited,
            "coverage_mode": self.mycalc.coverage_mode,
            "fcurrent": self.mycalc.fcurrent,
            "naccepted": self.mycalc.naccepted,
            "ntrials": self.mycalc.ntrials,
            "nfail": self.mycalc.nfail,
            "steps_since_check": self.mycalc._steps_since_check,
            "random_state": rand.get_state(),
        }
        pickle_dump(state, filename)

    def run(
        self,
        nsteps: int,
        sample_frequency: int = verylargeint,
        print_frequency: int = verylargeint,
        nsubsteps_in_step: int = 1,
        observer: ObserverBase = ObserverBase(),
        subdirs: bool = True,
    ):
        """Run one Wang-Landau walker per MPI rank.

        Writers return one row of averages per walker, with NaN rows for
        walkers that stopped before sampling. Other ensemble members and
        writers without any samples across walkers return None.
        """
        if subdirs:
            os.makedirs(str(self.rank), exist_ok=True)
            os.chdir(str(self.rank))

        observables = None
        if self.write_node:
            observables = self.mycalc.run(
                nsteps,
                sample_frequency=sample_frequency,
                print_frequency=print_frequency,
                nsubsteps_in_step=nsubsteps_in_step,
                observer=observer,
            )
            pickle_dump(self.mycalc.config, "config.pickle")
            self._save_state("wl_state.pickle")
        elif not self.mycalc.finished():
            # Match the writer's solver calls, including partial final steps.
            self.mycalc.initialize()
            for _ in range(nsteps):
                self.mycalc.MCstep(nsubsteps_in_step)
                if self.mycalc.finished():
                    break

        if self.mycalc.sync_random_state is not None:
            # Include the final observation in the state used for continuation.
            self._sync_random_state()

        if subdirs:
            os.chdir("../")

        # Every walker participates even if it stopped before its first sample.
        results = self.comm.allgather((self.mycalc.finished(), observables))
        finished, rows = zip(*results)
        if self.write_node and self.rank == 0 and self.mycalc.ffinal > 0:
            logger.info(
                "Wang Landau: %d of %d walkers reached ffinal",
                sum(finished), self.procs,
            )
        sample = next((row for row in rows if row is not None), None)
        if sample is None:
            return None

        obs_buffer = np.full((self.procs, np.size(sample)), np.nan)
        for rank, row in enumerate(rows):
            if row is not None:
                obs_buffer[rank] = np.asarray(row, dtype=float).ravel()
        return obs_buffer
