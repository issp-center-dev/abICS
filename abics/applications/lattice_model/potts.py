from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.random

from abics.mc import Model, ObserverBase, MCAlgorithm


class Configuration:
    Q: int
    spins: np.ndarray
    energy: float
    N: int
    N_zero: int

    def __init__(self, Q: int, Ls) -> None:
        self.Q = Q
        self.spins = np.zeros(Ls, dtype=np.int64)
        self.N = self.spins.size
        self.shuffle()

    def shuffle(self) -> None:
        self.spins = numpy.random.randint(self.Q, size=self.spins.shape)
        self.calc_energy()
        self.calc_mag()

    def calc_energy(self):
        self.energy = 0.0
        for index in np.ndindex(self.spins.shape):
            spin: int = self.spins[tuple(index)]
            npara = np.count_nonzero(self.neighbor_spins(index) == spin)
            self.energy -= npara
        self.energy *= 0.5  # due to double-counting

    def calc_mag(self):
        self.N_zero = self.N - np.count_nonzero(self.spins)

    def flip_spin(self, newspin, index, denergy=None) -> None:
        if denergy is None:
            denergy = self.diff_energy(newspin, index)
        self.energy += denergy
        if self.spins[index] == 0:
            self.N_zero -= 1
        self.spins[index] = newspin
        if self.spins[index] == 0:
            self.N_zero += 1

    def diff_energy(self, newspin, index) -> float:
        oldspin = self.spins[tuple(index)]
        neighbors = self.neighbor_spins(tuple(index))
        npara_old = np.count_nonzero(neighbors == oldspin)
        npara_new = np.count_nonzero(neighbors == newspin)
        return npara_old - npara_new

    def neighbor_spins(self, index) -> np.ndarray:
        ret = np.zeros(2 * self.spins.ndim, dtype=np.int64)
        index_neighbor = np.array(index)
        for d in range(self.spins.ndim):
            index_neighbor[d] = (index[d] + 1) % self.spins.shape[d]
            ret[2 * d] = self.spins[tuple(index_neighbor)]
            index_neighbor[d] = (index[d] - 1 + self.spins.shape[d]) % self.spins.shape[
                d
            ]
            ret[2 * d + 1] = self.spins[tuple(index_neighbor)]
            index_neighbor[d] = index[d]
        return ret

    @property
    def mag(self) -> float:
        return self.N_zero / self.N - 1.0 / self.Q


@dataclass
class DConfig:
    newspin: int
    index: tuple[int, ...]


class Observer(ObserverBase):
    def __init__(
        self, comm: (None | MPI.Comm) = None, Lreload: bool = False, params: dict = {}
    ):
        super().__init__(comm, Lreload, params)
        self.names = ["energy", "magnetization"]

    def logfunc(self, calc_state: MCAlgorithm):
        config: Configuration = calc_state.config
        spins = config.spins
        N = spins.size
        N_nonzero = np.count_nonzero(spins)
        N_zero = N - N_nonzero
        mag = N_zero / N - 1.0 / config.Q
        return (calc_state.energy, mag)


def _multistep_kernel(spins, shape, Q, kT, nsteps, rng):
    """nsteps single-spin Metropolis steps on spins (flattened, C order; changed in place).

    The random numbers are drawn in the order of Potts.trialstep followed by CanonicalMonteCarlo.MCstep:
    one per lattice dimension for the site, one for the new spin value and, unless the energy decreases,
    one for the acceptance. Returns the energy change, the number of accepted steps and the change of the
    number of spins with value 0.
    """
    ndim = len(shape)
    denergy_total = 0.0
    naccepted = 0
    dN_zero = 0
    index = np.zeros(ndim, dtype=np.int64)
    for _ in range(nsteps):
        site = 0
        for d in range(ndim):
            index[d] = int(rng.random() * shape[d])
            site = site * shape[d] + index[d]
        oldspin = spins[site]
        newspin = (oldspin + 1 + int(rng.random() * (Q - 1))) % Q
        dE = 0.0
        stride = 1
        for d in range(ndim - 1, -1, -1):
            base = site - index[d] * stride
            for neighbor in ((index[d] + 1) % shape[d], (index[d] - 1 + shape[d]) % shape[d]):
                s = spins[base + neighbor * stride]
                if s == oldspin:
                    dE += 1.0
                if s == newspin:
                    dE -= 1.0
            stride *= shape[d]
        dG = dE / kT
        if dG >= 0.0:
            accepted = rng.random() <= np.exp(-dG)
        else:
            accepted = True
        if accepted:
            spins[site] = newspin
            denergy_total += dE
            naccepted += 1
            if oldspin == 0:
                dN_zero -= 1
            if newspin == 0:
                dN_zero += 1
    return denergy_total, naccepted, dN_zero


try:
    import numba

    _multistep_kernel_compiled = numba.njit(cache=True)(_multistep_kernel)
except ImportError:
    _multistep_kernel_compiled = None


class Potts(Model):
    def __init__(self, multistep: bool | str = True):
        """
        Parameters
        ----------
        multistep: bool or str
            True (default): the substeps of a Monte Carlo step are made in one call (see Model.multistep),
            with compiled code if numba is installed and in Python otherwise.
            "python": the same without numba. False: single steps through trialstep and newconfig.
            All choices give the same sequence of configurations for the same seed.
        """
        if multistep not in (True, False, "python"):
            raise ValueError('multistep must be True, False or "python"')
        if multistep:
            compiled = multistep is True and _multistep_kernel_compiled is not None
            self._kernel = _multistep_kernel_compiled if compiled else _multistep_kernel
            self.multistep = self._multistep

    def energy(self, config: Configuration) -> float:
        return config.energy

    def trialstep(self, config: Configuration, energy: float) -> tuple[DConfig, float]:
        # numpy.random.random only, so that multistep can draw the same numbers
        index: tuple[int, ...] = tuple(
            int(np.random.random() * L) for L in config.spins.shape
        )
        newspin = (
            config.spins[index] + 1 + int(np.random.random() * (config.Q - 1))
        ) % config.Q
        denergy = config.diff_energy(newspin, index)
        return DConfig(newspin, index), denergy

    def _multistep(self, config: Configuration, energy: float, kT: float, nsteps: int, rng):
        spins = np.ascontiguousarray(config.spins)
        shape = np.array(spins.shape, dtype=np.int64)
        denergy, naccepted, dN_zero = self._kernel(
            spins.reshape(-1), shape, config.Q, float(kT), int(nsteps), rng
        )
        config.spins = spins
        config.energy += denergy
        config.N_zero += dN_zero
        return config, energy + denergy, naccepted, 0

    def newconfig(self, config: Configuration, dconfig: DConfig) -> Configuration:
        config.flip_spin(dconfig.newspin, dconfig.index)
        return config
