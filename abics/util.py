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

import os
import pickle
import time
from itertools import groupby

import numpy as np
from numpy.typing import DTypeLike

from .exception import InputError


def read_vector(v: str | list[float] | np.ndarray, *, dtype: DTypeLike = np.float64) -> np.ndarray:
    return read_tensor(v, rank=1, dtype=dtype)


def read_matrix(v: str | list[float] | np.ndarray, *, dtype: DTypeLike = np.float64) -> np.ndarray:
    return read_tensor(v, rank=2, dtype=dtype)


def read_tensor(
    v: str | list[float] | list[list] | np.ndarray, *, rank: int = 2, dtype: DTypeLike = np.float64
) -> np.ndarray:
    """
    Read tensor

    Parameters
    ----------
    v: str or list or np.ndarray
        tensor

    dtype: type
        type of elements, default: np.float64

    Returns
    -------
    v: numpy array
        tensor
    """

    def parse(x, dtype):
        if dtype == bool:
            if isinstance(x, str):
                xx = x.lower()
                if xx == "t" or xx == "true":
                    return True
                if xx == "f" or xx == "false":
                    return False
                n = int(x)
                return bool(n)
        else:
            return dtype(x)

    if isinstance(v, str):
        if rank == 1:
            ret = []
            lines = list(filter(lambda l: bool(l.strip()), v.splitlines()))
            n = len(lines)
            if n > 1:
                ret = [parse(x, dtype) for x in lines]
            else:
                ret = [parse(x, dtype) for x in lines[0].split()]
            return np.array(ret)
        elif rank == 2:
            ret = []
            m0 = -1
            for line in v.splitlines():
                try:
                    row = [parse(x, dtype) for x in line.strip().split()]
                except ValueError as e:
                    raise InputError(str(e))

                if not row:
                    continue
                m = len(row)
                if m0 == -1:
                    m0 = m
                if m != m0:
                    raise InputError("Dimension mismatch in {}".format(v))
                ret.append(row)
            if not ret:
                return np.zeros((0, 0), dtype=dtype)
            return np.array(ret, dtype=dtype)
        else:
            raise InputError("read_tensor(rank>2) requires list-type argument")
    elif isinstance(v, list):
        if rank == 1:
            return np.array(v, dtype=dtype)
        if not isinstance(v[0], list):
            raise InputError("")
        m0 = -1
        ret = []
        for vv in v:
            child = read_tensor(vv, rank=rank - 1, dtype=dtype)
            m = child.shape[0]
            if m0 < 0:
                m0 = m
            if m != m0:
                raise InputError("Dimension mismatch in {}".format(v))
            ret.append(child)
        return np.array(ret, dtype=dtype)
    else:
        return np.array(v, dtype=dtype)


def expand_path(path, basedir):
    """
    Expand path (absolute path)

    Parameters
    ----------
    path: str
        path

    basedir: str
        path to base directory

    Returns
    -------
    path: str
        path combined basedir with path (absolute path)
    """
    path = os.path.expanduser(path)
    path = os.path.expandvars(path)
    if not path.startswith("/"):
        path = os.path.join(basedir, path)
    return path


def expand_cmd_path(path):
    path = os.path.expanduser(path)
    path = os.path.expandvars(path)
    if path.startswith("./"):
        path = os.path.join(os.getcwd(), path)
    return path


def pickle_dump(data, filename):
    with open(filename, "wb") as f:
        pickle.dump(data, f)


def pickle_load(filename):
    with open(filename, "rb") as f:
        return pickle.load(f)


def numpy_save(data, filename, allow_pickle=False):
    with open(filename, "wb") as f:
        np.save(f, data, allow_pickle)


def numpy_load(filename):
    with open(filename, "rb") as f:
        return np.load(f)


# all_equal function by kennytm
# CC-BY-SA 4.0 https://stackoverflow.com/a/3844832
def all_equal(iterable):
    g = groupby(iterable)
    return next(g, True) and not next(g, False)


MPI_LAUNCHER_VARIABLES = (
    "OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "PMI_RANK", "PMIX_RANK",
    "MPI_LOCALNRANKS", "MV2_COMM_WORLD_SIZE",
)


def mpi_launcher_environment() -> dict[str, str]:
    """Return only the MPI rank and size variables present in this process."""
    return {name: os.environ[name] for name in MPI_LAUNCHER_VARIABLES if name in os.environ}


def launched_by_mpi() -> bool:
    """Detect an MPI launcher, even for one rank, without initializing MPI."""
    return bool(mpi_launcher_environment())


def exists_on_all_nodes(comm, path, check_interval=1, max_wait=30):
    """check ``path`` file is visible from all procs"""

    counter = 0
    while True:
        exists = os.path.exists(path)
        exists_gather = comm.allgather(exists)
        # make sure all procs return same result
        if all_equal(exists_gather):
            break
        counter += 1
        if counter == max_wait:
            raise TimeoutError(
                "File system has been out of sync as seen from each process"
                " for {} seconds. Aborting.".format(check_interval * max_wait)
            )
        if comm.Get_rank() == 0:
            print(
                "File system seems to be out of sync as seen from each process."
                " Waiting for sync. (Don't worry, this happens often on network file systems)"
            )
        time.sleep(check_interval)
    return exists_gather[0]


def makedirs_on_all_nodes(comm, path, exist_ok=False):
    """Create a shared directory on rank 0 and check visibility on every rank.

    All ranks in ``comm`` must call this function with the same path. Creation
    errors are reported as RuntimeError on every rank. If visibility remains
    inconsistent, exists_on_all_nodes raises TimeoutError.
    """
    error = None
    if comm.Get_rank() == 0:
        try:
            os.makedirs(path, exist_ok=exist_ok)
        except Exception as exc:
            # Broadcast text so even exceptions that cannot be pickled reach all ranks.
            error = f"{type(exc).__name__}: {exc}"

    error = comm.bcast(error, root=0)
    if error is not None:
        raise RuntimeError(f"Cannot create directory {path}: {error}")
    if not exists_on_all_nodes(comm, path):
        raise RuntimeError(f"Directory is not visible: {path}")


_GLOBAL_RNG = None


def global_rng() -> np.random.Generator:
    """A numpy Generator that draws from the global state of numpy.random.

    The Generator and the legacy functions (numpy.random.random, numpy.random.seed, ...) share one state:
    numbers drawn through either advance it, seeding with numpy.random.seed acts on both, and the state saved
    with numpy.random.get_state covers both. The Generator can be passed to code compiled with numba.
    """
    global _GLOBAL_RNG
    if _GLOBAL_RNG is None:
        if hasattr(np.random, "get_bit_generator"):       # numpy >= 1.24
            bitgen = np.random.get_bit_generator()
        else:
            bitgen = np.random.mtrand._rand._bit_generator
        _GLOBAL_RNG = np.random.Generator(bitgen)
    return _GLOBAL_RNG
