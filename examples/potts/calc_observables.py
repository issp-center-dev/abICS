"""
Calculate thermal averages of the Potts model at each temperature
from the result of a replica exchange Monte Carlo run.

Usage (in the directory where abics_sampling was run, e.g. L8)::

    mpiexec -np 8 abics_sampling input.toml
    mpiexec -np 8 abicsRXsepT input.toml
    python3 ../calc_observables.py

This script reads ``kTs.npy`` written by ``abics_sampling`` and
``Tseparate/<i>/energies.dat`` written by ``abicsRXsepT``, so both commands
must be run beforehand.

One line is printed for each temperature:

- column 1: temperature T
- columns 2, 3: energy of the whole system <E> and its error
- columns 4, 5: heat capacity (<E^2> - <E>^2) / T^2 and its error
- columns 6, 7: order parameter <m> and its error
- columns 8, 9: <m^2> and its error
- columns 10, 11: susceptibility (<m^2> - <m>^2) / T and its error
- columns 12, 13: Binder ratio <m^4> / <m^2>^2 and its error

The first half of the samples is discarded as thermalization, and the
errors are estimated by the bootstrap method.
"""

import os
import sys

import numpy as np


def calc(ene, ms, T: float, nbootstrap: int = 10):
    N: int = ms.size
    nskip = N//2
    e2s = ene**2
    m2s = ms**2
    m4s = m2s**2

    obs = np.zeros((nbootstrap, 6))

    for ib in range(nbootstrap):
        idx = np.random.randint(nskip, N, size=N-nskip)
        e = np.mean(ene[idx])
        e2 = np.mean(e2s[idx])
        spec = (e2 - e * e) / (T * T)
        m = np.mean(ms[idx])
        m2 = np.mean(m2s[idx])
        m4 = np.mean(m4s[idx])
        u = m4 / (m2**2)
        # chi = (m2) / T
        chi = (m2 - m * m) / T
        obs[ib, :] = [e, spec, m, m2, chi, u]
    obs_mean = np.mean(obs, axis=0)
    obs_std = np.std(obs, axis=0)
    return obs_mean, obs_std


if not os.path.isfile("kTs.npy"):
    print(
        "ERROR: kTs.npy is not found in the current directory.\n"
        "Run this script in the directory where abics_sampling was run, e.g.,\n"
        "  mpiexec -np 8 abics_sampling input.toml",
        file=sys.stderr,
    )
    sys.exit(1)
if not os.path.isdir("Tseparate"):
    print(
        "ERROR: The directory Tseparate is not found.\n"
        "Run abicsRXsepT before this script, e.g.,\n"
        "  mpiexec -np 8 abicsRXsepT input.toml",
        file=sys.stderr,
    )
    sys.exit(1)

print("# 1: T")
for i, n in enumerate(["e", "spec", "m", "m2", "chi", "u"]):
    j = i+1
    print(f"# {2*j},{2*j+1}: {n}") 

Ts = np.load("kTs.npy")
for irep, T in enumerate(Ts):
    A = np.loadtxt(os.path.join("Tseparate", str(irep), "energies.dat"))
    obs_mean, obs_std = calc(A[:, 0], A[:, 1], T)
    print(f"{T}", end="")
    for i in range(len(obs_mean)):
        print(f" {obs_mean[i]} {obs_std[i]}", end="")
    print()
