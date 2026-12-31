# Potts model: replica exchange Monte Carlo

## What is this sample?

This sample runs the replica exchange Monte Carlo (RXMC) method of `abICS`
on the ferromagnetic $Q$-state Potts model on a hypercubic lattice,

```math
\mathcal{H} = -\sum_{\langle i j \rangle} \delta_{\sigma_i, \sigma_j},
\qquad \sigma_i = 0, 1, \dots, Q-1,
```

where the sum runs over the nearest-neighbor pairs under the periodic
boundary condition.

The model is built into `abICS` (`type = 'potts'` in `[sampling.solver]`),
so neither a first-principles code nor a machine-learning model is needed,
and runtime depends on hardware and whether Numba is installed.
It is therefore a convenient first example for learning how sampling with
`abICS` is run and analyzed.

The inputs are for $Q=2$ on the square lattice, which is equivalent to the
Ising model. The transition temperature in the thermodynamic limit is
$k_B T_c = 1/\log(1+\sqrt{2}) \simeq 1.135$, and the temperatures of the
replicas (`kTstart = 0.9` to `kTend = 1.3`) are chosen around it.

## Files

| File | Description |
|------|-------------|
| `L8/input.toml`, `L16/input.toml`, `L24/input.toml` | Inputs for the $L \times L$ lattices with $L$ = 8, 16, 24. They differ only in `L` |
| `calc_observables.py` | Calculates the thermal averages at each temperature from the output of `abicsRXsepT` |

## Prerequisites

`abICS` and an MPI implementation (see the top-level README). Nothing else
is required.

## Optional acceleration

The default `[config] multistep = true` uses Numba when available and a Python
block kernel otherwise. Set `multistep = "python"` to force the Python block
or `multistep = false` to use the individual-trial implementation.
For a fixed seed these modes give the same trajectory in the current version,
but older releases used a different random-number sequence.

## How to run

The number of MPI processes must not be smaller than the number of replicas
(`nreplicas = 8` in these inputs); otherwise `abics_sampling` stops with
`ERROR! Please run with at least as many MPI processes as the number of replicas`.

```bash
cd L8

# 1. Sampling
mpiexec -np 8 abics_sampling input.toml

# 2. Reorder the samples of each replica by temperature (creates Tseparate/)
mpiexec -np 8 abicsRXsepT input.toml

# 3. Calculate the observables at each temperature
python3 ../calc_observables.py
```

Step 2 is required before step 3: `calc_observables.py` reads
`Tseparate/<i>/energies.dat`.

If your MPI implementation refuses to start more processes than the number
of cores, reduce `nreplicas` in `input.toml` or use the corresponding option
of your MPI (for example `--oversubscribe` for Open MPI).

## Output

`abics_sampling` writes the following files to the current directory.

| File | Description |
|------|-------------|
| `energy.dat`, `magnetization.dat` | Temperature, mean, second moment, and variance (each statistic followed by its error; seven columns) |
| `logZ.dat` | Temperature, $\log[Z(T)/Z(T_{\max})]$, error, adjacent-temperature log ratio, error (five columns) |
| `kTs.npy` | Temperatures of the replicas |
| `0/`, `1/`, ... | Raw data of each replica (`obs.dat`, `acceptance_ratio.dat`, ...) |

The first row of `logZ.dat` is zero at the highest sampled temperature
($k_B T_{\max}=1.3$ here). Unlike PAMC, RXMC does not reference infinite
temperature; the PAMC conversion to absolute free energy requires a known
normalization at $T_{\max}$ before it can be applied to RXMC.

`calc_observables.py` prints one line for each temperature. The first half
of the samples is discarded as thermalization, and the errors are estimated
by the bootstrap method. The bootstrap treats samples as independent and
can underestimate uncertainty when successive samples are correlated.

| Column | Quantity |
|--------|----------|
| 1 | $k_B T$ |
| 2, 3 | Energy of the whole system $\langle E \rangle$ and its error |
| 4, 5 | Heat capacity $(\langle E^2 \rangle - \langle E \rangle^2)/T^2$ |
| 6, 7 | Order parameter $\langle m \rangle$, where $m = N_0/N - 1/Q$ and $N_0$ is the number of sites with $\sigma_i = 0$ |
| 8, 9 | $\langle m^2 \rangle$ |
| 10, 11 | Susceptibility $(\langle m^2 \rangle - \langle m \rangle^2)/T$ |
| 12, 13 | Binder ratio $\langle m^4 \rangle / \langle m^2 \rangle^2$ |

An example of the output for $L=8$ (results vary between runs):

```
# 1: T
# 2,3: e
# 4,5: spec
# 6,7: m
# 8,9: m2
# 10,11: chi
# 12,13: u
0.9 -123.85 0.14 22.58 1.89 0.193 0.013 0.2316 0.0008 0.216 0.006 1.008 0.001
...
1.3 -99.95 0.44 61.74 3.35 0.037 0.012 0.0904 0.0023 0.068 0.002 1.550 0.034
```

(the digits are truncated here). The energy rises from close to the
ground-state value $-2N = -128$ toward high temperatures, and the Binder
ratio grows from 1 (ordered phase) as the temperature crosses $T_c$.
Running the same procedure in `L16` and `L24` and plotting column 12 against
column 1 shows the curves of different sizes crossing near $T_c$; these take
longer because the cost of a Monte Carlo sweep grows with the number of sites.

## See also

- `examples/potts_pamc` for the same model with the population annealing
  Monte Carlo method.
- The Potts model page of the tutorial in the manual.
