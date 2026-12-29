# Potts model: population annealing Monte Carlo

## What is this sample?

This sample runs the population annealing Monte Carlo (PAMC) method of
`abICS` on the ferromagnetic $Q$-state Potts model,

```math
\mathcal{H} = -\sum_{\langle i j \rangle} \delta_{\sigma_i, \sigma_j},
\qquad \sigma_i = 0, 1, \dots, Q-1,
```

on the square lattice with $Q = 2$ (equivalent to the Ising model), and
compares the result with the exact solution.

In PAMC, the replicas are cooled from `kTstart` to `kTend` in `kTnum` steps
and resampled on the way. Unlike the replica exchange method
(`examples/potts`), it gives the free energy at each temperature as a
by-product.

The model is built into `abICS` (`type = 'potts'` in `[sampling.solver]`),
so no external solver is needed.

## Files

| File | Description |
|------|-------------|
| `L8/input.toml`, `L16/input.toml` | Inputs for the $L \times L$ lattices with $L$ = 8, 16 (`sampler = "PAMC"`). They differ only in `L` |
| `exact_ising.py` | Prints the exact internal energy, free energy and squared magnetization per site in the thermodynamic limit (requires SciPy) |

## Optional acceleration

The default `[config] multistep = true` uses Numba when available and a Python
block kernel otherwise. Set `multistep = "python"` to force the Python block
or `multistep = false` to use the individual-trial implementation.
For a fixed seed these modes give the same trajectory in the current version,
but older releases used a different random-number sequence.

## How to run

The number of MPI processes must not be smaller than the number of replicas
(`nreplicas = 4` in these inputs).

```bash
cd L8

# Sampling
mpiexec -np 4 abics_sampling input.toml

# Exact solution for comparison
python3 ../exact_ising.py > exact.dat
```

No post-processing tool is needed for PAMC; the averages are written by
`abics_sampling` itself.

## Output

| File | Columns |
|------|---------|
| `energy.dat` | $k_B T$, $\langle E \rangle$, error, $\langle E^2 \rangle$, error, $\langle E^2 \rangle - \langle E \rangle^2$, error |
| `magnetization.dat` | The same for the order parameter $m = N_0/N - 1/Q$ ($N_0$: number of sites with $\sigma_i = 0$) |
| `logZ.dat` | $k_B T$, $\log Z$, error, $\log (Z/Z')$ between successive temperatures, error |
| `0/`, `1/`, ... | Raw data of each replica |

The energy is that of the whole system ($N = L^2$ sites). $\log Z$ is
measured from the infinite-temperature limit: the first line of `logZ.dat`
is `inf 0.0 ...`. In contrast, RXMC (`examples/potts`) references the
highest **sampled** temperature, so its cumulative log ratio cannot be
converted using the following formula without an independent normalization.
For PAMC the free energy per site is therefore obtained as

```math
-\beta f = \frac{\log Z + N \log Q}{N}.
```

`exact_ising.py` prints `beta`, the energy per site `U`, $-\beta f$ (`logZ`)
and `m2` for the infinite system.

## Comparison with the exact solution

An example for $L = 8$ ($N = 64$) follows. The values vary from run to run.

| $k_B T$ | $(\log Z + N \log 2)/N$ | exact | $\langle E \rangle / N$ | exact |
|---------|------------|-------|-----------|-------|
| 2.0 | 1.22 | 1.259 | -1.26 | -1.279 |
| 1.0 | 1.98 | 2.026 | -1.88 | -1.873 |
| 0.5 | 3.96 | 4.000 | -2.00 | -1.999 |

The results agree with the exact values within a few percent. The remaining
difference comes from the small number of replicas (the error bars
estimated from four replicas are themselves rough) and from the finite
lattice size. Increasing `nreplicas` (and the number of MPI processes
accordingly) improves the estimates, in particular that of $\log Z$.

## See also

- `examples/potts` for the same model with the replica exchange Monte Carlo
  method.
- The Potts model page of the tutorial in the manual.
