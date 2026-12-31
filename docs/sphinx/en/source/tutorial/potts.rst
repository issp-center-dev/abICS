.. _sec_tutorial_potts:

****************************************
Getting started with the Potts model
****************************************

This section explains how to run and analyze a sampling calculation of abICS
by using the Potts model, which is built into abICS.
Neither a first-principles code nor a machine learning model is needed, and
the runtime depends on the hardware and whether Numba is installed.
It is recommended to try this section first to check the installation and to
get used to the workflow before proceeding to the following sections.

The input files are provided in ``examples/potts`` (replica exchange Monte Carlo method)
and ``examples/potts_pamc`` (population annealing Monte Carlo method).

Model
-------------------------

The ferromagnetic :math:`Q`-state Potts model on a hypercubic lattice is defined by

.. math::

   \mathcal{H} = -\sum_{\langle i j \rangle} \delta_{\sigma_i, \sigma_j},
   \qquad \sigma_i = 0, 1, \dots, Q-1,

where the sum runs over the nearest-neighbor pairs under the periodic boundary condition.
In the examples, :math:`Q=2` on the square lattice is used, which is equivalent to the Ising model.
In the thermodynamic limit, it shows a phase transition at
:math:`k_B T_c = 1/\log(1+\sqrt{2}) \simeq 1.135`.

As the order parameter, abICS records :math:`m = N_0/N - 1/Q`, where :math:`N` is the number of sites
and :math:`N_0` is the number of sites with :math:`\sigma_i = 0`.

Replica exchange Monte Carlo method
--------------------------------------

Input file
~~~~~~~~~~~~~~~~~~~~~~~~~

The input file ``examples/potts/L8/input.toml`` for the :math:`8 \times 8` lattice is as follows.

.. code-block:: toml

   [sampling]
   nreplicas = 8
   nprocs_per_replica = 1
   kTstart = 0.9
   kTend = 1.3
   nsteps = 8192 # Number of steps for sampling
   RXtrial_frequency = 64
   sample_frequency = 8
   print_frequency = 1
   reload = false

   [sampling.solver]
   type = 'potts'

   [config]
   Q = 2
   L = [8,8]

- ``[sampling]`` section specifies the parameters of the Monte Carlo sampling.
  Eight replicas (``nreplicas``) are prepared at the temperatures between ``kTstart`` and ``kTend``.
  Each replica performs ``nsteps`` Monte Carlo steps; an exchange of the temperatures is tried
  every ``RXtrial_frequency`` steps and the observables are recorded every ``sample_frequency`` steps.
  The sampler is the replica exchange Monte Carlo method (``sampler = "RXMC"``) by default.

- ``[sampling.solver]`` section specifies the solver that calculates the energy.
  ``type = 'potts'`` selects the built-in Potts model.

- ``[config]`` section specifies the model: the number of states ``Q`` and the lattice size ``L``.

The optional ``[config] multistep`` key defaults to ``true``. With Numba installed,
one sweep is compiled; without it the Python kernel is used.
Use ``multistep = "python"`` to force the Python block implementation, or
``multistep = false`` for individual trial steps. The same seed gives the same
trajectory across these modes in the current implementation, but not in older releases
that used a different random-number sequence.

See :doc:`../inputfiles/index` for details.
The directories ``L16`` and ``L24`` contain the inputs that differ only in ``L``.

Running the calculation
~~~~~~~~~~~~~~~~~~~~~~~~~

Move to the directory and run ``abics_sampling``.
The number of MPI processes must not be smaller than the number of replicas.

.. code-block:: bash

   $ cd examples/potts/L8
   $ mpiexec -np 8 abics_sampling input.toml

.. note::

   If the number of MPI processes is smaller than ``nreplicas``, the program stops with the message
   ``ERROR! Please run with at least as many MPI processes as the number of replicas``.
   If your MPI implementation refuses to start more processes than the number of cores,
   reduce ``nreplicas`` or use the corresponding option of your MPI
   (for example ``--oversubscribe`` for Open MPI).

The following files are created in the current directory.

- ``energy.dat``, ``magnetization.dat``

  The seven columns are the temperature, the mean, second moment, and variance, each statistic followed by its error.

- ``logZ.dat``

  The five columns are the temperature, the cumulative log ratio :math:`\log[Z(T)/Z(T_{\max})]`
  and its error, and the log ratio between adjacent temperatures and its error.
  The first row is zero at the highest sampled temperature (:math:`k_B T_{\max}=1.3` here).
  Unlike PAMC, RXMC does not use infinite temperature as the reference; the PAMC formula
  for absolute free energy below cannot be applied to this RXMC output without knowing :math:`Z(T_{\max})`.

- ``kTs.npy``

  The temperatures of the replicas.

- ``0``, ``1``, ...

  The directories of the replicas, which hold the raw data such as ``obs.dat`` and ``acceptance_ratio.dat``.

Analyzing the result
~~~~~~~~~~~~~~~~~~~~~~~~~

In the replica exchange method, each replica moves among the temperatures during the run.
``abicsRXsepT`` reorders the samples by temperature and stores them in the ``Tseparate`` directory.
Use the same number of processes as for ``abics_sampling``.

.. code-block:: bash

   $ mpiexec -np 8 abicsRXsepT input.toml

Then, the script ``examples/potts/calc_observables.py`` calculates the thermal averages at each temperature
from ``Tseparate/<i>/energies.dat``.

.. code-block:: bash

   $ python3 ../calc_observables.py

.. note::

   ``calc_observables.py`` requires ``abicsRXsepT`` to be run beforehand.
   When ``Tseparate`` is not found, it shows a message and stops.

One line is printed for each temperature (the digits are truncated here; results vary between runs):

.. code-block:: none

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

The columns are the temperature, and the following quantities each followed by its error:
the energy of the whole system :math:`\langle E \rangle`,
the heat capacity :math:`(\langle E^2 \rangle - \langle E \rangle^2)/T^2`,
the order parameter :math:`\langle m \rangle`,
:math:`\langle m^2 \rangle`,
the susceptibility :math:`(\langle m^2 \rangle - \langle m \rangle^2)/T`,
and the Binder ratio :math:`\langle m^4 \rangle/\langle m^2 \rangle^2`.
The first half of the samples is discarded as thermalization, and the errors are estimated by the bootstrap method.
The bootstrap treats samples as independent and can underestimate uncertainty when successive samples are correlated.

The energy rises from close to the ground-state value :math:`-2N = -128` toward high temperatures,
and the Binder ratio grows from 1 (ordered phase) as the temperature crosses :math:`T_c`.
By repeating the same procedure in ``L16`` and ``L24``, the size dependence can be examined.

Population annealing Monte Carlo method
-----------------------------------------

In the population annealing Monte Carlo (PAMC) method, the replicas are cooled step by step from a high temperature
and resampled on the way. It gives the free energy at each temperature as a by-product.

Input file
~~~~~~~~~~~~~~~~~~~~~~~~~

The input file ``examples/potts_pamc/L8/input.toml`` is as follows.

.. code-block:: toml

   [sampling]
   sampler = "PAMC"
   nreplicas = 4
   nprocs_per_replica = 1
   kTstart = 2.0
   kTend = 0.5
   kTnum = 16
   nsteps = 16384
   resample_frequency = 4
   sample_frequency = 128
   print_frequency = 1
   reload = false

   [sampling.solver]
   type = 'potts'

   [config]
   Q = 2
   L = [8, 8]

The differences from the replica exchange method are in the ``[sampling]`` section:
``sampler = "PAMC"`` selects the method, and the temperature is lowered from ``kTstart`` to ``kTend``
through ``kTnum`` temperature points.
``resample_frequency`` specifies how often (in units of the temperature points) the replicas are resampled.

Running the calculation
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ cd examples/potts_pamc/L8
   $ mpiexec -np 4 abics_sampling input.toml

The number of MPI processes must not be smaller than ``nreplicas`` in this case, too.
No post-processing tool is needed; the following files are written by ``abics_sampling``.

- ``energy.dat``

  The temperature, :math:`\langle E \rangle`, :math:`\langle E^2 \rangle`, and
  :math:`\langle E^2 \rangle - \langle E \rangle^2`, each followed by its error.

- ``magnetization.dat``

  The same for the order parameter :math:`m`.

- ``logZ.dat``

  The temperature, :math:`\log Z` and its error, and :math:`\log (Z/Z')` between the successive temperatures and its error.

Comparison with the exact solution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:math:`\log Z` in ``logZ.dat`` is measured from the infinite-temperature limit
(the first line of the file is ``inf 0.0 ...``).
The free energy per site is therefore obtained as

.. math::

   -\beta f = \frac{\log Z + N \log Q}{N}.

The script ``examples/potts_pamc/exact_ising.py`` (SciPy is required) prints the exact values of
the energy per site, :math:`-\beta f`, and the squared magnetization in the thermodynamic limit
as functions of :math:`\beta`.

.. code-block:: bash

   $ python3 ../exact_ising.py > exact.dat

An example of the comparison for :math:`L=8` (:math:`N=64`) is shown below. The values vary from run to run.

.. csv-table::
   :header: ":math:`k_B T`", ":math:`(\log Z + N \log 2)/N`", "exact", ":math:`\langle E \rangle/N`", "exact"
   :widths: 10, 20, 10, 15, 10

   2.0, 1.22, 1.259, -1.26, -1.279
   1.0, 1.98, 2.026, -1.88, -1.873
   0.5, 3.96, 4.000, -2.00, -1.999

The results agree with the exact values within a few percent.
The remaining difference comes from the small number of replicas and from the finite lattice size.
Increasing ``nreplicas`` (and the number of MPI processes accordingly) improves the estimates,
in particular that of :math:`\log Z`.
