.. highlight:: none

[sampling.solver], [mlref.solver] section
----------------------------------------------------

These sections specify the parameters of solvers, which calculate the energy of a configuration (e.g., atomic positions).
``sampling.solver`` is used while Monte Carlo sampling, and ``mlref.solver`` is used for generating training dataset of a machine learning model.

- Machine learning potentials

   - SevenNet, MACE, CHGNet and Orb can calculate reference energies directly.
     Use ``[mlref] exec_mode = "integrated"`` and omit ``path`` and ``base_input_dir``.
     The sampling model and the reference model can be different.

- Ab initio solvers

   - Solvers for calculating DFT energy from atomic position.

   - Indeed, abICS uses an external DFT solver package such as VASP.

      - Parameters of the DFT solver such as convergence criteria are specified by using input files of the solver.

      - Solver specific notes (e.g., input filename) are described in :ref:`solver_specific_notes`.

   - Configurations (atomic positions, atomic species, etc.) are specified by the ``[config]`` section.

- Potts model solver

   - A solver for calculating the energy :math:`E = -\sum_{ij} \delta_{\sigma_i, \sigma_j} \quad (\sigma_i = 0, 1, \dots, Q-1)` of a spin configuration on a hyper cubic lattice (:math:`\{\sigma_i\}`, :math:`\sigma_i = 0, 1, \dots, Q-1`).

   - The dimension and lengths of a hyper cubic lattice :math:`L`, and the local degree of freedom of a spin :math:`Q` are specified in the ``[config]`` section.

   - This solver is for the purpose of testing of algorithms and tutorials.

This section specifies solver parameters such as solver type (VASP, QE, ...), path to solver, directory with solver-specific input file(s).
An example is shown as follows:

  :: 
  
    [sampling.solver]
    type = 'vasp'
    path = './vasp'
    base_input_dir = './baseinput'
    perturb = 0.1
    run_scheme = 'mpi_spawn_ready'

Input Format
^^^^^^^^^^^^
Keywords and their values are specified by a keyword and its value in the form ``keyword = value``.
Comments can also be entered by adding # (Subsequent characters are ignored).

Keywords
^^^^^^^^^^

-  ``type``

   **Format :** str

   **Description :**
   The solver type (``OpenMX, QE, VASP, aenet, aenetPyLammps, nequip, allegro, mlip_3, sevennet, mace, chgnet, orb, potts``).
   When ``potts``, the following parameters are not used.

-  ``path``

   **Format :** str

   **Description :**
   The path to the solver.

-  ``base_input_dir``

   **Format :** str or list of str

   **Description :**
   The path to the base input file.
   If multiple calculations are set up in the form of a list, each calculation using each input is performed in turn. For the second and subsequent calculations, the structure from the last step of the previous calculation is used as the initial coordinates, and the energy from the last calculation is used. For example, it is possible to perform a fast structural optimization in the first input file at the expense of accuracy, and then perform the structural optimization in the second and later input files with a higher accuracy setting. Or, in the case of grid vector relaxation, one can run the same input multiple times to reset the computational mesh based on a set plane-wave cutoff.

-  ``perturb``

   **Format :** float or ``false``

   **Description :**
   Before calling the solver, abICS displaces each movable atom in a random
   direction by the specified distance in Å (default ``0.1``). Fixed Cartesian
   components stay unchanged. This can help a relaxation escape a
   high-symmetry saddle point. Set ``perturb = 0.0`` or ``perturb = false``
   to disable the displacement.

   For SevenNet, MACE, CHGNet, and Orb, ``relax = false`` skips optimization but
   leaves this initial displacement enabled by default. Repeated evaluations
   of the same configuration can then give different energies.

-  ``ignore_species``

   **Format :** list

   **Description :**
   Specify atomic species to "ignore" in neural network models such as ``aenet``. For those that always have an occupancy of 1, it is computationally more efficient to ignore their presence when training and evaluating neural network models.

  
-  ``use_pretrained`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** bool

   **Description :**
   By default (``true``), the solver loads a pretrained model by name.
   Set this to ``false`` to read a local model from ``checkpoint`` or ``base_input_dir``.

-  ``pretrained`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** str

   **Description :**
   Model name to use with ``use_pretrained = true``. Available names depend on the
   installed package version. Specify a name to make the choice explicit.

   Run ``abics_download_model input.toml`` once before starting the job.
   Sampling, postprocessing and reference jobs load their own models from the
   package or local cache. They never download missing models.

   - SevenNet defaults to ``"7net-0"``. Multi-fidelity models also require ``modal``.
   - MACE uses the package default, e.g. ``"medium-mpa-0"`` in 0.3.17. To select a size, set
     ``pretrained = "small"``.
   - CHGNet uses the default of ``CHGNet.load()``. Examples include ``"0.3.0"`` and ``"r2scan"``.
   - Orb defaults to ``"orb-v3-conservative-20-omat"``. Local checkpoints must match this architecture.

-  ``modal`` (Only for ``type = "sevennet"``)

   **Format :** str

   **Description :**
   Select the fidelity of a multi-fidelity SevenNet model by its exact label.
   For example, ``"7net-mf-0"`` accepts ``"PBE"`` or ``"R2SCAN"``.
   This also works with local checkpoints. Omit it for single-fidelity models.

-  ``checkpoint`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** str

   **Description :**
   Path to a local model file in the selected solver's format. Set ``use_pretrained = false``
   and omit ``pretrained``. Relative paths start in the directory where you launch abICS.

   .. code-block:: toml

      [sampling.solver]
      type = "mace"
      use_pretrained = false
      checkpoint = "./models/my_model.model"

   In ``[mlref.solver]``, ``use_pretrained = false`` requires an explicit ``checkpoint``.
   In ``[sampling.solver]``, omit ``checkpoint`` to use the latest model from
   ``abics_train`` or multiple input directories. Each solver reads the current
   model in its own ``base_input_dir``. The filenames are ``deployed.pth`` (SevenNet),
   ``deployed.model`` (MACE), ``deployed.pth.tar`` (CHGNet), and ``deployed.ckpt`` (Orb).

-  ``relax`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** bool

   **Description :**
   By default (``true``), the solver optimizes atomic positions before energy evaluation.
   The ``relaxation`` flags in ``config.base_structure`` and ``config.defect_structure.groups``
   specify which Cartesian components can move. For example, with a fixed cell,
   ``[true, false, true]`` allows motion along x and z while keeping y fixed.
   Set ``relax = false`` to skip both atomic and cell relaxation.
   To evaluate the energy at the input coordinates, also set ``perturb = 0.0``.

-  ``relax_cell`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** bool

   **Description :**
   By default (``false``), the cell stays fixed. Set ``relax_cell = true`` to optimize
   the cell shape and volume along with the atomic positions. This requires a model
   that can calculate stress. The solver ignores this option when ``relax = false``.

   If any atomic coordinate is fixed, abICS warns and continues the cell relaxation.
   Fully fixed atoms retain their fractional coordinates as the cell deforms,
   so their Cartesian positions can change. This also affects partially fixed atoms.
   Keep ``relax_cell = false`` to preserve fixed Cartesian coordinates.

-  ``fmax`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** float

   **Description :**
   The maximum force must fall below this threshold (default 0.02 eV/Å).
   With ``relax_cell = true``, this also applies to the cell forces derived from stress.
   Used only when ``relax = true``.

-  ``max_steps`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** positive integer

   **Description :**
   Maximum number of steps per optimizer run (default 500).
   If the final stage fails to converge, abICS stops sampling or marks
   that reference calculation as failed. It never uses the unconverged energy.
   This limit is independent of the number of Monte Carlo steps.

-  ``optimizer`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** str

   **Description :**
   ASE optimizer for relaxation. Choose ``"BFGS"`` (default), ``"LBFGS"``, or ``"FIRE"``.

-  ``optimizer_options`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** TOML table

   **Description :**
   Optional settings for the selected ASE optimizer. Unspecified options use ASE defaults.
   All values must be positive. The solver ignores the optimizer settings and
   ``max_steps`` when ``relax = false``.

   - ``BFGS`` accepts ``maxstep`` and ``alpha``.
   - ``LBFGS`` also accepts ``memory`` (integer) and ``damping``.
   - ``FIRE`` accepts ``maxstep``, ``dt`` (initial time step), and ``dtmax`` (maximum time step).

   For example, the following settings allow up to 500 FIRE steps per structure.
   Here ``maxstep`` limits the step length in Å, while ``max_steps`` limits the number of steps.

   .. code-block:: toml

      [sampling.solver]
      type = "sevennet"
      relax = true
      fmax = 0.02
      max_steps = 500
      optimizer = "FIRE"
      optimizer_options = { maxstep = 0.1, dt = 0.05 }

-  ``relaxation_stages`` (SevenNet, MACE, CHGNet, and Orb)

   **Format :** nonempty array of TOML tables

   **Description :**
   To relax each configuration in several stages, add one
   ``[[sampling.solver.relaxation_stages]]`` table per stage, in execution order.
   Use ``[[mlref.solver.relaxation_stages]]`` for reference calculations.
   The example below uses FIRE to reduce large initial forces, then BFGS to
   refine the structure. Both stages optimize the atomic positions and cell.

   .. code-block:: toml

      [sampling.solver]
      type = "sevennet"
      relax = true
      relax_cell = true

      [[sampling.solver.relaxation_stages]]
      optimizer = "FIRE"
      fmax = 0.2
      max_steps = 200

      [[sampling.solver.relaxation_stages]]
      optimizer = "BFGS"
      fmax = 0.04
      max_steps = 1000

   BFGS starts from the positions and cell reached by FIRE, even if FIRE takes
   all 200 steps without converging. Each stage starts a fresh optimizer and
   reuses the same model, constraints, and ``relax_cell`` setting.
   Only the final stage must converge. Calculator errors stop the run at any stage.

   Put all shared settings before the first stage. When using stages, specify
   ``optimizer``, ``fmax``, ``max_steps``, and ``optimizer_options`` only inside
   the stage tables. Each stage uses the single-stage defaults for omitted
   settings. For example, to change the initial FIRE time step, add
   ``optimizer_options = { dt = 0.05 }`` to the first stage.

   Omit the stage tables to use the single-stage settings in the solver section.
   Setting ``relax = false`` skips all stages.

-  ``device`` (Only for ``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"``)

   **Format :** str

   **Description :**
   Device on which the model is evaluated (e.g. ``"cpu"``, ``"cuda"``). The default value is "cpu".

-  ``accelerator`` (Only for ``type = "sevennet"`` and ``"mace"``)

   **Format :** str (default: ``"none"``)

   **Description :**
   Choose the GPU kernels separately in ``[sampling.solver]``, each
   ``[[observer.solver]]``, and ``[mlref.solver]``. The same option works
   with ASE and with TorchSim reference batches.

   - ``"none"`` uses the standard kernels.
   - ``"cueq"`` uses cuEquivariance with SevenNet or MACE.
   - ``"oeq"`` (OpenEquivariance) and ``"flash"`` (FlashTP) require SevenNet.

   To enable an accelerator, install the corresponding package and set
   ``device = "cuda"`` in the same solver section. For example, to run
   SevenNet with FlashTP during sampling, use

   .. code-block:: toml

      [sampling.solver]
      type = "sevennet"
      device = "cuda"
      accelerator = "flash"
      relax = false
      perturb = 0.0

   If you omit ``accelerator``, abICS uses the standard kernels unless you set
   ``SEVENNET_ENABLE_CUEQ=1``, ``SEVENNET_ENABLE_OEQ=1``, or ``SEVENNET_ENABLE_FLASH=1``
   for SevenNet. These variables affect every SevenNet solver in the process.
   Unset them to choose different accelerators per solver. Conflicting settings
   or an unavailable accelerator stop the calculation.

-  ``run_scheme``

   **Format :** str

   **Description :**
   Way to invoke the solver program.
   For details, please see :ref:`solver_specific_notes`

-  ``parallel_level`` (Only for ``type = "QE"``)

   **Format :** dict

   **Description :** 
   How to split parallel cpu resources, i.e., `Parallelization levels <https://www.quantum-espresso.org/Doc/user_guide/node18.html>`_ .
   Key names are long-form command-line options (without the leading hyphen), that is, ``nimage``, ``npools``, ``nband``, ``ntg``, and ``ndiag``.
   Values are the number of parallelization.
   Only the specified elements will be passed to ``pw.x`` as command-line options.

-  ``function`` (Only for ``type = "user"``)

   **Format :** str

   **Description :** 
   Specify a user-defined solver function.

   - The solver function must take a ``pymatgen.core.Structure`` object as an argument and return a ``float`` value.
   - When ``.`` is included, it is assumed that the function is defined in a module, and the module will be automatically imported.

      - For example, if ``function = "mypackage.mymodule.myfunction"`` is specified, ``mypackage.mymodule`` is imported and ``myfunction`` is called.
      - The package is searched from the current directory as well as from the directories specified by the ``PYTHONPATH`` environment variable.
