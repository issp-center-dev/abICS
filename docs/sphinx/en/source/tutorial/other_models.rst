.. _tutorial_nequip:

***********************************************
Sampling using other machine learning models
***********************************************

In abICS, in addition to the aenet, it is possible to perform sampling using 
other machine learning models such as NequIP, Allegro, MLIP-3, SevenNet, MACE, CHGNet, and Orb.
This section explains how to train and sample using each model.
Example input files for each model (``input-<model>.toml`` and the input directory for training)
are in ``examples/active_learning_qe/``.

Sampling with NequIP
----------------------------------------------

Installation of NequIP
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To use ``nequip``, you need to install NequIP.
Currently, NequIP 0.6.2 is supported.

.. note::

   The supported NequIP (< 0.7) relies on ``numpy.in1d``, which was removed in
   NumPy 2, so it requires a ``numpy<2`` environment. Because no NumPy 1.x wheels
   are available for Python 3.13, the NequIP path currently cannot be used on
   Python 3.13 (please use Python 3.12 or earlier).

Install it with the following command.

.. code-block:: bash

    $ python3 -m pip install wandb
    $ python3 -m pip install nequip==0.6.2
    $ python3 -m pip install "numpy<2"

Also, when installing abICS, you can install NequIP by specifying the [nequip] option.

.. code-block:: bash

    $ cd /path/to/abics
    $ python3 -m pip install '.[nequip]'
    $ python3 -m pip install "numpy<2"

The ``numpy<2`` constraint above is required regardless of the installation
method (the ``[nequip]`` option does not constrain the numpy version, so install
it separately).

Preparation of input files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

First, prepare input_nequip.toml and set the parameters required to run NequIP.
Below, we extract [sampling.solver] and [train] with changes from the aenet input.

.. code-block:: toml

   [sampling.solver]
   type = 'nequip'
   base_input_dir = './baseinput_nequip'
   perturb = 0.0
   ignore_species = ["O"]

   [train]
   type = 'nequip'
   base_input_dir = './nequip_train_input'
   exe_command = { train = 'nequip-train' }
   ignore_species = ["O"]
   vac_map = []
   restart = false

Also, create the NequIP input file ``input.yaml`` in the ``nequip_train_input/train`` directory.

.. code-block:: yaml

   root: results/spinel
   run_name: run
   seed: 123
   dataset_seed: 456

   # network
   AllegroBesselBasis_trainable: true
   bessel_frequency_cutoff: 4
   PolynomialCutoff_p: 6
   l_max: 1
   r_max: 8.0
   parity: o3_full
   num_layers: 2

   num_tensor_features: 16
   tensors_mixing_mode: p
   two_body_latent_mlp_latent_dimensions: [32, 64]
   two_body_latent_mlp_nonlinearity: silu
   latent_mlp_latent_dimensions: [64, 64]
   latent_mlp_nonlinearity: silu
   latent_mlp_initialization: uniform
   latent_resnet: true
   env_embed_mlp_latent_dimensions: []
   env_embed_mlp_nonlinearity: null
   env_embed_mlp_initialization: uniform
   edge_eng_mlp_latent_dimensions: [16]
   edge_eng_mlp_nonlinearity: null
   edge_eng_mlp_initialization: uniform

   model_builders:
   - allegro.model.Allegro
   - PerSpeciesRescale
   - RescaleEnergyEtc


   dataset: ase
   dataset_file_name: structure.xyz
   chemical_symbols:
   - Mg
   - Al

   # logging
   wandb: false
   # verbose: debug

   # training
   n_train: 80%
   n_val: 20%
   batch_size: 5
   train_val_split: random
   #shuffle: true
   metrics_key: validation_loss
   use_ema: true
   ema_decay: 0.99
   ema_use_num_updates: true
   max_epochs: 100
   learning_rate: 0.01
   # loss function
   loss_coeffs: total_energy


The procedure of model learning and sampling is the same as aenet.


Sampling with Allegro
----------------------------------------------

Models implemented as extensions of NequIP can be used as is by installing the extension package and setting the input file of NequIP appropriately. Allegro is one of the extension packages.

Installation of Allegro
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Install Allegro with the following command.

Currently, nequip-allegro 0.3.0 is supported.

.. code-block:: bash

   $ python3 -m pip install nequip-allegro==0.3.0
   $ python3 -m pip install "numpy<2"

.. note::

   Allegro runs on top of the same NequIP (< 0.7) stack, so like NequIP it
   requires a ``numpy<2`` environment and cannot be used on Python 3.13.

Preparation of input files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

First, prepare input_allegro.toml and set the parameters required to run Allegro.
Below, we extract ``[sampling.solver]`` and ``[train]`` with changes from the aenet input.

.. code-block:: toml

   [sampling.solver]
   type = 'allegro'
   base_input_dir = './baseinput_allegro'
   perturb = 0.0
   ignore_species = ["O"]

   [train]
   type = 'allegro'
   base_input_dir = './allegro_train_input'
   exe_command = {train = 'nequip-train'}
   ignore_species = ["O"]
   vac_map = []
   restart = false

Also, create the Allegro input file ``input.yaml`` in the ``allegro_train_input/train`` directory.

.. code-block:: yaml

   root: results/spinel
   run_name: run
   seed: 123
   dataset_seed: 456

   # network
   AllegroBesselBasis_trainable: true
   bessel_frequency_cutoff: 4
   PolynomialCutoff_p: 6
   l_max: 1
   r_max: 8.0
   parity: o3_full
   num_layers: 2

   num_tensor_features: 16
   tensors_mixing_mode: p
   two_body_latent_mlp_latent_dimensions: [32, 64]
   two_body_latent_mlp_nonlinearity: silu
   latent_mlp_latent_dimensions: [64, 64]
   latent_mlp_nonlinearity: silu
   latent_mlp_initialization: uniform
   latent_resnet: true
   env_embed_mlp_latent_dimensions: []
   env_embed_mlp_nonlinearity: null
   env_embed_mlp_initialization: uniform
   edge_eng_mlp_latent_dimensions: [16]
   edge_eng_mlp_nonlinearity: null
   edge_eng_mlp_initialization: uniform

   model_builders:
   - allegro.model.Allegro
   - PerSpeciesRescale
   - RescaleEnergyEtc


   dataset: ase
   dataset_file_name: structure.xyz
   chemical_symbols:
   - Mg
   - Al

   # logging
   wandb: false
   # verbose: debug

   # training
   n_train: 80%
   n_val: 20%
   batch_size: 5
   train_val_split: random
   #shuffle: true
   metrics_key: validation_loss
   use_ema: true
   ema_decay: 0.99
   ema_use_num_updates: true
   max_epochs: 100
   learning_rate: 0.01
   # loss function
   loss_coeffs: total_energy

The procedure of model learning and sampling is the same as aenet.


Sampling with MLIP-3
----------------------------------------------

Installation of MLIP-3
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To use ``mlip-3``, you need to install MLIP-3.

Install it with the following command.

.. code-block:: bash

    $ git clone https://gitlab.com/ashapeev/mlip-3.git
    $ cd mlip-3
    $ ./configure --no-mpi
    $ make mlp


Preparation of input files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

First, prepare ``input_mlip3.toml`` and set the parameters required to run MLIP-3.
Below, we extract ``[sampling.solver]`` and ``[train]`` with changes from the aenet input.

.. code-block:: toml
    
   [sampling.solver]
   type = 'mlip_3'
   path= '~/github/mlip-3/bin/mlp'
   base_input_dir = './baseinput'
   perturb = 0.0
   run_scheme = 'subprocess'
   ignore_species = ["O"]

   [train]
   type = 'mlip_3'
   base_input_dir = './mlip_3_train_input'
   exe_command = { train = '~/github/mlip-3/bin/mlp'}
   ignore_species = ["O"]
   vac_map = []
   restart = false

In the above, the ``path`` in ``[sampling.solver]`` and the ``exe_command`` in ``[train]``
specify the path to the MLIP-3 executable file ``mlp`` .
Please change them according to your environment.

Also, create the MLIP-3 input file ``input.almtp`` in the ``mlip_3_train_input/train`` directory.

.. code-block:: none

   MTP
   version = 1.1.0
   potential_name = MTP1m
   species_count = 3
   potential_tag =
   radial_basis_type = RBChebyshev
   min_dist = 2.3
      max_dist = 5
      radial_basis_size = 8
   radial_funcs_count = 2
   alpha_moments_count = 8
   alpha_index_basic_count = 5
   alpha_index_basic = {{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, 0, 0, 0}}
   alpha_index_times_count = 5
   alpha_index_times = {{0, 0, 1, 5}, {1, 1, 1, 6}, {2, 2, 1, 6}, {3, 3, 1, 6}, {0, 5, 1, 7}}
   alpha_scalar_moments = 5
   alpha_moment_mapping = {0, 4, 5, 6, 7}


The procedure of model learning and sampling is the same as aenet.

.. _mlip-environments:

Setting up Python for SevenNet, MACE or CHGNet
----------------------------------------------

Choose one model to start with. SevenNet 0.13.0 requires ``e3nn>=0.5.0``,
while MACE 0.3.17 requires ``e3nn==0.4.4``. Use separate Python environments
if you want to try both.

First check the MPI requirements in :doc:`../install/install`. From the root
of the abICS source tree, create an environment for your model. This example
uses Python 3.12 and SevenNet. For MACE or CHGNet, replace ``abics-sevennet``
with ``abics-mace`` or ``abics-chgnet`` in the first two commands.

.. code-block:: bash

    $ python3.12 -m venv ~/abics-sevennet
    $ source ~/abics-sevennet/bin/activate
    $ python -m pip install .

For GPU runs, install a PyTorch build compatible with your GPU and driver
before installing the model package. See the `PyTorch installation guide
<https://pytorch.org/get-started/locally/>`_ and
`previous versions <https://pytorch.org/get-started/previous-versions/>`_.
The SevenNet and MACE examples below use ``torch<2.16`` because they
depend on ``torch.jit.script``. We tested all three models with Python 3.12
and PyTorch 2.8.0.

Run the installation commands in the section for your chosen model.
Use the same environment for training and sampling. In a new shell, run
the ``source`` command again to activate it.

Sampling with SevenNet
----------------------------------------------

Installation of SevenNet
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the :ref:`environment you prepared <mlip-environments>`, install the tested
version of SevenNet and check that abICS can load the solver.
The package includes the default pretrained model, ``7net-0``.

.. code-block:: bash

    $ python -m pip install "torch<2.16" sevenn==0.13.0
    $ python -m pip check
    $ python -c "from abics.applications.latgas_abinitio_interface.sevennet import SevennetSolver"

Using a pretrained model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With SevenNet, sampling can be performed with a pretrained model,
in addition to training a model first and then sampling with it.

To use a pretrained model, set the ``[sampling.solver]`` section as follows.

.. code-block:: toml

   [sampling.solver]
   type = 'sevennet'
   perturb = 0.0

SevenNet uses ``"7net-0"`` by default. Use ``pretrained`` to select a different model.
For a multi-fidelity model, use ``modal`` to choose the reference method.
For example, add these lines to ``[sampling.solver]`` to predict PBE energies.

.. code-block:: toml

   pretrained = "7net-mf-0"
   modal = "PBE"

To predict r²SCAN energies with the same model, set ``modal = "R2SCAN"``.

The default model is ready to use. For a model that SevenNet does not ship,
such as ``7net-omat``, set ``pretrained = "7net-omat"`` and omit ``modal``.
Before submitting your job, run the following command once on the login node
in the same Python environment as your job, without ``mpiexec``.

.. code-block:: console

    $ abics_download_model sevennet 7net-omat

You can also run ``abics_download_model input.toml`` to prepare the models
selected in ``[sampling.solver]``, any ``[[observer.solver]]`` sections and,
for a pretrained reference model, ``[mlref.solver]``.
SevenNet stores models in its package directory or ``~/.cache/sevennet``.
Check that the printed path is readable on every compute node.
``abics_sampling`` and ``abics_postproc`` stop if a model is missing.
Neither command downloads models.

By default, abICS optimizes the atomic positions with the cell held fixed before evaluating the energy.
To optimize the cell shape and volume too, add ``relax_cell = true`` to ``[sampling.solver]``.
By default, BFGS has up to 500 steps (``max_steps``) to reach a force threshold of
0.02 eV/Å (``fmax``). Use ``optimizer`` and ``optimizer_options`` to change the algorithm
and its settings. To evaluate the energy at the supplied coordinates, set
``relax = false`` and keep ``perturb = 0.0`` as shown above. Omitting
``perturb`` adds a random displacement of 0.1 Å to each movable atom.
To run FIRE followed by BFGS, see the ``relaxation_stages`` example in :doc:`../inputfiles/parameter_solver`.
To run on a GPU, set ``device = 'cuda'``.

The sampling procedure is the same as for aenet.

Training a model before sampling
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To train a model before sampling, set up the ``[train]`` section and add
``use_pretrained = false`` to the ``[sampling.solver]`` section.
abICS trains SevenNet to predict the relaxed energy of each fixed lattice
configuration. The training data contain only energies, so set
``relax = false`` to skip optimization. Set ``perturb = 0.0`` to keep
the atoms on their lattice sites during sampling.

.. code-block:: toml

   [sampling.solver]
   type = 'sevennet'
   perturb = 0.0
   base_input_dir = './baseinput_sevennet'
   use_pretrained = false
   relax = false

   [train]
   type = 'sevennet'
   base_input_dir = './sevennet_train_input'
   exe_command = { train = 'sevenn' }
   vac_map = []
   restart = false

Create ``sevennet_train_input/train/input.yaml`` as shown below.
This example was tested with SevenNet 0.13.0. Set ``allow_unlabeled: true``
to read structures without force data. Set ``force_loss_weight: 0.0`` and
``is_train_stress: false`` to train on energies alone.

For sampling, abICS uses ``checkpoint_best.pth``, the model with the best
validation score in the current run. By default, SevenNet minimizes
``TotalLoss`` on the validation set. If SevenNet does not save this model
(for example, when there is no validation set), abICS warns and uses the
final epoch instead. Keep ``per_epoch: 1`` to save every epoch. If neither
checkpoint is available, abICS stops and leaves the existing model unchanged.

When fine-tuning a pretrained model, SevenNet uses the normalization
parameters stored in the checkpoint.

To train from scratch, remove the ``continue`` section under ``train``.
For on-lattice models, the energy per atom can vary very little between
configurations, especially at fixed composition. In that case, using
``scale: per_atom_energy_std`` can lead to nearly constant energy predictions.
A fixed scale such as ``scale: 0.1`` may improve training. The appropriate
value depends on the system.

.. code-block:: yaml

   model:  # model keys should be consistent except for train_* keys
       chemical_species: 'Auto'
       cutoff: 5.0
       channel: 128
       is_parity: False
       lmax: 2
       num_convolution_layer: 5
       irreps_manual:
           - "128x0e"
           - "128x0e+64x1e+32x2e"
           - "128x0e+64x1e+32x2e"
           - "128x0e+64x1e+32x2e"
           - "128x0e+64x1e+32x2e"
           - "128x0e"

       weight_nn_hidden_neurons: [64, 64]
       radial_basis:
           radial_basis_name: 'bessel'
           bessel_basis_num: 8
       cutoff_function:
           cutoff_function_name: 'XPLOR'
           cutoff_on: 4.5
       self_connection_type: 'linear'

       train_shift_scale: False   # customizable (True | False)
       train_denominator: False   # customizable (True | False)

   train:  # Customizable
       random_seed: 1
       is_train_stress: False
       epoch: 5

       optimizer: 'adam'
       optim_param:
           lr: 0.004
       scheduler: 'exponentiallr'
       scheduler_param:
           gamma: 0.99

       force_loss_weight: 0.0

       per_epoch: 1  # Save a checkpoint after every epoch

       # ['target y', 'metric']
       # Target y: TotalEnergy, Energy, Force, Stress, Stress_GPa, TotalLoss
       # Metric  : RMSE, MAE, or Loss
       error_record:
           - ['Energy', 'RMSE']
           - ['TotalLoss', 'None']

       continue:
           reset_optimizer: True
           reset_scheduler: True
           reset_epoch: True
           checkpoint: 'SevenNet-0_11July2024'

   data:  # Customizable
       batch_size: 4
       data_divide_ratio: 0.1

       scale: 0.1
       data_format_args:
           allow_unlabeled: true
           index: ':'

       # SevenNet saves checkpoint_best.pth when a validation set is available.
       load_trainset_path: ['./structure.xyz']  # Example of using ase as data_format, support multiple files and expansion(*)

The procedure of model training and sampling is the same as aenet.

Sampling with MACE
----------------------------------------------

Installation of MACE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the :ref:`environment you prepared <mlip-environments>`, install the tested
version of MACE and check that abICS can load the solver.
The package name on PyPI is ``mace-torch``.

.. code-block:: bash

    $ python -m pip install "torch<2.16" mace-torch==0.3.17
    $ python -m pip check
    $ python -c "from abics.applications.latgas_abinitio_interface.mace import MaceSolver"

Using a pretrained model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With MACE, sampling can be performed with a pretrained model,
in addition to training a model first and then sampling with it.

To use a pretrained model, set the ``[sampling.solver]`` section as follows.

.. code-block:: toml

   [sampling.solver]
   type = 'mace'
   perturb = 0.0

With mace-torch 0.3.17, the default is ``"medium-mpa-0"``. To use the small model,
add ``pretrained = "small"`` to ``[sampling.solver]``.

Before submitting your job, activate the same Python environment on the login
node and run this command once without ``mpiexec``.

.. code-block:: console

    $ abics_download_model input.toml

This prepares the models selected in ``[sampling.solver]``, any
``[[observer.solver]]`` sections and, for a pretrained reference model,
``[mlref.solver]``. If you already know the model name, you
can prepare it directly, for example with ``abics_download_model mace small``.

``abics_sampling`` and ``abics_postproc`` only read local files and stop
if the selected model is missing. MACE uses ``~/.cache/mace`` by default.
If your home directory is not shared, set ``XDG_CACHE_HOME`` to the same
shared directory during preparation and in your job. Alternatively, copy the
printed file to shared storage, set ``use_pretrained = false`` and
``checkpoint`` to its path, and omit ``pretrained``.

By default, abICS optimizes the atomic positions with the cell held fixed before evaluating the energy.
To optimize the cell shape and volume too, add ``relax_cell = true`` to ``[sampling.solver]``.
By default, BFGS has up to 500 steps (``max_steps``) to reach a force threshold of
0.02 eV/Å (``fmax``). Use ``optimizer`` and ``optimizer_options`` to change the algorithm
and its settings. To evaluate the energy at the supplied coordinates, set
``relax = false`` and keep ``perturb = 0.0`` as shown above. Omitting
``perturb`` adds a random displacement of 0.1 Å to each movable atom.
To run FIRE followed by BFGS, see the ``relaxation_stages`` example in :doc:`../inputfiles/parameter_solver`.
To run on a GPU, set ``device = 'cuda'``.

The sampling procedure is the same as for aenet.

Training a model before sampling
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To train a model before sampling, set up the ``[train]`` section and add
``use_pretrained = false`` to the ``[sampling.solver]`` section.
The example sets ``perturb = 0.0`` to keep atoms on their lattice sites
and ``relax = false`` to skip optimization during sampling.
When the training data contain energies but no forces, the forces of the trained model are not reliable,
and with ``relax = true`` (the default) the relaxation may not converge.

.. code-block:: toml

   [sampling.solver]
   type = 'mace'
   perturb = 0.0
   base_input_dir = './baseinput_mace'
   use_pretrained = false
   relax = false

   [train]
   type = 'mace'
   base_input_dir = './mace_train_input'
   exe_command = { train = 'mace_run_train' }
   vac_map = []
   restart = false

Edit ``mace_train_input/train/input.yaml`` to configure ``mace_run_train``.
The example below fine-tunes the small MACE-MP model on relaxed energies.
We tested both fine-tuning and training from scratch with ``mace-torch`` 0.3.17.

.. code-block:: yaml

   name: spinel
   foundation_model: "small"
   multiheads_finetuning: False
   E0s: estimated
   seed: 2024
   train_file: structure.xyz
   max_num_epochs: 5
   device: cpu
   energy_weight: 1.0
   forces_weight: 0.0
   stress_weight: 0.0

Setting ``multiheads_finetuning: False`` limits fine-tuning to your own data.
This avoids the extra cost of training on Materials Project data as well.

``E0s`` sets the reference energy for each element. MACE fits these values
using only the training split.

- **Fine-tuning** — With ``E0s: estimated``, MACE corrects the pretrained
  reference energies by fitting the differences between the training
  energies and the pretrained model's predictions.
- **Training from scratch** — Remove ``foundation_model`` and
  ``multiheads_finetuning``, then change ``E0s: estimated`` to ``E0s: average``.
  MACE fits the reference energies directly to the training energies.

At fixed composition, the data determine only the combined reference
energy for that composition. The individual values are not unique.
Keep ``use_pretrained = false`` in both cases so that abICS samples with
the model you trained.

Five epochs are enough to check the workflow. Before sampling, check the
accuracy of energy differences on held-out structures and adjust the training
settings as needed. See the MACE documentation for other training options.

The procedure of model training and sampling is the same as aenet.

Sampling with Orb
----------------------------------------------

Install ``orb-models`` in the abICS environment with Python 3.10 or later.
The following example evaluates single-point energies with Orb v3.

.. code-block:: bash

    $ python -m pip install orb-models==0.5.5

.. code-block:: toml

    [sampling.solver]
    type = "orb"
    pretrained = "orb-v3-conservative-20-omat"
    device = "cpu"
    relax = false
    perturb = 0.0

Run ``abics_download_model input.toml`` once on the login node. All ranks
must see the same cache (set ``CACHED_PATH_CACHE_ROOT`` to a shared directory
before download and sampling). For GPU inference, set ``device = "cuda"``.
Set ``relax = true`` to optimize positions and optionally ``relax_cell = true``
to optimize the lattice.

Use a periodic Orb v2 or v3 OMAT/MPA model name from the installed package.
For local weights matching the default architecture, omit ``pretrained``,
set ``use_pretrained = false`` and specify ``checkpoint = "path/to/model.ckpt"``.

Sampling with CHGNet
----------------------------------------------

Installation of CHGNet
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the :ref:`environment you prepared <mlip-environments>`, install the tested
version of CHGNet and check that abICS can load the solver.
The package includes the default pretrained model.

.. code-block:: bash

    $ python -m pip install chgnet==0.4.2
    $ python -m pip check
    $ python -c "from abics.applications.latgas_abinitio_interface.chgnet import CHGNetSolver"

Using a pretrained model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With CHGNet, sampling can be performed with a pretrained model,
in addition to training a model first and then sampling with it.

To use a pretrained model, set the ``[sampling.solver]`` section as follows.

.. code-block:: toml

   [sampling.solver]
   type = 'chgnet'
   perturb = 0.0

This uses the default model from ``CHGNet.load()``. To select the model fine-tuned
on r²SCAN data, add ``pretrained = "r2scan"`` to ``[sampling.solver]``.
CHGNet includes these models. To check the installed file, run
``abics_download_model input.toml`` or ``abics_download_model chgnet r2scan``.
No download is needed.

By default, abICS optimizes the atomic positions with the cell held fixed before evaluating the energy.
To optimize the cell shape and volume too, add ``relax_cell = true`` to ``[sampling.solver]``.
By default, BFGS has up to 500 steps (``max_steps``) to reach a force threshold of
0.02 eV/Å (``fmax``). Use ``optimizer`` and ``optimizer_options`` to change the algorithm
and its settings. To evaluate the energy at the supplied coordinates, set
``relax = false`` and keep ``perturb = 0.0`` as shown above. Omitting
``perturb`` adds a random displacement of 0.1 Å to each movable atom.
To run FIRE followed by BFGS, see the ``relaxation_stages`` example in :doc:`../inputfiles/parameter_solver`.
To run on a GPU, set ``device = 'cuda'``.

The sampling procedure is the same as for aenet.

Training a model before sampling
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To train a model before sampling, set up the ``[train]`` section and add
``use_pretrained = false`` to the ``[sampling.solver]`` section.
The example sets ``perturb = 0.0`` to keep atoms on their lattice sites
and ``relax = false`` to skip optimization during sampling.
When the training data contain energies but no forces, the forces of the trained model are not reliable,
and with ``relax = true`` (the default) the relaxation may not converge.

.. code-block:: toml

   [sampling.solver]
   type = 'chgnet'
   perturb = 0.0
   base_input_dir = './baseinput_chgnet'
   use_pretrained = false
   relax = false

   [train]
   type = 'chgnet'
   base_input_dir = './chgnet_train_input'
   exe_command = { train = '' }
   vac_map = []
   restart = false

CHGNet is trained inside abICS rather than by an external command, so the value of ``exe_command`` is not used
(the ``exe_command`` key itself is still required).

Also, create the CHGNet input file ``input.yaml`` in the ``chgnet_train_input/train`` directory.

.. code-block:: yaml

   finetuning : False
   # fit_atomref : True
   batch_size : 4
   train_ratio : 0.9
   val_ratio : 0.05
   learning_rate : 0.004
   epochs : 100
   model_params:
     atom_fea_dim : 8
     bond_fea_dim : 8
     angle_fea_dim : 8
     num_radial : 9
     num_angular : 9
     num_conv : 2
     atom_conv_hidden_dim : 4
     bond_conv_hidden_dim : 4
     mlp_hidden_dims :
       - 16
       - 16
     atom_graph_cutoff : 7.5
     bond_graph_cutoff : 6.0

This input file sets the parameters for training CHGNet; its format is defined by abICS.
The parameters are as follows.

- finetuning : whether to fine-tune the pretrained model. Default: True
- ``fit_atomref`` controls whether abICS fits elemental reference energies before training. It defaults to ``True`` for training from scratch and ``False`` for fine-tuning.
- batch_size : batch size. Default: 4
- train_ratio : fraction of the data used for training. Default: 0.9
- val_ratio : fraction of the data used for validation. Default: 0.05
- learning_rate : learning rate. Default: 0.01
- epochs : number of epochs. Default: 5
- model_params : used as the CHGNet model parameters when finetuning is False. See https://chgnet.lbl.gov/api#class-chgnet for the parameters.

abICS trains CHGNet on energies alone. With ``fit_atomref: True``, it first fits
the elemental reference energies (AtomRef) using only the training split.

- When training from scratch (``finetuning: False``), abICS fits AtomRef to the
  energy per atom using each element's atomic fraction.
- When fine-tuning (``finetuning: True``), abICS runs the pretrained model once
  on the training structures. It fits a correction to the difference between
  the target and predicted energies per atom and adds it to the pretrained AtomRef.

.. note::

   **Residual fitting during fine-tuning is experimental.** We have not seen
   an improvement in prediction accuracy so far. In our fixed-composition
   MgAl₂O₄ benchmark with Orb reference energies, fitting the correction increased
   the error in energy differences on held-out structures. For fine-tuning,
   we recommend keeping the default (``fit_atomref: False``) unless you verify
   an improvement on your own data.

Leave ``fit_atomref`` commented out to use the default for the chosen training
mode. Setting it to ``False`` keeps CHGNet's initial reference energies.
AtomRef stays fixed during neural network training and its contribution is
included in the saved model's predictions.

The training log reports the rank of the composition matrix when fitting AtomRef.
At fixed composition the rank is one, so only the average reference energy for
that composition is determined. For grand-canonical sampling, include the
intended composition changes in the training data and check energy differences
for those moves on separate structures.

The procedure of model training and sampling is the same as aenet.
