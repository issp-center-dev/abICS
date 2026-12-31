Universal machine-learning potentials
=====================================

The example in ``examples/active_learning_umlp/`` trains an on-lattice model
for MgAl2O4 spinel from reference energies calculated with SevenNet-Omni.
Run ``abics_al`` once to generate reference data, train with ænet
and sample at eight temperatures for two cycles. ASE relaxes one structure
at a time on a GPU.
The guide also describes optional TorchSim batching and CPU execution.

Follow the `step-by-step example guide
<https://github.com/issp-center-dev/abICS/tree/develop/examples/active_learning_umlp>`_
for installation, input preparation, two active learning cycles, and interpretation
of the degree of inversion. The guide uses Python 3.12 and installs the
model packages separately from abICS.
