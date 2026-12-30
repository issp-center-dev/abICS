# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# abICS wrapper for CHGNet
# Yusuke Konishi (Academeia Co., Ltd.) 2025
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

"""
Energy evaluation and structural relaxation with CHGNet.
"""

from __future__ import annotations

import os.path
from collections import namedtuple
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor
from chgnet.model.model import CHGNet
from chgnet.model import CHGNetCalculator

from .base_solver import SolverBase, register_solver
from .params import ALParams, DFTParams
from .util import relax_ase_atoms

class CHGNetSolver(SolverBase):
    """
    Evaluate a structure with a pretrained or locally trained CHGNet model.

    Attributes
    ----------
    path_to_solver : callable
        Python function used to evaluate the energy.
    input : CHGNetSolver.Input
        Model, structure and relaxation settings.
    output : CHGNetSolver.Output
        Energy and corresponding structure.
    """

    def __init__(
        self, ignore_species, use_pretrained, relax, fmax, device,
        relax_cell=False, max_steps=500, optimizer="BFGS", optimizer_options=None,
        pretrained=None, checkpoint=None, relaxation_stages=None,
    ):
        """
        Initialize the solver.

        """

        super(CHGNetSolver, self).__init__("")
        self.path_to_solver = self.calculate_energy
        self.input = CHGNetSolver.Input(
            ignore_species, use_pretrained, relax, fmax, device,
            relax_cell=relax_cell, max_steps=max_steps,
            optimizer=optimizer, optimizer_options=optimizer_options,
            relaxation_stages=relaxation_stages,
            pretrained=pretrained, checkpoint=checkpoint,
        )
        self.output = CHGNetSolver.Output()

    def name(self):
        return "chgnet"

    def calculate_energy(self, fi, output_dir):
        st = self.input.st

        if self.input.relax:
            atoms = AseAtomsAdaptor.get_atoms(st)
            atoms.calc = self.input.calculator
            st = relax_ase_atoms(atoms, self.input, self.name())
            ene = atoms.get_potential_energy()
            st.add_site_property("magmom", atoms.get_magnetic_moments().tolist())
        else:
            model = self.input.calculator
            factor = len(st) if model.is_intensive else 1
            ene = float(model.predict_structure(st, task="e")["e"] * factor)

        self.output.st = st
        self.output.ene = ene

    class Input(object):
        """
        Prepare the CHGNet model and input structure.

        Attributes
        ----------
        st : pymatgen.Structure
            Structure after removing any excluded species.
        """

        st: Structure

        def __init__(
            self,
            ignore_species=None,
            use_pretrained=True,
            relax=True,
            fmax=0.02,
            device="cpu",
            relax_cell=False,
            max_steps=500,
            optimizer="BFGS",
            optimizer_options=None,
            pretrained=None,
            checkpoint=None,
            relaxation_stages=None,
        ):
            self.ignore_species = ignore_species
            self.use_pretrained = use_pretrained
            self.relax = relax
            self.relax_cell = relax_cell
            self.relaxation_stages = relaxation_stages
            self.fmax = fmax
            self.max_steps = max_steps
            self.optimizer = optimizer
            self.optimizer_options = {} if optimizer_options is None else optimizer_options
            self.device = device
            self.pretrained = pretrained
            self.checkpoint = checkpoint

        def from_directory(self, base_input_dir):
            """
            Load the selected model or checkpoint.

            Parameters
            ----------
            base_input_dir : str
                Directory containing the deployed model when no checkpoint path is given.
            """
            self.base_input_dir = base_input_dir
            if self.use_pretrained:
                options = {"model_name": self.pretrained} if self.pretrained is not None else {}
                model = CHGNet.load(use_device=self.device, **options)
            else:
                model_file = self.checkpoint or os.path.join(base_input_dir, "deployed.pth.tar")
                model = CHGNet.from_file(model_file).to(self.device)
            if self.relax:
                # StructOptimizer discards the convergence flag returned by ASE.
                self.calculator = CHGNetCalculator(model=model, use_device=self.device)
            else:
                self.calculator = model

        def update_info_by_structure(self, structure):
            """
            Copy the structure and remove any species excluded from the model.

            Parameters
            ----------
            structure : pymatgen.Structure
                Atomic structure
            """
            self.st = structure.copy()
            if self.ignore_species is not None:
                self.st.remove_species(self.ignore_species)

        def update_info_from_files(self, workdir, rerun):
            """
            Do nothing
            """
            pass

        def write_input(self, output_dir):
            """
            Prepare the working directory, copying base inputs if needed.

            Parameters
            ----------
            output_dir : str
                Path to working directory.
            """
            if self.use_pretrained or self.checkpoint is not None:
                os.makedirs(output_dir, exist_ok=True)
            elif not os.path.exists(output_dir):
                import shutil

                shutil.copytree(self.base_input_dir, output_dir)

            # self.st.to("POSCAR", os.path.join(output_dir, "structure.vasp"))

        def cl_args(self, nprocs, nthreads, workdir):
            """
            Return the arguments for the Python solver function.

            Parameters
            ----------
            nprocs : int
                The number of processes.
            nthreads : int
                The number of threads.
            workdir : str
                Path to the working directory.

            Returns
            -------
            args : list[str]
                Working directory passed to the solver.
            """
            return [workdir]

    class Output(object):
        """
        Output manager.
        """

        def __init__(self):
            pass

        def get_results(self, workdir):
            """
            Return the energy and the structure at which it was evaluated.

            Parameters
            ----------
            workdir : str
                Path to the working directory.

            Returns
            -------
            phys : named_tuple("energy", "structure")
                Total energy in eV and structure with coordinates in Å.
            """
            Phys = namedtuple("PhysVaules", ("energy", "structure"))
            return Phys(self.ene, self.st)

    def solver_run_schemes(self):
        return ("function",)

    @classmethod
    def create(cls, params: ALParams | DFTParams):
        return cls(
            params.ignore_species, params.use_pretrained, params.relax,
            params.fmax, params.device,
            relax_cell=params.relax_cell, max_steps=params.max_steps,
            optimizer=params.optimizer, optimizer_options=params.optimizer_options,
            relaxation_stages=params.relaxation_stages,
            pretrained=params.pretrained, checkpoint=params.checkpoint,
        )
