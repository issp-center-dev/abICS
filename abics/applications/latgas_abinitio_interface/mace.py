# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# abICS wrapper of Mace
# Masashi Noda, Yusuke Konishi (Academeia Co., Ltd.) 2025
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
energy calculator using mace python interface
"""

from __future__ import annotations

import os.path
from collections import namedtuple
from pymatgen.core import Structure
from ase import Atoms
from mace.calculators import mace_mp, MACECalculator

from .base_solver import SolverBase, register_solver
from .params import ALParams, DFTParams
from .util import relax_ase_atoms


class MaceSolver(SolverBase):
    """
    Nequip solver

    Attributes
    ----------
    path_to_solver : str
        Path to the solver
    input : NequipSolver.Input
        Input manager
    output : NequipSolver.Output
        Output manager
    """

    def __init__(
        self, ignore_species, use_pretrained, relax, fmax, device,
        relax_cell=False, max_steps=500, optimizer="BFGS", optimizer_options=None,
        pretrained=None, checkpoint=None, relaxation_stages=None,
    ):
        """
        Initialize the solver.

        """

        super(MaceSolver, self).__init__("")
        self.path_to_solver = self.calculate_energy
        self.input = MaceSolver.Input(
            ignore_species, use_pretrained, relax, fmax, device,
            relax_cell=relax_cell, max_steps=max_steps,
            optimizer=optimizer, optimizer_options=optimizer_options,
            relaxation_stages=relaxation_stages,
            pretrained=pretrained, checkpoint=checkpoint,
        )
        self.output = MaceSolver.Output()

    def name(self):
        return "mace"

    def calculate_energy(self, fi, output_dir):
        st = self.input.st
        symbols = [site.specie.symbol for site in st]
        positions = [site.coords for site in st]
        pbc = (True, True, True)
        cell = st.lattice.matrix
        atoms = Atoms(symbols=symbols, positions=positions, pbc=pbc, cell=cell)

        atoms.calc = self.input.calculator

        if self.input.relax:
            st = relax_ase_atoms(atoms, self.input, self.name())

        # Get predicted energy
        ene = atoms.get_total_energy()

        self.output.st = st
        self.output.ene = ene

    class Input(object):
        """
        Input manager for Mock

        Attributes
        ----------
        st : pymatgen.Structure
            structure
        """

        st: Structure

        def __init__(
            self,
            ignore_species=None,
            use_pretrained=False,
            relax=False,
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

            Parameters
            ----------
            base_input_dir : str
                Path to the directory including base input files.
            """
            self.base_input_dir = base_input_dir
            if self.use_pretrained:
                self.calculator = mace_mp(
                    model=self.pretrained, device=self.device, default_dtype="float64"
                )
            else:
                self.model = self.checkpoint or os.path.join(base_input_dir, "deployed.model")
                self.calculator = MACECalculator(
                    model_paths=[self.model], device=self.device, default_dtype="float64"
                )

        def update_info_by_structure(self, structure):
            """
            Update information by structure file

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
            Generate input files of the solver program.

            Parameters
            ----------
            workdir : str
                Path to working directory.
            """
            if self.checkpoint is not None:
                os.makedirs(output_dir, exist_ok=True)
            elif not os.path.exists(output_dir):
                import shutil

                shutil.copytree(self.base_input_dir, output_dir)

            # self.st.to("POSCAR", os.path.join(output_dir, "structure.vasp"))

        def cl_args(self, nprocs, nthreads, workdir):
            """
            Generate command line argument of the solver program.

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
                Arguments of command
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
            Get energy and structure obtained by the solver program.

            Parameters
            ----------
            workdir : str
                Path to the working directory.

            Returns
            -------
            phys : named_tuple("energy", "structure")
                Total energy and atomic structure.
                The energy is measured in the units of eV
                and coodinates is measured in the units of Angstrom.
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
