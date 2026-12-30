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

import os.path

from chgnet.model import CHGNetCalculator
from chgnet.model.model import CHGNet
from pymatgen.io.ase import AseAtomsAdaptor

from .ase_model import ASEModelSolver
from .util import relax_ase_atoms


class CHGNetSolver(ASEModelSolver):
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

    class Input(ASEModelSolver.Input):
        def __init__(self, ignore_species=None, use_pretrained=True, relax=True, *args, **kwargs):
            super().__init__(ignore_species, use_pretrained, relax, *args, **kwargs)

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
