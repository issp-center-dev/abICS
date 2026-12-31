# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# abICS wrapper for MACE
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

"""Energy evaluation and structural relaxation with MACE."""

import os.path

from mace.calculators import MACECalculator

from .accelerator import build_calculator
from .ase_model import ASEModelSolver
from .pretrained import resolve_pretrained_checkpoint


class MaceSolver(ASEModelSolver):
    def name(self):
        return "mace"

    class Input(ASEModelSolver.Input):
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
                self.model = resolve_pretrained_checkpoint("mace", self.pretrained)
            else:
                self.model = self.checkpoint or os.path.join(base_input_dir, "deployed.model")
            self.calculator = build_calculator(
                MACECalculator, self.accelerator, model_paths=[self.model],
                device=self.device, default_dtype="float64",
            )
