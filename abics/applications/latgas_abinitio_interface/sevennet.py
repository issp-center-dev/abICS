# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# abICS wrapper for SevenNet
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
Energy evaluation and structural relaxation with SevenNet.
"""

from __future__ import annotations

import os.path

from sevenn.sevennet_calculator import SevenNetCalculator

from .accelerator import build_calculator
from .ase_model import ASEModelSolver
from .params import ALParams, DFTParams
from .pretrained import resolve_pretrained_checkpoint


class SevennetSolver(ASEModelSolver):
    def __init__(
        self, ignore_species, use_pretrained, relax, fmax, device, pretrained,
        relax_cell=False, max_steps=500, optimizer="BFGS", optimizer_options=None,
        checkpoint=None, modal=None, relaxation_stages=None,
    ):
        super().__init__(
            ignore_species, use_pretrained, relax, fmax, device,
            relax_cell=relax_cell, max_steps=max_steps, optimizer=optimizer,
            optimizer_options=optimizer_options, pretrained=pretrained,
            checkpoint=checkpoint, relaxation_stages=relaxation_stages,
        )
        self.input.modal = modal

    def name(self):
        return "sevennet"

    @classmethod
    def create(cls, params: ALParams | DFTParams):
        return super().create(params, modal=params.modal)

    class Input(ASEModelSolver.Input):
        def __init__(
            self, ignore_species=None, use_pretrained=False, relax=False,
            fmax=0.02, device="cpu", pretrained="7net-0", relax_cell=False,
            max_steps=500, optimizer="BFGS", optimizer_options=None,
            checkpoint=None, modal=None, relaxation_stages=None,
        ):
            super().__init__(
                ignore_species, use_pretrained, relax, fmax, device,
                relax_cell=relax_cell, max_steps=max_steps, optimizer=optimizer,
                optimizer_options=optimizer_options, pretrained=pretrained,
                checkpoint=checkpoint, relaxation_stages=relaxation_stages,
            )
            self.modal = modal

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
                model = resolve_pretrained_checkpoint("sevennet", self.pretrained)
            else:
                model = self.checkpoint or os.path.join(base_input_dir, "deployed.pth")
            options = {"modal": self.modal} if self.modal is not None else {}
            self.calculator = build_calculator(
                SevenNetCalculator, self.accelerator, model=model, device=self.device, **options
            )
