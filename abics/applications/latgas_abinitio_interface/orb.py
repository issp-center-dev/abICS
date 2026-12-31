"""Orb force fields for periodic structures."""

import os.path

from .ase_model import ASEModelSolver
from .pretrained import DEFAULT_ORB_MODEL, orb_loader, resolve_pretrained_checkpoint


class OrbSolver(ASEModelSolver):
    def name(self):
        return "orb"

    class Input(ASEModelSolver.Input):
        def from_directory(self, base_input_dir):
            self.base_input_dir = base_input_dir
            if self.use_pretrained:
                path = resolve_pretrained_checkpoint("orb", self.pretrained)
            else:
                path = self.checkpoint or os.path.join(base_input_dir, "deployed.ckpt")

            # Avoid compiling a separate graph on every MPI rank.
            load = orb_loader(self.pretrained or DEFAULT_ORB_MODEL)
            model = load(weights_path=path, device=self.device, compile=False)
            if isinstance(model, tuple):
                from orb_models.forcefield.inference.calculator import ORBCalculator

                self.calculator = ORBCalculator(*model, device=self.device)
            else:
                from orb_models.forcefield.calculator import ORBCalculator

                self.calculator = ORBCalculator(model, device=self.device)
