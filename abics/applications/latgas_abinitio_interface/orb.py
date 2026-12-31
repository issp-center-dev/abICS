"""Orb force fields for periodic structures."""

import os.path

from .ase_model import ASEModelSolver
from .params import ALParams
from .pretrained import DEFAULT_ORB_MODEL, orb_loader, resolve_pretrained_checkpoint


# Reduce batch-size dependence of reference energies on GPUs that support TF32.
REFERENCE_PRECISION = "float32-highest"


def load_orb_model(path, pretrained, device, precision):
    """Load local weights for ASE or TorchSim without compiling on every MPI rank."""
    load = orb_loader(pretrained or DEFAULT_ORB_MODEL)
    return load(weights_path=path, device=device, precision=precision, compile=False)


class OrbSolver(ASEModelSolver):
    def name(self):
        return "orb"

    @classmethod
    def create(cls, params):
        solver = super().create(params)
        if isinstance(params, ALParams):
            solver.input.precision = REFERENCE_PRECISION
        return solver

    class Input(ASEModelSolver.Input):
        precision = "float32-high"

        def from_directory(self, base_input_dir):
            self.base_input_dir = base_input_dir
            if self.use_pretrained:
                path = resolve_pretrained_checkpoint("orb", self.pretrained)
            else:
                path = self.checkpoint or os.path.join(base_input_dir, "deployed.ckpt")

            model = load_orb_model(path, self.pretrained, self.device, self.precision)
            if isinstance(model, tuple):
                from orb_models.forcefield.inference.calculator import ORBCalculator

                self.calculator = ORBCalculator(*model, device=self.device)
            else:
                from orb_models.forcefield.calculator import ORBCalculator

                self.calculator = ORBCalculator(model, device=self.device)
