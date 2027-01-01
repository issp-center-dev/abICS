"""Optional TorchSim backend for integrated MLIP reference calculations."""

from importlib.metadata import version

import numpy as np
import torch
import torch_sim as ts
from pymatgen.io.ase import AseAtomsAdaptor
from torch_sim.constraints import FixAtoms
from torch_sim.optimizers import (
    bfgs_init, bfgs_step, fire_init, fire_step, lbfgs_init, lbfgs_step,
)
from torch_sim.optimizers.cell_filters import CellFilter

from .accelerator import accelerator_versions, build_calculator
from .params import MLIP_PACKAGES


def _orb_model(model, pretrained, device, dtype):
    from .orb import REFERENCE_PRECISION, load_orb_model

    loaded = load_orb_model(model, pretrained, device, REFERENCE_PRECISION)
    if not isinstance(loaded, tuple):
        raise ValueError("Orb batching requires the atoms adapter from orb-models 0.7.0. "
                         "Upgrade orb-models or omit [mlref.batch] to use ASE.")
    from torch_sim.models.orb import OrbModel

    return OrbModel(*loaded, device=device, dtype=dtype)


def _optimizer(stage):
    """Translate abICS settings to TorchSim initialization and step arguments."""
    opts = stage.optimizer_options
    limit = opts.get("maxstep", 0.2)
    if stage.optimizer == "FIRE":
        return (fire_init, fire_step, dict(dt_start=opts.get("dt", 0.1)),
                dict(dt_max=opts.get("dtmax", 1.0), max_step=limit))
    alpha = opts.get("alpha", 70.0)
    if stage.optimizer == "LBFGS":
        return (lbfgs_init, lbfgs_step, dict(alpha=alpha, step_size=opts.get("damping", 1.0)),
                dict(max_history=opts.get("memory", 100), max_step=limit))
    return bfgs_init, bfgs_step, dict(alpha=alpha, max_step=limit), {}


class TorchSimBatch:
    """Use one local model for all batches, with fresh optimizer state per stage."""

    def __init__(self, params):
        self.params = params
        device = torch.device(params.device)
        if device.type == "cuda" and (device.index or 0) >= torch.cuda.device_count():
            raise ValueError("CUDA unavailable for [mlref.batch]. Check [mlref.solver] device.")
        if params.solver.lower() == "sevennet":
            from sevenn.torchsim import SevenNetModel

            self.adapter = SevenNetModel
            self.options = dict(device=params.device, modal=params.modal)
            precision = "float32"
        elif params.solver.lower() == "orb":
            self.adapter = _orb_model
            self.options = dict(pretrained=params.pretrained, device=device, dtype=torch.float32)
            precision = "float32"
        else:
            from torch_sim.models.mace import MaceModel

            self.adapter = MaceModel
            self.options = dict(device=device, dtype=torch.float64)
            precision = "float64"
        package = MLIP_PACKAGES[params.solver.lower()]
        self.info = {"backend": "torchsim", "version": version("torch-sim-atomistic"),
                     package: version(package), "dtype": precision}
        self.info.update(accelerator_versions(params))
        self.stats = {"max_systems": 0, "forward_calls": 0}

    def load(self, path):
        self.model = build_calculator(self.adapter, self.params.accelerator, model=str(path), **self.options)
        self.device, self.dtype = self.model.device, self.model.dtype

    def __call__(self, state):
        self.stats["forward_calls"] += 1
        self.stats["max_systems"] = max(self.stats["max_systems"], state.n_systems)
        return self.model(state)

    def _state(self, atoms):
        return ts.io.atoms_to_state(atoms, device=self.device, dtype=self.dtype)

    def _relax(self, atoms, fixed, stage):
        init, step, initial, options = _optimizer(stage)
        state = self._state(atoms)
        if self.params.relax_cell:
            initial["cell_filter"] = CellFilter.frechet
        indices = np.flatnonzero(np.concatenate(fixed))
        if len(indices):
            state.constraints = [FixAtoms(atom_idx=torch.as_tensor(indices, device=self.device))]
        state = init(state, self, **initial)
        # active maps the shrinking TorchSim state back to the original batch.
        active = list(range(len(atoms)))
        diagnostics = [None] * len(atoms)
        for count in range(stage.max_steps + 1):
            forces = ts.system_wise_max_force(state)
            if self.params.relax_cell:
                forces = torch.maximum(forces, state.cell_forces.norm(dim=2).amax(dim=1))
            finished = (forces < stage.fmax) | ~torch.isfinite(forces)
            if count == stage.max_steps or finished.any():
                remaining = []
                mask = finished.tolist()
                values = forces.tolist()
                for j, a in enumerate(ts.io.state_to_atoms(state)):
                    if count < stage.max_steps and not mask[j]:
                        remaining.append(j)
                        continue
                    i = active[j]
                    atoms[i] = a
                    diagnostics[i] = dict(optimizer=stage.optimizer, steps=count, fmax=values[j])
                if not remaining:
                    break
                state = state[remaining]
                active = [active[j] for j in remaining]
            state = step(state, self, **options)
        return diagnostics

    def calculate(self, structures):
        """Return (energy, structure, stage log) or a failure for each input."""
        atoms = [AseAtomsAdaptor.get_atoms(s) for s in structures]
        logs = [[] for _ in atoms]
        stages = self.params.relaxation_stages or (self.params,)
        if self.params.relax:
            fixed = [
                ~np.asarray(s.site_properties.get("seldyn", np.ones((len(s), 3))), bool).all(axis=1)
                for s in structures
            ]
            for stage in stages:
                for log, record in zip(logs, self._relax(atoms, fixed, stage)):
                    log.append(record)
            for a, s, mask in zip(atoms, structures, fixed):
                if not self.params.relax_cell:
                    a.set_cell(s.lattice.matrix)
                    a.positions[mask] = s.cart_coords[mask]
        # Evaluate the returned geometry explicitly, including step-zero stops.
        energies = self(self._state(atoms))["energy"].reshape(-1).tolist()
        if len(energies) != len(atoms):
            raise ValueError("TorchSim must return one total energy per structure")
        results = []
        for s, a, energy, log in zip(structures, atoms, energies, logs):
            if log and not log[-1]["fmax"] < stages[-1].fmax:
                results.append(RuntimeError(f"TorchSim did not converge: {log}"))
            elif not np.array_equal(a.numbers, s.atomic_numbers):
                results.append(ValueError("TorchSim changed atomic numbers or site order"))
            else:
                if self.params.relax:
                    s = s.copy()
                    if self.params.relax_cell:
                        s.lattice = a.cell.array
                    for site, position in zip(s, a.positions):
                        site.coords = position
                results.append((energy, s, log))
        return results
