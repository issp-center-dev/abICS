"""Compare real TorchSim and ASE calculations using a locally available checkpoint."""

import sys

import numpy as np
import torch
from ase.filters import FrechetCellFilter
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor

from abics.applications.latgas_abinitio_interface.activelearn_torchsim import TorchSimBatch
from abics.applications.latgas_abinitio_interface.base_solver import create_solver
from abics.applications.latgas_abinitio_interface.params import ALParams
from abics.applications.latgas_abinitio_interface.pretrained import resolve_pretrained_checkpoint


def check(solver):
    options = dict(type=solver, device="cpu")
    if solver == "sevennet":
        options.update(pretrained="7net-omni", modal="mpa")
    elif solver == "mace":
        options["pretrained"] = "small"
    params = ALParams.from_dict(dict(options, relax=False))
    model = TorchSimBatch(params)
    model.load(resolve_pretrained_checkpoint(solver, params.pretrained))
    if solver == "orb":
        assert torch.get_float32_matmul_precision() == "highest"
    ase = create_solver(solver, params)
    ase.input.from_directory(".")
    inputs = [
        Structure(np.eye(3) * 5.5, ["Si", "Si"], [[0, 0, 0], [0.25, 0.25, 0.26]]),
        Structure(np.eye(3) * 4.1, ["Al"], [[0, 0, 0]]),
    ]
    tol = 1e-9 if solver == "mace" else 2e-4
    for group in (inputs, inputs[:1]):
        atoms = [AseAtomsAdaptor.get_atoms(s) for s in group]
        out = model(model._state(atoms))
        forces = torch.split(out["forces"], [len(s) for s in group])
        for i, a in enumerate(atoms):
            a.calc = ase.input.calculator
            np.testing.assert_allclose(out["energy"].reshape(-1)[i], a.get_potential_energy(), atol=tol)
            np.testing.assert_allclose(forces[i], a.get_forces(), atol=tol)
            np.testing.assert_allclose(out["stress"][i], a.get_stress(voigt=False), atol=tol)
    assert model.stats["max_systems"] == 2
    print(solver, "static energy, forces and stress match ASE")
    # Two independent starting cells, perturbed from the same diamond lattice.
    from ase.build import bulk

    structures = []
    for a0 in (5.35, 5.50):
        atoms = bulk("Si", "diamond", a=a0)
        atoms.positions[0, 0] += 0.035
        structures.append(AseAtomsAdaptor.get_structure(atoms))
    stages = [dict(optimizer="FIRE", max_steps=2), dict(optimizer="BFGS", fmax=0.04, max_steps=80)]
    model.params = ALParams.from_dict(dict(options, relax_cell=True, relaxation_stages=stages))
    for energy, structure, log in model.calculate(structures):
        atoms = AseAtomsAdaptor.get_atoms(structure)
        atoms.calc = ase.input.calculator
        np.testing.assert_allclose(energy, atoms.get_potential_energy(), atol=tol)
        fmax = np.linalg.norm(FrechetCellFilter(atoms).get_forces(), axis=1).max()
        print(solver, "ASE fmax", fmax, log)
        assert fmax < 0.04


if __name__ == "__main__":
    check(sys.argv[1])
