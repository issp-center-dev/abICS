# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#               2024  Academeia Co., Ltd.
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

import shutil
import warnings
from pathlib import Path

import numpy as np
from pymatgen.core import Structure


"""
Adapted from pymatgen.io.xcrysden distributed under the MIT License
# Copyright (c) Pymatgen Development Team.
# Distributed under the terms of the MIT License.
"""

def structure_to_XSF(structure: Structure, write_force_zero=False):
    """
    Returns a string with the structure in XSF format
    See http://www.xcrysden.org/doc/XSF.html
    """
    lines = []
    app = lines.append

    app("CRYSTAL")
    app("# Primitive lattice vectors in Angstrom")
    app("PRIMVEC")
    cell = structure.lattice.matrix
    for i in range(3):
        app(" %.14f %.14f %.14f" % tuple(cell[i]))

    cart_coords = structure.cart_coords
    app("# Cartesian coordinates in Angstrom.")
    app("PRIMCOORD")
    app(" %d 1" % len(cart_coords))
    species = structure.species
    site_properties = structure.site_properties
    if "forces" not in site_properties.keys():
        write_force_zero = True
    else:
        forces = site_properties["forces"]

    if write_force_zero:
        for a in range(len(cart_coords)):
            app(
                str(species[a])
                + " %20.14f %20.14f %20.14f" % tuple(cart_coords[a])
                + " 0.0 0.0 0.0"
            )
    else:
        for a in range(len(cart_coords)):
            app(
                str(species[a])
                + " %20.14f %20.14f %20.14f" % tuple(cart_coords[a])
                + " %20.14f %20.14f %20.14f" % tuple(forces[a])
            )

    return "\n".join(lines)


def structure_from_XSF(input_string: str):
    """
    Initialize a `Structure` object from a string with data in XSF format.

    Args:
        input_string: String with the structure in XSF format.
            See http://www.xcrysden.org/doc/XSF.html
        cls_: Structure class to be created. default: pymatgen structure

    """
    # CRYSTAL                                        see (1)
    # these are primitive lattice vectors (in Angstroms)
    # PRIMVEC
    #    0.0000000    2.7100000    2.7100000         see (2)
    #    2.7100000    0.0000000    2.7100000
    #    2.7100000    2.7100000    0.0000000

    # these are conventional lattice vectors (in Angstroms)
    # CONVVEC
    #    5.4200000    0.0000000    0.0000000         see (3)
    #    0.0000000    5.4200000    0.0000000
    #    0.0000000    0.0000000    5.4200000

    # these are atomic coordinates in a primitive unit cell  (in Angstroms)
    # PRIMCOORD
    # 2 1                                            see (4)
    # 16      0.0000000     0.0000000     0.0000000  see (5)
    # 30      1.3550000    -1.3550000    -1.3550000

    lattice, coords, species = [], [], []
    lines = input_string.splitlines()

    for i in range(len(lines)):
        if "PRIMVEC" in lines[i]:
            for j in range(i + 1, i + 4):
                lattice.append([float(c) for c in lines[j].split()])

        if "PRIMCOORD" in lines[i]:
            num_sites = int(lines[i + 1].split()[0])

            for j in range(i + 2, i + 2 + num_sites):
                tokens = lines[j].split()
                species.append(tokens[0])
                coords.append([float(j) for j in tokens[1:4]])
            break
    else:
        raise ValueError("Invalid XSF data")

    s = Structure(lattice, species, coords, coords_are_cartesian=True)
    return s


def write_training_xsf(path, structure: Structure, energy: float, *, latgas_mode):
    """Write a training structure, retaining supplied forces only off lattice."""
    from ase import Atoms, io
    from ase.calculators.singlepoint import SinglePointCalculator

    atoms = Atoms(
        symbols=[site.specie.symbol for site in structure],
        positions=structure.cart_coords,
        cell=structure.lattice.matrix,
        pbc=True,
    )
    # Relaxed forces do not belong to the mapped on-lattice coordinates.
    if not latgas_mode and "forces" in structure.site_properties:
        forces = np.asarray(structure.site_properties["forces"], dtype=float)
        if forces.shape != (len(atoms), 3) or not np.isfinite(forces).all():
            raise ValueError(f"Invalid reference forces for {path}")
        # ASE handles the conversion between eV/Å and XSF force units.
        atoms.calc = SinglePointCalculator(atoms, forces=forces)
    with open(path, "w") as f:
        f.write(f"# total energy = {energy} eV\n\n")
        io.write(f, atoms, format="xsf")


def read_training_xsf(xsf):
    """Read the total energy and any force labels stored in the XSF file."""
    from ase import io
    from ase.calculators.singlepoint import SinglePointCalculator

    atoms = io.read(xsf)
    with open(xsf) as f:
        energy = float(f.readline().split()[4])
    if not np.isfinite(energy):
        raise ValueError(f"Non-finite reference energy in {xsf}")
    forces = atoms.get_forces() if atoms.calc is not None else None
    atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces)
    return atoms


def backup_solver_inputs(params, mc_dir):
    """Save the inputs actually used for this active-learning iteration."""
    if params.checkpoint is not None:
        target = Path(mc_dir) / "baseinput0"
        target.mkdir()
        shutil.copy2(params.checkpoint, target)
    else:
        for index, directory in enumerate(params.base_input_dir):
            shutil.copytree(directory, Path(mc_dir) / f"baseinput{index}")


def apply_relaxation_constraints(atoms, structure: Structure, relax_cell: bool) -> None:
    """Apply the abICS Cartesian relaxation flags to the corresponding ASE atoms."""
    from ase.constraints import FixAtoms, FixCartesian

    if "seldyn" not in structure.site_properties:
        return
    movable = np.asarray(structure.site_properties["seldyn"], dtype=bool)
    if movable.shape != (len(atoms), 3):
        raise ValueError("Expected three relaxation flags per atom")
    if movable.all():
        return

    if relax_cell:
        warnings.warn(
            "relax_cell = true with fixed atomic coordinates. Fixed atoms move "
            "with the cell, so even constrained Cartesian coordinates may change. "
            "Set relax_cell = false to keep them fixed.",
            UserWarning,
            stacklevel=2,
        )

    # True means movable in abICS and fixed in ASE.
    fixed = ~movable
    constraints = list(atoms.constraints)
    if fixed.all(axis=1).any():
        constraints.append(FixAtoms(mask=fixed.all(axis=1)))
    for i in np.flatnonzero(fixed.any(axis=1) & movable.any(axis=1)):
        constraints.append(FixCartesian(int(i), mask=fixed[i]))
    atoms.set_constraint(constraints)


def relax_ase_atoms(atoms, settings, name: str) -> Structure:
    """Relax one solver input with ASE and return only a converged structure."""
    from ase.optimize import BFGS, FIRE, LBFGS

    structure = settings.st
    apply_relaxation_constraints(atoms, structure, settings.relax_cell)
    target = atoms
    if settings.relax_cell:
        from ase.filters import FrechetCellFilter

        target = FrechetCellFilter(atoms)

    optimizers = {"BFGS": BFGS, "LBFGS": LBFGS, "FIRE": FIRE}
    # Reuse the calculator and constrained geometry, but start each optimizer
    # with fresh state. A preliminary stage may exhaust its step budget.
    stages = settings.relaxation_stages or (settings,)
    for index, stage in enumerate(stages, start=1):
        optimizer = optimizers[stage.optimizer](target, **stage.optimizer_options)
        converged = optimizer.run(fmax=stage.fmax, steps=stage.max_steps)
        if not converged and index == len(stages):
            where = f" in stage {index}" if len(stages) > 1 else ""
            raise RuntimeError(
                f"{name} relaxation did not converge{where} with {stage.optimizer} "
                f"(max_steps={stage.max_steps}, fmax={stage.fmax} eV/Å)"
            )

    # Set the lattice first so Cartesian positions refer to the optimized cell.
    relaxed = structure.copy()
    if settings.relax_cell:
        relaxed.lattice = atoms.get_cell().array
    for site, position in zip(relaxed, atoms.get_positions()):
        site.coords = position
    return relaxed
