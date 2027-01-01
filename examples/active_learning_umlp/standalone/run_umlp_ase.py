#!/usr/bin/env python3
"""Relax one reference structure with ASE and Orb 0.7 (CPU or CUDA)."""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path

import ase.io
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS, FIRE


def load_calculator(device):
    # The file-handling tests do not need Orb, PyTorch, or model downloads.
    from orb_models.forcefield import pretrained
    from orb_models.forcefield.inference.calculator import ORBCalculator

    options = {}
    if local_weights := os.environ.get("ORB_WEIGHTS_PATH"):
        options["weights_path"] = str(Path(local_weights).expanduser())
    model, adapter = pretrained.orb_v3_conservative_20_omat(
        device=device, precision="float32-highest", compile=False, **options,
    )
    return ORBCalculator(model, adapter, device=device)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    directory = args.directory.resolve()
    if not (directory / "structure.vasp").is_file():
        parser.error(f"missing structure.vasp: {directory}")
    if any((directory / name).exists() for name in
           ("energy.dat", "structure_norel.vasp", "ase_relaxation.json")):
        parser.error("existing reference outputs; use fresh input directories")
    atoms = ase.io.read(directory / "structure.vasp")
    atoms.calc = load_calculator(args.device)
    ase.io.write(directory / "structure_norel.vasp", atoms, format="vasp")
    filtered = FrechetCellFilter(atoms)
    FIRE(filtered, logfile=str(directory / "fire.log")).run(fmax=0.2, steps=200)
    converged = BFGS(filtered, logfile=str(directory / "bfgs.log")).run(
        fmax=0.04, steps=1000,
    )
    energy = float(atoms.get_potential_energy())
    finite_energy = math.isfinite(energy)
    result = {"converged": bool(converged and finite_energy),
              "energy_eV": energy if finite_energy else None}
    if not finite_energy:
        result["failure_reason"] = "Non-finite potential energy"
    elif not converged:
        result["failure_reason"] = "BFGS did not converge"
    (directory / "ase_relaxation.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    if not result["converged"]:
        ase.io.write(directory / "structure_unconverged.vasp", atoms, format="vasp")
        raise SystemExit(result["failure_reason"] + "; no energy.dat written")
    temporary = directory / "structure.vasp.tmp"
    ase.io.write(temporary, atoms, format="vasp")
    temporary.replace(directory / "structure.vasp")
    temporary = directory / "energy.dat.tmp"
    temporary.write_text(f"{energy:.16g}\n")
    temporary.replace(directory / "energy.dat")


if __name__ == "__main__":
    main()
