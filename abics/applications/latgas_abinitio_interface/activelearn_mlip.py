"""In-process MLIP reference calculations for the integrated active-learning loop."""

from __future__ import annotations

import gc
import hashlib
import json
import logging
import sys
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
from monty.json import MontyEncoder
from pymatgen.core import Structure

from . import activelearn as al
from .activelearn_integrated import DONE_MARKER, TaskResult
from .base_solver import create_solver
from .pretrained import resolve_pretrained_checkpoint

logger = logging.getLogger("main")


def _digest(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_json(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, cls=MontyEncoder, allow_nan=False))
    temporary.replace(path)


def _stage(task):
    return Path(al.stage_dir(task.input_dir, 0))


def _validate(energy, structure):
    if not np.isfinite(energy):
        raise ValueError("Non-finite reference energy")
    if not (np.isfinite(structure.cart_coords).all() and np.isfinite(structure.lattice.matrix).all()):
        raise ValueError("Non-finite reference geometry")


class MLIPReferences:
    """Persist the exact solver inputs and reuse a single calculator for the step."""

    @staticmethod
    def validate_options(options):
        # The other controls describe external executables and MPI workers.
        unsupported = set(options) - {"retries"}
        if unsupported:
            raise ValueError("Native MLIPs do not support [mlref.integrated] options: "
                             + ", ".join(sorted(unsupported)))

    def __init__(self, params, root, aldir, candidates):
        self.params = params
        self.aldir = Path(aldir)
        self.candidates = [{c.index: c for c in row} for row in candidates]
        path = params.checkpoint or resolve_pretrained_checkpoint(params.solver, params.pretrained)
        mlref = root["mlref"]
        self.settings = {
            "model": {"type": params.solver, "path": str(path), "sha256": _digest(path),
                      "modal": params.modal},
            "solver": mlref["solver"],
            "selection": {k: mlref.get(k) for k in ("sampler", "seed", "ndata", "nreplicas")},
            "config": root["config"],
            "sampling_ignore_species": root["sampling"]["solver"].get("ignore_species"),
            "energy_ref": root["train"].get("energy_ref", 0.0),
        }
        self.solver = None

    def close(self):
        # The solver holds a bound method and ASE can keep calculator cycles.
        # The loop driver will start training in a separate process.
        self.solver = None
        if self.params.device.startswith("cuda"):
            gc.collect()
            torch = sys.modules.get("torch")
            if torch is not None:
                torch.cuda.empty_cache()

    @staticmethod
    def with_constraints(structures, selected, config):
        """Recover Cartesian movement flags in the same species order as the candidates."""
        constrained = config.has_fixed_coordinates()
        for (index, structure), candidate in zip(structures, selected):
            if constrained:
                path = Path(candidate.structure_norel_file).with_suffix(".seldyn.npy")
                if not path.is_file():
                    raise ValueError(f"Missing Cartesian constraints in {path}. Rerun sampling with the MLIP reference.")
                original = Structure.from_file(candidate.structure_norel_file)
                flags = np.load(path, allow_pickle=False)
                if flags.shape != (len(original), 3):
                    raise ValueError(f"Invalid Cartesian constraints in {path}")
                original.add_site_property("seldyn", flags)
                original.sort(key=lambda site: site.species_string)
                if original.species != structure.species:
                    raise ValueError(f"Cannot match Cartesian constraints in {path} to the sampled sites")
                structure.add_site_property("seldyn", original.site_properties["seldyn"])
            yield index, structure

    def update_info_by_structure(self, structure):
        # Called by write_reference_input after its single perturbation. Keep
        # the full structure until evaluation, including any ignored sites.
        self.structure = structure

    def write_input(self, output_dir):
        directory = Path(output_dir)
        directory.mkdir(parents=True)
        _write_json(directory / "input.json", self.structure.as_dict())

    def _manifest(self, tasks):
        inputs = {}
        for task in tasks:
            files = [Path(task.input_dir) / "initial.vasp", _stage(task) / "input.json"]
            entry = {"files": [_digest(path) for path in files]}
            if self.candidates:
                candidate = self.candidates[task.replica][task.index]
                entry["mc"] = [_digest(candidate.structure_file), _digest(candidate.structure_norel_file),
                               candidate.energy]
                flags = Path(candidate.structure_norel_file).with_suffix(".seldyn.npy")
                if flags.exists():
                    entry["constraints"] = _digest(flags)
            inputs[f"{task.replica}/{task.index}"] = entry
        return dict(self.settings, inputs=inputs)

    def save_manifest(self, tasks):
        _write_json(self.aldir / "mlip.json", self._manifest(tasks))

    def _calculate(self, directory, initial):
        structure = Structure.from_dict(json.loads((directory / "input.json").read_text()))
        self.solver.input.update_info_by_structure(structure)
        with (directory / "stdout").open("w") as log, redirect_stdout(log):
            self.solver.path_to_solver(log, str(directory))
        energy, relaxed = self.solver.output.get_results(str(directory))
        _validate(energy, relaxed)
        # Insert ignored sites back at their original indices, so displacements
        # refer to the same atoms even when the cell changes.
        if self.params.ignore_species:
            for i, site in enumerate(initial):
                if site.species_string in self.params.ignore_species:
                    relaxed.insert(i, site.species, site.frac_coords,
                                   properties=structure[i].properties)
        if relaxed.species != initial.species:
            raise ValueError("The reference solver changed the site order or composition")
        return float(energy), relaxed

    def _evaluate_one(self, task, initial, retries, manifest_id):
        directory = _stage(task)
        result = directory / "result.json"
        marker = directory / DONE_MARKER
        # A complete result copied from another task or run is still stale.
        identity = f"{manifest_id} {task.replica}/{task.index} "
        if marker.is_file():
            if result.is_file() and marker.read_text() == identity + _digest(result):
                saved = json.loads(result.read_text())
                return saved["energy"], Structure.from_dict(saved["structure"]), 0
            marker.unlink()

        for attempt in range(1, retries + 2):
            try:
                energy, relaxed = self._calculate(directory, initial)
                break
            except Exception:
                if attempt > retries:
                    raise
                logger.warning("Retrying %s", directory, exc_info=True)
        _write_json(result, {"energy": energy, "structure": relaxed.as_dict()})
        marker.write_text(identity + _digest(result))
        return energy, relaxed, attempt

    def evaluate(self, tasks, retries):
        """Evaluate pending tasks one at a time, returning results in task order."""
        manifest = self.aldir / "mlip.json"
        if not manifest.is_file() or json.loads(manifest.read_text()) != self._manifest(tasks):
            raise ValueError(f"Incompatible MLIP restart in {self.aldir}. Check model, settings and input files.")
        manifest_id = _digest(manifest)
        self.solver = create_solver(self.params.solver, self.params)
        self.solver.input.from_directory(self.params.base_input_dir[0])
        results = []
        for task in tasks:
            result = TaskResult(task.replica, task.index, "ok")
            try:
                initial = Structure.from_file(Path(task.input_dir) / "initial.vasp")
                energy, relaxed, attempts = self._evaluate_one(task, initial, retries, manifest_id)
                result.dmax_id, result.dmax = al.max_displacement(initial, relaxed)
                result.energy = energy
                result.attempts = attempts
                relaxed.to(fmt="POSCAR", filename=Path(task.input_dir).parent / f"structure.{task.index}.vasp")
            except Exception as exc:
                result.status = f"{type(exc).__name__}: {exc}"
                result.attempts = retries + 1
            results.append(result)
        return results
