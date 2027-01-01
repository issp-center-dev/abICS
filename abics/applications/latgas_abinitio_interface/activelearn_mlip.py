"""In-process MLIP reference calculations for the integrated active-learning loop."""

from __future__ import annotations

import gc
import hashlib
import json
import logging
import os
import sys
from contextlib import redirect_stdout
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
from monty.json import MontyEncoder
from pymatgen.core import Structure

from . import activelearn as al
from .activelearn_integrated import DONE_MARKER, ReferenceRestartError, TaskResult
from .accelerator import accelerator_versions
from .base_solver import create_solver
from .params import MLIP_PACKAGES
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


def _input_files(task):
    return Path(task.input_dir) / "initial.vasp", _stage(task) / "input.json"


def _restart_identity(manifest):
    """Exclude checkpoint locations from comparison without changing the saved paths."""
    identity = manifest.copy()
    for section, key in (("model", "path"), ("solver", "checkpoint")):
        if isinstance(manifest.get(section), dict):
            identity[section] = manifest[section].copy()
            identity[section].pop(key, None)
    return identity


def _setting_changes(section, previous, current):
    for key in sorted(previous.keys() | current.keys()):
        old, new = previous.get(key), current.get(key)
        if old == new:
            continue
        label = f"[{section}] {key}"
        if isinstance(old, (dict, list)) or isinstance(new, (dict, list)):
            yield f"{label} changed."
        else:
            before = "unset" if old is None else json.dumps(old)
            after = "unset" if new is None else json.dumps(new)
            yield f"{label} changed from {before} to {after}."


def _restart_error(aldir, changes):
    details = "\n".join(f"  - {change}" for change in changes)
    return ReferenceRestartError(
        f"Cannot resume the reference calculation in {aldir.name}.\n\n"
        f"{details}\n\n"
        "Restore the original files, settings and package versions to resume,\n"
        "or start a new calculation in a separate directory."
    )


def _validate(energy, structure):
    if not np.isfinite(energy):
        raise ValueError("Non-finite reference energy")
    if not (np.isfinite(structure.cart_coords).all() and np.isfinite(structure.lattice.matrix).all()):
        raise ValueError("Non-finite reference geometry")


def _check_constraints(params, species, flags):
    if params.relax and str(species) not in (params.ignore_species or []) and not np.all(flags):
        if params.relax_cell or np.any(flags):
            raise ValueError("TorchSim supports only fully fixed atoms in fixed-cell relaxations. "
                             "Remove [mlref.batch] to use ASE.")


def _batch_backend(params, config):
    for site in config.base_structure:
        _check_constraints(params, site.species_string, site.properties.get("seldyn", True))
    for sub in config.defect_sublattices:
        for group in sub.groups:
            for species, flags in zip(group.species, group.relaxations):
                _check_constraints(params, species, flags)
    if sys.version_info < (3, 12):
        raise ValueError("[mlref.batch] requires Python 3.12 or newer")
    try:
        from .activelearn_torchsim import TorchSimBatch

        return TorchSimBatch(params)
    except ImportError as exc:
        raise ImportError("Install torch-sim-atomistic==0.6.0 and the selected MLIP for [mlref.batch]") from exc


class MLIPReferences:
    """Persist the exact solver inputs and reuse a single calculator for the step."""

    @staticmethod
    def validate_options(options):
        # The other controls describe external executables and MPI workers.
        unsupported = set(options) - {"retries"}
        if unsupported:
            raise ValueError("Native MLIPs do not support [mlref.integrated] options: "
                             + ", ".join(sorted(unsupported)))

    def __init__(self, params, root, aldir, candidates, batch_size, config):
        self.params = params
        self.aldir = Path(aldir)
        self.candidates = [{c.index: c for c in row} for row in candidates]
        try:
            path = params.checkpoint or resolve_pretrained_checkpoint(params.solver, params.pretrained)
            checksum = _digest(path)
        except OSError as exc:
            if not self.aldir.is_dir():
                raise
            raise _restart_error(self.aldir, [f"Cannot read the model checkpoint. {exc}"]) from exc
        mlref = root["mlref"]
        self.settings = {
            "model": {"type": params.solver, "path": str(path), "sha256": checksum,
                      "modal": params.modal},
            "solver": mlref["solver"],
            "selection": {k: mlref.get(k) for k in ("sampler", "seed", "ndata", "nreplicas")},
            "config": root["config"],
            "sampling_ignore_species": root["sampling"]["solver"].get("ignore_species"),
            "energy_ref": root["train"].get("energy_ref", 0.0),
        }
        self.batch_size = batch_size or 1
        self.batch = _batch_backend(params, config) if batch_size else None
        if self.batch:
            self.settings["model"]["batch"] = self.batch.info
        elif params.accelerator:
            self.settings["model"]["accelerator"] = accelerator_versions(params)
        # Check dependencies before preparing a new AL directory. A fully cached
        # restart can still collect its results without loading the solver.
        self.versions = None if self.aldir.is_dir() else self._versions()
        self.solver = None

    def close(self):
        # The solver holds a bound method and ASE can keep calculator cycles.
        # The loop driver will start training in a separate process.
        self.solver = None
        self.batch = None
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
            entry = {"files": [_digest(path) for path in _input_files(task)]}
            if self.candidates:
                candidate = self.candidates[task.replica][task.index]
                entry["mc"] = [_digest(candidate.structure_file), _digest(candidate.structure_norel_file),
                               candidate.energy]
                flags = Path(candidate.structure_norel_file).with_suffix(".seldyn.npy")
                if flags.exists():
                    entry["constraints"] = _digest(flags)
            inputs[f"{task.replica}/{task.index}"] = entry
        return dict(self.settings, inputs=inputs)

    def _versions(self):
        packages = ["ase", "torch"]
        # TorchSim already records the solver version in model.batch.
        if not self.batch:
            packages.append(MLIP_PACKAGES[self.params.solver.lower()])
        versions = {}
        for name in packages:
            try:
                versions[name] = version(name)
            except PackageNotFoundError as exc:
                message = f"Cannot determine the version of {name}. Check the package installation."
                if self.aldir.is_dir():
                    raise _restart_error(self.aldir, [message]) from exc
                raise ImportError(message) from exc
        return versions

    def save_manifest(self, tasks):
        manifest = self._manifest(tasks)
        manifest["versions"] = self.versions
        _write_json(self.aldir / "mlip.json", manifest)

    def _restart_changes(self, previous, current, tasks):
        """Explain mismatches without printing file digests or batches of coordinates."""
        model = previous["model"]
        if model["sha256"] != current["model"]["sha256"]:
            yield "The model checkpoint has different contents."
        if ("batch" in model) != ("batch" in current["model"]):
            yield "The reference calculation switched between ASE and TorchSim ([mlref.batch])."
        elif model.get("batch") != current["model"].get("batch"):
            yield "TorchSim settings or package versions changed."
        if model.get("accelerator") != current["model"].get("accelerator"):
            yield "Accelerator package versions changed."
        yield from _setting_changes("mlref.solver", previous["solver"], current["solver"])
        yield from _setting_changes("mlref", previous["selection"], current["selection"])
        for key, section, option in (
            ("sampling_ignore_species", "sampling.solver", "ignore_species"),
            ("energy_ref", "train", "energy_ref"),
        ):
            yield from _setting_changes(section, {option: previous[key]}, {option: current[key]})
        if previous["config"] != current["config"]:
            yield from _setting_changes("config", previous["config"], current["config"])
        for task in tasks:
            key = f"{task.replica}/{task.index}"
            old, new = previous["inputs"][key], current["inputs"][key]
            for i, path in enumerate(_input_files(task)):
                if old["files"][i] != new["files"][i]:
                    yield f"{os.path.relpath(path)} changed."
            if self.candidates:
                candidate = self.candidates[task.replica][task.index]
                for i, path in enumerate((candidate.structure_file, candidate.structure_norel_file)):
                    if old["mc"][i] != new["mc"][i]:
                        yield f"{os.path.relpath(path)} changed."
                if old["mc"][2] != new["mc"][2]:
                    yield f"The sampled energy for replica {task.replica}, sample {task.index} changed."
                if old.get("constraints") != new.get("constraints"):
                    flags = Path(candidate.structure_norel_file).with_suffix(".seldyn.npy")
                    yield f"{os.path.relpath(flags)} changed."

    def _check_restart(self, tasks):
        manifest = self.aldir / "mlip.json"
        invalid = f"{os.path.relpath(manifest)} is incomplete or invalid."
        try:
            recorded = json.loads(manifest.read_text())
            current = _restart_identity(self._manifest(tasks))
        except OSError as exc:
            path = os.path.relpath(exc.filename or manifest)
            raise _restart_error(self.aldir, [f"Cannot read {path}."]) from exc
        except (json.JSONDecodeError, UnicodeDecodeError) as exc:
            raise _restart_error(self.aldir, [invalid]) from exc
        if not isinstance(recorded, dict):
            raise _restart_error(self.aldir, [invalid])
        # Only check these packages if we have to calculate more structures.
        # Older manifests have no versions field. Keep their completion markers valid.
        if "versions" in recorded and not isinstance(recorded["versions"], dict):
            raise _restart_error(self.aldir, [invalid])
        versions = recorded.pop("versions", None)
        previous = _restart_identity(recorded)
        if previous != current:
            try:
                changes = list(self._restart_changes(previous, current, tasks))
            except (KeyError, IndexError, TypeError, AttributeError) as exc:
                raise _restart_error(self.aldir, [invalid]) from exc
            raise _restart_error(self.aldir, changes or [invalid])
        # Existing completion markers refer to the original file, including its paths.
        return _digest(manifest), versions

    def _check_versions(self, previous):
        if previous is None:
            logger.warning("%s/mlip.json has no package version record. "
                           "Resuming without checking unrecorded versions.", self.aldir.name)
            return
        current = self.versions or self._versions()
        if previous != current:
            changes = [
                f"Package {name} changed from {previous.get(name, 'unrecorded')} "
                f"to {current.get(name, 'unused')}."
                for name in sorted(previous.keys() | current.keys())
                if previous.get(name) != current.get(name)
            ]
            raise _restart_error(self.aldir, changes)

    def _load(self):
        if self.batch:
            self.batch.load(self.settings["model"]["path"])
        else:
            self.solver = create_solver(self.params.solver, self.params)
            self.solver.input.from_directory(self.params.base_input_dir[0])

    def _calculate(self, tasks):
        structures = [Structure.from_dict(json.loads((_stage(t) / "input.json").read_text())) for t in tasks]
        if self.batch:
            for structure in structures:
                if self.params.ignore_species:
                    structure.remove_species(self.params.ignore_species)
                for site in structure:
                    _check_constraints(self.params, site.species_string, site.properties.get("seldyn", True))
            return self.batch.calculate(structures)
        directory = _stage(tasks[0])
        self.solver.input.update_info_by_structure(structures[0])
        with (directory / "stdout").open("w") as log, redirect_stdout(log):
            self.solver.path_to_solver(log, str(directory))
        energy, relaxed = self.solver.output.get_results(str(directory))
        return [(energy, relaxed, None)]

    def _run_group(self, tasks):
        try:
            outputs = self._calculate(tasks)
            if len(outputs) != len(tasks):
                raise ValueError("Wrong number of MLIP results")
            return outputs
        except Exception as exc:
            if len(tasks) == 1:
                return [exc.with_traceback(None)]
            logger.warning("Splitting batch of %d after %s: %s", len(tasks), type(exc).__name__, exc)
        # Leave the exception handler before retrying so its traceback cannot
        # retain the failed batch's GPU tensors. Isolate bad structures too.
        self.batch.stats["splits"] += 1
        gc.collect()
        if self.params.device.startswith("cuda"):
            sys.modules["torch"].cuda.empty_cache()
        mid = len(tasks) // 2
        return self._run_group(tasks[:mid]) + self._run_group(tasks[mid:])

    @staticmethod
    def _identity(task, manifest_id):
        return f"{manifest_id} {task.replica}/{task.index} "

    def _cached(self, task, manifest_id):
        directory = _stage(task)
        marker = directory / DONE_MARKER
        result = directory / "result.json"
        if marker.is_file():
            if result.is_file() and marker.read_text() == self._identity(task, manifest_id) + _digest(result):
                saved = json.loads(result.read_text())
                return saved["energy"], Structure.from_dict(saved["structure"]), None
            marker.unlink()
        return None

    def _finish(self, task, output, result, manifest_id):
        if isinstance(output, Exception):
            raise output
        energy, relaxed, log = output
        directory = _stage(task)
        initial = Structure.from_file(Path(task.input_dir) / "initial.vasp")
        _validate(energy, relaxed)
        if relaxed.volume <= 0:
            raise ValueError("Invalid reference cell volume")
        if result.attempts and self.params.ignore_species:
            # Restore ignored sites in original order even when the cell changes.
            structure = Structure.from_dict(json.loads((directory / "input.json").read_text()))
            for i, site in enumerate(initial):
                if site.species_string in self.params.ignore_species:
                    relaxed.insert(i, site.species, site.frac_coords, properties=structure[i].properties)
        if relaxed.species != initial.species:
            raise ValueError("The reference solver changed the site order or composition")
        result.dmax_id, result.dmax = al.max_displacement(initial, relaxed)
        result.energy = float(energy)
        relaxed.to(fmt="POSCAR", filename=Path(task.input_dir).parent / f"structure.{task.index}.vasp")
        if result.attempts:
            if log is not None:
                _write_json(directory / "stdout", log)
            path = directory / "result.json"
            _write_json(path, {"energy": result.energy, "structure": relaxed.as_dict()})
            (directory / DONE_MARKER).write_text(self._identity(task, manifest_id) + _digest(path))
        result.status = "ok"

    def evaluate(self, tasks, retries):
        """Reuse verified results, then group pending inputs in original task order."""
        manifest_id, versions = self._check_restart(tasks)
        results = [TaskResult(t.replica, t.index, "pending") for t in tasks]
        pending = []
        for i, task in enumerate(tasks):
            saved = self._cached(task, manifest_id)
            if saved is None:
                pending.append(i)
            else:
                self._finish(task, saved, results[i], manifest_id)
        if not pending:
            return results
        self._check_versions(versions)
        self._load()
        if self.batch:
            self.batch.stats.update(size=self.batch_size, splits=0, retries=0)
        for start in range(0, len(pending), self.batch_size):
            indices = pending[start:start + self.batch_size]
            for attempt in range(1, retries + 2):
                failed = []
                outputs = self._run_group([tasks[i] for i in indices])
                for i, output in zip(indices, outputs):
                    result = results[i]
                    result.attempts = attempt
                    try:
                        self._finish(tasks[i], output, result, manifest_id)
                    except Exception as exc:
                        result.status = f"{type(exc).__name__}: {exc}"
                        if attempt <= retries:
                            logger.warning("Retrying %s: %s", _stage(tasks[i]), result.status)
                            failed.append(i)
                if not failed:
                    break
                indices = failed
                if self.batch:
                    self.batch.stats["retries"] += len(failed)
        if self.batch:
            _write_json(self.aldir / "batch.json", self.batch.stats)
            logger.info("TorchSim batch statistics: %s", self.batch.stats)
        return results
