# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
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

import math
import os
from dataclasses import dataclass, field, fields

from ...util import expand_path, expand_cmd_path
from .accelerator import select_accelerator


MLIP_PACKAGES = {"sevennet": "sevenn", "mace": "mace-torch", "chgnet": "chgnet", "orb": "orb-models"}
MLIP_SOLVERS = tuple(MLIP_PACKAGES)


def native_reference(mlref):
    """Whether the reference step uses a native MLIP calculator."""
    return mlref.get("solver", {}).get("type", "").lower() in MLIP_SOLVERS


def reference_batch_size(mlref):
    """Return None for ordinary execution or the TorchSim system limit."""
    if "batch" not in mlref:
        return None
    batch = mlref["batch"]
    if not isinstance(batch, dict) or set(batch) - {"backend", "size"}:
        raise ValueError("[mlref.batch] accepts only backend and size")
    if batch.get("backend") != "torchsim":
        raise ValueError('[mlref.batch] requires backend = "torchsim"')
    if mlref.get("solver", {}).get("type", "").lower() not in ("sevennet", "mace", "orb"):
        raise ValueError("[mlref.batch] requires a SevenNet, MACE or Orb reference")
    size = batch.get("size", 1)
    if type(size) is not int or size < 1:
        raise ValueError("[mlref.batch] size must be a positive integer")
    return size


@dataclass
class RelaxationStage:
    """Settings for one optimizer run."""

    optimizer: str = "BFGS"
    fmax: float = 0.02
    max_steps: int = 500
    optimizer_options: dict = field(default_factory=dict)

    def __post_init__(self):
        def positive(value):
            return type(value) in (int, float) and math.isfinite(value) and value > 0

        if not positive(self.fmax):
            raise ValueError("fmax must be a positive finite number")
        if type(self.max_steps) is not int or self.max_steps < 1:
            raise ValueError("max_steps must be a positive integer")

        # Limit options to numerical controls. File and restart settings would
        # otherwise be shared across independent relaxations and MPI ranks.
        allowed = {
            "BFGS": ("maxstep", "alpha"),
            "LBFGS": ("maxstep", "alpha", "memory", "damping"),
            "FIRE": ("maxstep", "dt", "dtmax"),
        }
        if not isinstance(self.optimizer, str) or self.optimizer.upper() not in allowed:
            raise ValueError("optimizer must be BFGS, LBFGS or FIRE")
        self.optimizer = self.optimizer.upper()
        if not isinstance(self.optimizer_options, dict):
            raise ValueError("optimizer_options must be a TOML table")
        for key, value in self.optimizer_options.items():
            if key not in allowed[self.optimizer]:
                raise ValueError(f"Unsupported {self.optimizer} optimizer option: {key}")
            if key == "memory" and type(value) is not int:
                raise ValueError("LBFGS memory must be a positive integer")
            if not positive(value):
                raise ValueError(f"{key} must be a positive finite number")


class DFTParams:
    def __init__(self):
        self.base_input_dir = []
        self.solver = ""
        self.path = ""
        self.perturb = 0.0
        self.solver_run_scheme = ""
        self.properties = {}
        self.ignore_species = None
        self.constraint_module = None
        self.function_module = None
        self.ensemble = False
        self.par_ensemble = False
        self.use_tmpdir = False
        self.use_pretrained = True
        self.relax = True
        self.relax_cell = False
        self.fmax = RelaxationStage.fmax
        self.max_steps = RelaxationStage.max_steps
        self.optimizer = RelaxationStage.optimizer
        self.optimizer_options = {}
        self.relaxation_stages = None
        self.device = "cpu"
        self.pretrained = None
        self.checkpoint = None
        self.modal = None
        self.accelerator = None

    @staticmethod
    def base_input_dirs(d):
        """Read the ensemble layout before rank-dependent solver validation."""
        dirs = d.get("base_input_dir", ["./baseinput"])
        return [dirs] if isinstance(dirs, str) else dirs

    @classmethod
    def from_dict(cls, d):
        """
        Read information from dictionary

        Parameters
        ----------
        d: dict
            Dictionary

        Returns
        -------
        params: DFTParams object
            self
        """
        params = cls()
        params.base_input_dir = [expand_path(x, os.getcwd()) for x in cls.base_input_dirs(d)]
        params.solver = d["type"]
        params.solver_run_scheme = d.get("run_scheme", "function")

        if params.solver_run_scheme != "function":
            params.path = expand_cmd_path(d["path"])
        else:
            params.path = ""

        params.perturb = d.get("perturb", 0.1)
        params.ignore_species = d.get("ignore_species", None)
        params.constraint_module = d.get("constraint_module", None)
        params.function_module = d.get("function", None)
        params.ensemble = d.get("ensemble", False)
        params.par_ensemble = d.get("par_ensemble", False)
        params.use_tmpdir = d.get("use_tmpdir", True)
        params.use_pretrained = d.get("use_pretrained", True)
        params.relax = d.get("relax", True)
        params.relax_cell = d.get("relax_cell", False)
        params.fmax = d.get("fmax", params.fmax)
        params.max_steps = d.get("max_steps", params.max_steps)
        params.optimizer = d.get("optimizer", params.optimizer)
        params.optimizer_options = d.get("optimizer_options", params.optimizer_options)
        params.device = d.get("device", "cpu")
        if params.solver.lower() in MLIP_SOLVERS:
            params._read_model_settings(d)
            if params.relax:
                params._read_relaxation(d)
        params.properties = d

        return params

    def _read_model_settings(self, d):
        self.accelerator = select_accelerator(self.solver.lower(), d.get("accelerator"), self.device)
        sevennet = self.solver.lower() == "sevennet"
        for key in ("use_pretrained", "relax", "relax_cell"):
            if not isinstance(getattr(self, key), bool):
                raise ValueError(f"{key} must be true or false")
        for key in ("pretrained", "checkpoint", "modal"):
            if key in d and (not isinstance(d[key], str) or not d[key].strip()):
                raise ValueError(f"{key} must be a nonempty string")
        if self.use_pretrained:
            if "checkpoint" in d:
                raise ValueError("Set use_pretrained = false to load a local checkpoint")
            self.pretrained = d.get("pretrained", "7net-0" if sevennet else None)
        else:
            if "pretrained" in d:
                raise ValueError("pretrained requires use_pretrained = true")
            if "checkpoint" in d:
                if len(self.base_input_dir) != 1:
                    raise ValueError("A single checkpoint cannot select multiple models")
                # Resolve before sampling changes into a replica or MC directory.
                self.checkpoint = expand_path(d["checkpoint"], os.getcwd())
        if "modal" in d:
            if not sevennet:
                raise ValueError("modal is only supported by SevenNet")
            self.modal = d["modal"]

    def _read_relaxation(self, d):
        if "relaxation_stages" not in d:
            # Preserve the single-stage interface, including case normalization.
            stage = RelaxationStage(
                optimizer=self.optimizer,
                fmax=self.fmax,
                max_steps=self.max_steps,
                optimizer_options=self.optimizer_options,
            )
            self.optimizer = stage.optimizer
            return

        keys = {item.name for item in fields(RelaxationStage)}
        mixed = keys.intersection(d)
        if mixed:
            raise ValueError(
                f"Move {', '.join(sorted(mixed))} into the relaxation_stages tables"
            )
        stages = d["relaxation_stages"]
        if not isinstance(stages, list) or not stages:
            raise ValueError("relaxation_stages must be a nonempty array of tables")
        self.relaxation_stages = []
        for index, options in enumerate(stages, start=1):
            if not isinstance(options, dict):
                raise ValueError(f"Relaxation stage {index} must be a table")
            unknown = options.keys() - keys
            if unknown:
                raise ValueError(
                    f"Unknown setting in relaxation stage {index}: {', '.join(sorted(unknown))}"
                )
            try:
                self.relaxation_stages.append(RelaxationStage(**options))
            except ValueError as exc:
                raise ValueError(f"Relaxation stage {index}: {exc}") from exc

    @classmethod
    def from_toml(cls, f):
        """
        Read information from toml file

        Parameters
        ----------
        f: str
            Name of input toml File

        Returns
        -------
        DFTParams: DFTParams object
            self
        """
        import toml

        d = toml.load(f)
        return cls.from_dict(d["sampling"]["solver"])


class ALParams(DFTParams):
    """Reference calculations share model and relaxation options with sampling."""

    def __init__(self):
        super().__init__()
        self.only_input = False
        self.vac_space_holder = []

    @classmethod
    def from_dict(cls, d):
        native = d["type"].lower() in MLIP_SOLVERS
        if native and d.get("run_scheme", "function") != "function":
            raise ValueError("Native MLIP references require run_scheme = 'function'")
        params = super().from_dict(d)
        params.only_input = d.get("only_input", False)
        params.vac_space_holder = d.get("vac_convert", [])
        if native:
            if not isinstance(params.device, str) or not params.device.strip():
                raise ValueError("Set device to a nonempty string such as 'cpu' or 'cuda'")
            if not params.use_pretrained and not params.checkpoint:
                raise ValueError("Set an explicit [mlref.solver] checkpoint with use_pretrained = false")
            if len(params.base_input_dir) != 1 or params.ensemble or params.par_ensemble:
                raise ValueError("Choose one reference model and use relaxation_stages for multiple stages")
            if params.only_input:
                raise ValueError("Native MLIP references do not support only_input")
        return params

    @classmethod
    def from_toml(cls, f):
        """
        Read information from toml file

        Parameters
        ----------
        f: str
            Name of input toml File

        Returns
        -------
        oDFTParams: DFTParams object
            self
        """
        import toml

        d = toml.load(f)
        return cls.from_dict(d["mlref"]["solver"])


class TrainerParams:
    def __init__(self):
        self.base_input_dir = []
        self.solver = ""
        self.path = ""
        self.solver_run_scheme = ""
        self.ignore_species = None
        self.properties = {}
        self.exe_command = []
        self.vac_map = []
        self.previous_dir = []
        self.energy_ref = 0.0
        self.prev_dirs_energy_ref = False

    @classmethod
    def from_dict(cls, d):
        """
        Read information from dictionary

        Parameters
        ----------
        d: dict
            Dictionary

        Returns
        -------
        params: TrainerParams object
            self
        """
        params = cls()
        base_input_dir = d.get("base_input_dir", ["./baseinput"])
        if isinstance(base_input_dir, str):
            base_input_dir = [base_input_dir]
        params.base_input_dir = base_input_dir = list(
            map(lambda x: expand_path(x, os.getcwd()), base_input_dir)
        )
        params.solver = d["type"]
        exe_command = d["exe_command"]
        params.exe_command = {}
        if isinstance(exe_command, str):
            params.exe_command = {"train": exe_command}
        elif isinstance(exe_command, list):
            # For backward compatibility
            for i, cmd in enumerate(exe_command):
                if i == 0:
                    params.exe_command["generate"] = cmd
                elif i == 1:
                    params.exe_command["train"] = cmd
        elif isinstance(exe_command, dict):
            params.exe_command = exe_command
        params.solver_run_scheme = d.get("run_scheme", "subprocess")
        params.ignore_species = d.get("ignore_species", None)
        params.vac_map = d.get("vac_map", [])
        params.previous_dir = d.get("previous_dirs", [])
        params.energy_ref = d.get("energy_ref", 0.0)
        params.prev_dirs_energy_ref = d.get("prev_dirs_energy_ref", False)
        if isinstance(params.previous_dir, str):
            params.previous_dir = [params.previous_dir]

        params.properties = d

        return params

    @classmethod
    def from_toml(cls, f):
        """
        Read information from toml file

        Parameters
        ----------
        f: str
            Name of input toml File

        Returns
        -------
        oDFTParams: DFTParams object
            self
        """
        import toml

        d = toml.load(f)
        return cls.from_dict(d["train"])
