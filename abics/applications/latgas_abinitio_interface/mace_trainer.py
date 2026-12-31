# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# abICS wrapper of Mace solver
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

from __future__ import annotations

import argparse
import os
import shlex
import shutil
import subprocess
import time
from pathlib import Path
from typing import Dict, Sequence

import yaml
from ase import io
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_trainer import TrainerBase
from abics.util import expand_cmd_path
from .util import read_training_xsf as xsf_to_ase, write_training_xsf


def _model_path(train_dir, command):
    """Resolve the regular MACE export, including command-line overrides."""
    with (train_dir / "input.yaml").open() as stream:
        config = yaml.safe_load(stream) or {}
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False, exit_on_error=False)
    for key in ("name", "model_dir", "work_dir"):
        parser.add_argument("--" + key, default=config.get(key))
    args, _ = parser.parse_known_args(command[1:])
    if not args.name:
        raise ValueError("MACE training requires a model name")
    # An explicit model_dir is relative to the process cwd, not to work_dir.
    directory = args.model_dir if args.model_dir is not None else args.work_dir
    return train_dir / (directory or ".") / f"{args.name}.model"


def _model_stamp(path):
    """Identify a nonempty export without loading a potentially large model."""
    if not path.is_file():
        return None
    stat = path.stat()
    if stat.st_size:
        return stat.st_ino, stat.st_size, stat.st_mtime_ns
    return None


class MaceTrainer(TrainerBase):
    def __init__(
        self,
        structures: Sequence[Structure],
        energies: Sequence[float],
        generate_inputdir: os.PathLike,
        train_inputdir: os.PathLike,
        predict_inputdir: os.PathLike,
        execute_commands: Dict,
        # trainer_type: str,
    ):
        self.structures = structures
        self.energies = energies
        self.generate_inputdir = generate_inputdir
        self.train_inputdir = train_inputdir
        self.predict_inputdir = predict_inputdir
        train_exe = execute_commands["train"]
        self.train_exe = [expand_cmd_path(e) for e in shlex.split(train_exe)]
        self.train_exe.append("--config=input.yaml")
        assert len(self.structures) == len(self.energies)
        self.numdata = len(self.structures)
        self.is_prepared = False
        self.is_trained = False
        self.generate_outputdir = None
        # self.trainer_type = trainer_type

    def prepare(self, latgas_mode=True, st_dir="maceXSF"):
        os.makedirs(st_dir, exist_ok=True)
        for i, (st, energy) in enumerate(zip(self.structures, self.energies)):
            write_training_xsf(
                os.path.join(st_dir, f"structure.{i}.xsf"), st, energy,
                latgas_mode=latgas_mode,
            )

    def generate_run(self, xsfdir="maceXSF", generate_dir="generate"):
        frames = []
        for i in range(self.numdata):
            atoms = xsf_to_ase(os.path.join(xsfdir, f"structure.{i}.xsf"))
            energy = atoms.get_potential_energy()
            # Keep the legacy energy key alongside MACE's default REF_* keys.
            atoms.info["energy_mace"] = energy
            atoms.info["REF_energy"] = energy
            if "forces" in atoms.calc.results:
                atoms.new_array("REF_forces", atoms.get_forces())
            frames.append(atoms)

        if os.path.exists(generate_dir):
            shutil.rmtree(generate_dir)
        # Preserve optional files supplied in the generate input directory.
        if os.path.isdir(self.generate_inputdir):
            shutil.copytree(self.generate_inputdir, generate_dir)
        os.makedirs(generate_dir, exist_ok=True)
        self.generate_dir = generate_dir
        self.generate_outputdir = os.path.abspath(generate_dir)
        io.write(os.path.join(generate_dir, "structure.xyz"), frames, format="extxyz")

    def generate_wait(self):
        interval = 0.1 # sec
        self.is_prepared = False
        if os.path.exists(os.path.join(self.generate_outputdir, "structure.xyz")):
            self.is_prepared = True
        time.sleep(interval)
        if not self.is_prepared:
            raise RuntimeError(f"{self.generate_outputdir}")

    def train(self, train_dir="train"):
        self.is_trained = False
        if not self.is_prepared:
            raise RuntimeError("you have to prepare the trainer before training!")
        train_dir = Path(train_dir).absolute()
        if train_dir.exists():
            shutil.rmtree(train_dir)
        shutil.copytree(self.train_inputdir, train_dir)
        model = _model_path(train_dir, self.train_exe)
        os.rename(Path(self.generate_outputdir) / "structure.xyz", train_dir / "structure.xyz")

        # With swa, MACE also exports the stage-two model, which is its final result.
        exports = (model.with_name(model.stem + "_stagetwo.model"), model)
        # A template or a shared export directory may already contain a model.
        previous = [_model_stamp(path) for path in exports]
        with (train_dir / "stdout").open("w") as fi:
            subprocess.run(
                self.train_exe, cwd=train_dir, stdout=fi, stderr=subprocess.STDOUT, check=True
            )
        for model_path, old in zip(exports, previous):
            stamp = _model_stamp(model_path)
            if stamp is not None and stamp != old:
                break
        else:
            raise RuntimeError(f"MACE did not produce a new, nonempty model at {model}")
        self.train_dir = train_dir
        self.model_path = model_path
        self.model_stamp = stamp
        self.is_trained = True

    def new_baseinput(self, baseinput_dir, train_dir="train"):
        if not self.is_trained:
            raise RuntimeError("you have to train before getting results!")
        if Path(train_dir).resolve() != self.train_dir.resolve():
            raise ValueError(f"Expected the MACE training directory {self.train_dir}")
        if _model_stamp(self.model_path) != self.model_stamp:
            raise RuntimeError(f"MACE model missing or changed since training: {self.model_path}")

        baseinput = Path(baseinput_dir)
        baseinput.mkdir(parents=True, exist_ok=True)
        shutil.copy(self.model_path, baseinput / "deployed.model")
        shutil.copy(self.train_dir / "input.yaml", baseinput)
