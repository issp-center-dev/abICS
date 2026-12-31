# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# abICS wrapper of SevenNet solver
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

import csv
import os
import shlex
import shutil
import subprocess
import time
import warnings
from pathlib import Path
from typing import Dict, Sequence

import numpy as np
import yaml
from ase import io
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_trainer import TrainerBase
from .util import read_training_xsf as xsf_to_ase, write_training_xsf
from abics.util import expand_cmd_path


class SevennetTrainer(TrainerBase):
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
        self.train_exe.append("input.yaml")
        assert len(self.structures) == len(self.energies)
        self.numdata = len(self.structures)
        self.is_prepared = False
        self.is_trained = False
        self.generate_outputdir = None
        # self.trainer_type = trainer_type

    def prepare(self, latgas_mode=True, st_dir="sevennetXSF"):
        os.makedirs(st_dir, exist_ok=True)
        for i, (st, energy) in enumerate(zip(self.structures, self.energies)):
            write_training_xsf(
                os.path.join(st_dir, f"structure.{i}.xsf"), st, energy,
                latgas_mode=latgas_mode,
            )

    def generate_run(self, xsfdir="sevennetXSF", generate_dir="generate"):
        frames = [
            xsf_to_ase(os.path.join(xsfdir, f"structure.{i}.xsf"))
            for i in range(self.numdata)
        ]
        if os.path.exists(generate_dir):
            shutil.rmtree(generate_dir)
        os.makedirs(generate_dir)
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

    def _check_training_input(self):
        # SevenNet defaults to fitting forces and stress and scaling by force RMS.
        path = os.path.join(self.train_inputdir, "input.yaml")
        with open(path) as f:
            config = yaml.safe_load(f)
        train = config.get("train", {})
        data = config.get("data", {})
        if "epoch" in train and (type(train["epoch"]) is not int or train["epoch"] < 1):
            raise ValueError(f"{path}: train.epoch must be a positive integer")
        if (
            train.get("force_loss_weight") != 0
            or train.get("is_train_stress") is not False
        ):
            raise ValueError(
                f"{path}: energy-only training requires train.force_loss_weight: 0.0 "
                "and train.is_train_stress: false"
            )
        if data.get("data_format_args", {}).get("allow_unlabeled") is not True:
            raise ValueError(f"{path}: set data.data_format_args.allow_unlabeled: true")

        if not train.get("continue", {}).get("checkpoint"):
            scale = data.get("scale")
            if scale == "per_atom_energy_std":
                # SevenNet computes the dataset statistics in single precision.
                per_atom = [e / len(st) for e, st in zip(self.energies, self.structures)]
                if np.ptp(np.asarray(per_atom, dtype=np.float32)) == 0:
                    raise ValueError(
                        f"{path}: constant energy per atom, set data.scale: 1.0"
                    )
            elif isinstance(scale, str) or scale is None or not np.all(
                np.isfinite(scale) & (np.asarray(scale) > 0)
            ):
                raise ValueError(
                    f"{path}: set data.scale: per_atom_energy_std or a positive scale"
                )
        return train

    def train(self, train_dir="train"):
        if not self.is_prepared:
            raise RuntimeError("you have to prepare the trainer before training!")
        self.is_trained = False
        self.train_settings = self._check_training_input()
        train_dir = Path(train_dir).absolute()
        if train_dir.exists():
            shutil.rmtree(train_dir)
        shutil.copytree(self.train_inputdir, train_dir)
        os.rename(
            Path(self.generate_outputdir) / "structure.xyz", train_dir / "structure.xyz"
        )

        # A continuation template may contain old checkpoints and learning curves.
        inputs = {
            p: p.stat().st_mtime_ns for p in train_dir.iterdir() if p.is_file()
        }
        with (train_dir / "stdout").open("w") as fi:
            subprocess.run(
                self.train_exe,
                cwd=train_dir,
                stdout=fi,
                stderr=subprocess.STDOUT,
                check=True,
            )

        self.outputs = {
            p
            for p in train_dir.iterdir()
            if p.is_file() and p.stat().st_mtime_ns != inputs.get(p)
        }
        self.is_trained = True

    def new_baseinput(self, baseinput_dir, train_dir="train"):
        if not self.is_trained:
            raise RuntimeError("you have to train before getting results!")

        train_dir = Path(train_dir).absolute()

        checkpoint = train_dir / "checkpoint_best.pth"
        if checkpoint not in self.outputs:
            # SevenNet train_v2 uses an absolute final epoch. Read the learning
            # curve for its default or for train_v1, which counts from restart.
            epoch = self.train_settings.get("epoch")
            curves = [train_dir / self.train_settings.get("csv_log", "log.csv")]
            if epoch is None:
                curves.extend(train_dir.glob("lc*.csv"))
            for path in curves:
                if path in self.outputs:
                    with path.open() as f:
                        for row in csv.DictReader(f):
                            key = "epoch" if "epoch" in row else "Epoch"
                            epoch = int(row[key])
                    break

            # SevenNet writes checkpoint_0.pth before training starts.
            checkpoint = train_dir / f"checkpoint_{epoch}.pth"
            if not epoch or checkpoint not in self.outputs:
                raise RuntimeError(
                    "SevenNet saved neither checkpoint_best.pth nor a final "
                    f"checkpoint in {train_dir}. Check the validation set or "
                    "set train.per_epoch to 1 to save every epoch."
                )
            warnings.warn(
                f"SevenNet did not save checkpoint_best.pth in {train_dir}. "
                f"Using the final checkpoint {checkpoint.name} for sampling.",
                UserWarning,
                stacklevel=2,
            )

        baseinput = Path(baseinput_dir)
        baseinput.mkdir(parents=True, exist_ok=True)
        shutil.copy(checkpoint, baseinput / "deployed.pth")
        shutil.copy(train_dir / "input.yaml", baseinput)
