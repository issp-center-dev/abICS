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

import os
import pathlib
import shlex
import shutil
import subprocess
import time
from typing import Dict, Sequence

import numpy as np
import yaml
from ase import Atoms, io
from ase.calculators.singlepoint import SinglePointCalculator
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_trainer import TrainerBase
from abics.util import expand_cmd_path


def xsf_to_ase(xsf):
    atoms = io.read(xsf)
    with open(xsf) as f:
        energy = float(f.readline().split()[4])
    if not np.isfinite(energy):
        raise ValueError(f"Non-finite reference energy in {xsf}")
    atoms.calc = SinglePointCalculator(atoms, energy=energy)
    return atoms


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
            # Write only the lattice geometry. The energy refers to the relaxed structure.
            atoms = Atoms(
                symbols=[site.specie.symbol for site in st],
                positions=st.cart_coords,
                cell=st.lattice.matrix,
                pbc=True,
            )
            with open(os.path.join(st_dir, f"structure.{i}.xsf"), "w") as f:
                f.write(f"# total energy = {energy} eV\n\n")
                io.write(f, atoms, format="xsf")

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

    def train(self, train_dir="train"):
        if not self.is_prepared:
            raise RuntimeError("you have to prepare the trainer before training!")
        self._check_training_input()
        if os.path.exists(train_dir):
            shutil.rmtree(train_dir)
        shutil.copytree(self.train_inputdir, train_dir)
        os.chdir(train_dir)

        os.rename(
            os.path.join(self.generate_outputdir, "structure.xyz"),
            os.path.join(os.getcwd(), "structure.xyz"),
        )

        with open(os.path.join(os.getcwd(), "stdout"), "w") as fi:
            subprocess.run(
                self.train_exe, stdout=fi, stderr=subprocess.STDOUT, check=True
            )
        os.chdir(pathlib.Path(os.getcwd()).parent)
        self.is_trained = True

    def new_baseinput(self, baseinput_dir, train_dir = "train"):
        if not self.is_trained:
            raise RuntimeError("you have to train before getting results!")

        baseinput = str(pathlib.Path(baseinput_dir).resolve())
        os.makedirs(baseinput, exist_ok=True)
        shutil.copy(os.path.join(train_dir,"input.yaml"),baseinput)
        os.chdir(train_dir)
        # Use the checkpoint of the last epoch (checkpoint_<N>.pth). SevenNet
        # also writes checkpoint_best.pth, which is used only when no numbered
        # checkpoint exists.
        checkpoint_nums = []
        for f in os.listdir():
            if f.startswith("checkpoint_") and f.endswith(".pth"):
                num = f[len("checkpoint_"):-len(".pth")]
                if num.isdigit():
                    checkpoint_nums.append(int(num))
        if checkpoint_nums:
            checkpoint_file = f"checkpoint_{max(checkpoint_nums)}.pth"
        elif os.path.exists("checkpoint_best.pth"):
            checkpoint_file = "checkpoint_best.pth"
        else:
            raise RuntimeError("no SevenNet checkpoint file found in " + os.getcwd())
        #subprocess.run(["sevenn_get_model", checkpoint_file], check=True)
        #shutil.copy("deployed_serial.pt", os.path.join(baseinput, "deployed.pt"))
        shutil.copy(checkpoint_file, os.path.join(baseinput, "deployed.pth"))
        os.chdir(pathlib.Path(os.getcwd()).parent)
