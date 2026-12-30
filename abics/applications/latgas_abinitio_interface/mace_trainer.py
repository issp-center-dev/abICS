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

import os
import pathlib
import shlex
import shutil
import subprocess
import time
from typing import Dict, Sequence

import yaml
from ase import io
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_trainer import TrainerBase
from abics.util import expand_cmd_path
from .util import read_training_xsf as xsf_to_ase, write_training_xsf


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

    def train(self, train_dir = "train"):
        if not self.is_prepared:
            raise RuntimeError("you have to prepare the trainer before training!")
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
        with open("input.yaml", "r") as yml:
            yaml_dic = yaml.safe_load(yml)
        runname = yaml_dic["name"]
        shutil.copy("{}.model".format(runname),os.path.join(baseinput,"deployed.model"))
        os.chdir(pathlib.Path(os.getcwd()).parent)
