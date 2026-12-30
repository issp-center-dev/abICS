# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# abICS wrapper of CHGNet solver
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

import logging
import os
import pathlib
import shutil
import time
from typing import Dict, Sequence

import numpy as np
import torch
import yaml
from ase import io
from chgnet.data.dataset import get_train_val_test_loader
from chgnet.model.model import CHGNet
from chgnet.trainer import Trainer
from pymatgen.core import Structure

from abics.applications.latgas_abinitio_interface.base_trainer import TrainerBase
from .util import read_training_xsf as xsf_to_ase, write_training_xsf

logger = logging.getLogger(__name__)


@torch.no_grad()
def _fit_atomref(model, train_loader, *, finetuning):
    """Fit per-atom energies from scratch or correct the pretrained model's residuals."""
    atomref = model.composition_model
    indices = train_loader.sampler.indices
    if len(indices) == 0:
        raise ValueError("CHGNet needs at least one training structure")
    graphs = []
    fractions = np.zeros((len(indices), atomref.max_num_elements))
    energies = np.empty(len(indices))
    for row, index in enumerate(indices):
        graph, labels = train_loader.dataset[index]
        graphs.append(graph)
        numbers = graph.atomic_number.numpy()
        counts = np.bincount(numbers - 1, minlength=atomref.max_num_elements)
        fractions[row] = counts / len(numbers)
        energies[row] = labels["e"]

    if finetuning:
        # predict_graph switches to evaluation mode and returns a dict for one graph.
        was_training = model.training
        try:
            predictions = model.predict_graph(
                graphs, task="e", batch_size=train_loader.batch_size
            )
        finally:
            model.train(was_training)
        if isinstance(predictions, dict):
            predictions = [predictions]
        energies -= [float(p["e"]) for p in predictions]
        if not np.isfinite(energies).all():
            raise ValueError("Non-finite CHGNet energy residual while fitting AtomRef")

    # Solve directly in float64. CHGNet 0.4.2 forms float32 normal equations,
    # which can be unstable even for a single repeated composition.
    weights, _, rank, _ = np.linalg.lstsq(fractions, energies, rcond=None)
    reference = atomref.fc.weight
    fit = reference.new_tensor(weights[None, :])
    if finetuning:
        # The minimum-norm correction preserves unconstrained reference energies.
        reference.add_(fit)
    else:
        reference.copy_(fit)
    n_elements = np.count_nonzero(fractions.any(axis=0))
    logger.info(
        "CHGNet AtomRef composition matrix rank %d for %d elements", rank, n_elements
    )
    if rank < n_elements:
        logger.info(
            "Individual elemental energies are underdetermined. For grand-canonical "
            "sampling, include training data spanning the intended composition changes."
        )


class CHGNetTrainer(TrainerBase):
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
        assert len(self.structures) == len(self.energies)
        self.numdata = len(self.structures)
        self.is_prepared = False
        self.is_trained = False
        self.generate_outputdir = None
        self.chgnet_params = {
            "finetuning" : True,
            "batch_size" : 4,
            "train_ratio" : 0.9,
            "val_ratio" : 0.05,
            "learning_rate" : 1e-2,
            "epochs" : 5,
            "model_params" : {
                "atom_fea_dim" : 64
            }
        }
        yaml_file = os.path.join(train_inputdir, "input.yaml")
        with open(yaml_file, "r") as f:
            self.chgnet_params.update(yaml.safe_load(f))
        if not isinstance(self.chgnet_params["finetuning"], bool):
            raise ValueError("finetuning must be a boolean")
        self.chgnet_params.setdefault("fit_atomref", not self.chgnet_params["finetuning"])
        if not isinstance(self.chgnet_params["fit_atomref"], bool):
            raise ValueError("fit_atomref must be a boolean")
        if "mlp_hidden_dims" in self.chgnet_params["model_params"].keys():
            self.chgnet_params["model_params"]["mlp_hidden_dims"] = tuple(self.chgnet_params["model_params"]["mlp_hidden_dims"])
        # self.trainer_type = trainer_type

    def prepare(self, latgas_mode=True, st_dir="chgnetXSF"):
        os.makedirs(st_dir, exist_ok=True)
        for i, (st, energy) in enumerate(zip(self.structures, self.energies)):
            write_training_xsf(
                os.path.join(st_dir, f"structure.{i}.xsf"), st, energy,
                latgas_mode=latgas_mode,
            )

    def generate_run(self, xsfdir="chgnetXSF", generate_dir="generate"):
        # prepare generate
        xsfdir = str(pathlib.Path(xsfdir).resolve())
        if os.path.exists(generate_dir):
            shutil.rmtree(generate_dir)
        # The generate step only writes the training data, so its input
        # directory is optional.
        if os.path.isdir(self.generate_inputdir):
            shutil.copytree(self.generate_inputdir, generate_dir)
        os.makedirs(generate_dir, exist_ok=True)
        self.generate_dir = generate_dir
        frames = [
            xsf_to_ase(os.path.join(xsfdir, f"structure.{i}.xsf"))
            for i in range(self.numdata)
        ]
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
        data_path = os.path.join(train_dir, "structure.xyz")
        os.rename(os.path.join(self.generate_outputdir, "structure.xyz"), data_path)

        if self.chgnet_params["finetuning"]:
            chgnet = CHGNet.load()
        else:
            chgnet = CHGNet(**self.chgnet_params["model_params"])
            if (
                not chgnet.is_intensive
                or chgnet.composition_model is None
                or not chgnet.composition_model.is_intensive
            ):
                raise ValueError(
                    "CHGNet training requires per-atom energies and an intensive AtomRef"
                )

        # StructureData requires forces. Supply the loader with graph/label pairs
        # directly, using the same neighbor cutoffs as the deployed model.
        dataset = []
        for i, atoms in enumerate(io.iread(data_path)):
            structure = Structure(
                lattice=atoms.get_cell(),
                species=atoms.get_chemical_symbols(),
                coords=atoms.get_positions(),
                coords_are_cartesian=True,
            )
            graph = chgnet.graph_converter(structure, graph_id=i, mp_id=i)
            dataset.append((graph, {"e": atoms.get_potential_energy() / len(atoms)}))

        train_loader, val_loader, test_loader = get_train_val_test_loader(
            dataset,
            batch_size=self.chgnet_params["batch_size"],
            train_ratio=self.chgnet_params["train_ratio"],
            val_ratio=self.chgnet_params["val_ratio"],
        )
        if len(val_loader) == 0:
            raise ValueError(
                "Empty CHGNet validation set. Increase val_ratio "
                "or provide more training structures."
            )
        if self.chgnet_params["fit_atomref"]:
            _fit_atomref(
                chgnet, train_loader, finetuning=self.chgnet_params["finetuning"]
            )
        trainer = Trainer(
            model=chgnet,
            targets="e",
            optimizer="Adam",
            criterion="MSE",
            learning_rate=self.chgnet_params["learning_rate"],
            epochs=self.chgnet_params["epochs"],
        )
        trainer.train(
            train_loader, val_loader, test_loader,
            save_dir=os.path.join(train_dir, "chgnet_out"),
            train_composition_model=False,
        )
        self.is_trained = True

    def new_baseinput(self, baseinput_dir, train_dir = "train"):
        if not self.is_trained:
            raise RuntimeError("you have to train before getting results!")

        baseinput = str(pathlib.Path(baseinput_dir).resolve())
        os.makedirs(baseinput, exist_ok=True)
        shutil.copy(os.path.join(train_dir,"input.yaml"),baseinput)
        os.chdir(train_dir)
        # Search for bestE_*.pth.tar in the chgnet_out directory and copy the 0th as deployed.pth.tar
        bestE_files = [f for f in os.listdir("chgnet_out") if f.startswith("bestE")]
        shutil.copy(os.path.join("chgnet_out",bestE_files[0]),os.path.join(baseinput,"deployed.pth.tar"))
        os.chdir(pathlib.Path(os.getcwd()).parent)
