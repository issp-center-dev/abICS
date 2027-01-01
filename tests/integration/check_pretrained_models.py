"""Rank-local solver setup failures must stop all ranks together."""

import os
from pathlib import Path
from unittest.mock import patch

import toml
from mpi4py import MPI

from abics.applications.latgas_abinitio_interface import accelerator, pretrained
from abics.scripts.main_dft_latgas import main_dft_latgas
from abics.scripts.postproc_dft_latgas import postproc_dft_latgas

comm = MPI.COMM_WORLD
assert comm.size == 2
params = {"observer": {"solver": [{"type": "mace", "pretrained": "small"}]}}
with patch.object(pretrained, "resolve_pretrained_checkpoint") as resolve:
    if comm.rank == 1:
        resolve.side_effect = FileNotFoundError("missing checkpoint")
    try:
        pretrained.check_pretrained_models(comm, params)
    except RuntimeError as exc:
        message = str(exc)
    else:
        raise AssertionError("All ranks should fail")
    resolve.assert_called_once_with("mace", "small")
    assert "rank 1" in message and "missing checkpoint" in message
    assert len(set(comm.allgather(message))) == 1

# Exercise the entry points: parsing either solver before the collective
# would let rank 1 exit while rank 0 waits. No GPU is needed for this test.
env = {
    "SEVENNET_ENABLE_FLASH": str(comm.rank),
    "SEVENNET_ENABLE_CUEQ": "0",
    "SEVENNET_ENABLE_OEQ": "0",
}
solver = {"type": "sevennet", "device": "cuda", "accelerator": "cueq"}
with patch.dict(os.environ, env), patch.object(accelerator, "accelerator_versions", return_value={}):
    for run in (main_dft_latgas, postproc_dft_latgas):
        for section in ("sampling", "observer"):
            params = toml.load(Path(__file__).parent / "active_learn_aenet" / "input.toml")
            params[section] = dict(params.get(section, {}), solver=solver if section == "sampling" else [solver])
            try:
                run(params)
            except RuntimeError as exc:
                message = str(exc)
            else:
                raise AssertionError(f"{run.__name__} accepted conflicting {section} settings")
            assert "rank 1" in message and "SEVENNET_ENABLE_FLASH=1" in message, message
            assert len(set(comm.allgather(message))) == 1
