"""A cache miss on one rank must stop every rank before sampling starts."""

from unittest.mock import patch

from mpi4py import MPI

from abics.applications.latgas_abinitio_interface import pretrained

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
