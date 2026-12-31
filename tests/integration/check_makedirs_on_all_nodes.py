"""Check shared directory creation and error propagation with two MPI ranks."""

from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from mpi4py import MPI

from abics.util import makedirs_on_all_nodes


def check_file_exists_error(comm, path, **kwargs):
    try:
        makedirs_on_all_nodes(comm, path, **kwargs)
    except RuntimeError as exc:
        message = str(exc)
    else:
        raise AssertionError("Expected directory creation to fail")
    assert "FileExistsError" in message and str(path) in message
    assert len(set(comm.allgather(message))) == 1


comm = MPI.COMM_WORLD
assert comm.size == 2
with (TemporaryDirectory(dir=".") if comm.rank == 0 else nullcontext()) as tmp:
    base = Path(comm.bcast(tmp, root=0)) / "nested" / "baseinput"

    if comm.rank == 0:
        makedirs_on_all_nodes(comm, base)
    else:
        # Rank 1 sees the directory only on its second lookup.
        with patch("os.makedirs") as mkdir, patch(
            "os.path.exists", side_effect=[False, True]
        ) as exists:
            makedirs_on_all_nodes(comm, base)
        mkdir.assert_not_called()
        assert exists.call_count == 2
    assert base.is_dir()

    check_file_exists_error(comm, base)
    makedirs_on_all_nodes(comm, base, exist_ok=True)

    # A regular file must fail even with exist_ok=True.
    blocker = base / "file"
    if comm.rank == 0:
        blocker.touch()
    check_file_exists_error(comm, blocker, exist_ok=True)
