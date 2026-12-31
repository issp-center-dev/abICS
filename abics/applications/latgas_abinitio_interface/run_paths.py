"""Solver argument path handling, without importing or initializing MPI."""

import os


def relative_to(arg: str, directory: str, *, include_directory=True) -> str:
    """Return ``arg`` relative to ``directory`` if it is a path inside it."""
    if os.path.isabs(arg):
        directory = os.path.abspath(directory)
        if (include_directory or os.path.abspath(arg) != directory) and (
            os.path.commonpath([os.path.abspath(arg), directory]) == directory
        ):
            return os.path.relpath(arg, directory)
    return arg
