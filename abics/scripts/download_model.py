"""Prepare named pretrained models before launching abICS."""

import argparse

import toml

from abics.applications.latgas_abinitio_interface.pretrained import (
    pretrained_models,
    resolve_pretrained_checkpoint,
)
from abics.util import mpi_launcher_environment


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Prepare pretrained sampling and observer models on the login node.",
        usage="%(prog)s {mace,sevennet,chgnet,orb} [MODEL] | %(prog)s input.toml",
    )
    parser.add_argument("source", help="solver name or path to an abICS input file")
    parser.add_argument("model", nargs="?", help="model name (default: solver default)")
    args = parser.parse_args(argv)

    launcher = mpi_launcher_environment()
    if launcher:
        indicators = ", ".join(f"{name}={value}" for name, value in launcher.items())
        parser.error(
            f"MPI launcher environment detected ({indicators}).\n"
            "Run abics_download_model once from a regular shell,\n"
            "outside mpiexec, mpirun, or an MPI-enabled srun session."
        )
    try:
        if args.source.lower() in ("mace", "sevennet", "chgnet", "orb"):
            requests = [(args.source.lower(), args.model)]
        else:
            if args.model is not None:
                parser.error("Specify a solver name before MODEL.")
            requests = pretrained_models(toml.load(args.source))
            if not requests:
                parser.error("No pretrained sampling or observer models in this file.")
        for solver, model in requests:
            path = resolve_pretrained_checkpoint(solver, model, allow_download=True)
            print(f"{solver} {model or '(default)'}: {path}")
    except Exception as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
