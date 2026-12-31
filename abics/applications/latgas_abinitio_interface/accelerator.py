"""Select optional MLIP kernels without changing the process environment."""

import os
import warnings
from importlib.metadata import version
from inspect import signature


_ACCELERATORS = {"sevennet": ("cueq", "oeq", "flash"), "mace": ("cueq",)}


def select_accelerator(solver, requested, device):
    """Validate a solver section without importing GPU packages on the login node."""
    supported = _ACCELERATORS.get(solver, ())
    if requested is not None and requested not in ("none", *supported):
        choices = ", ".join(("none", *supported))
        raise ValueError(f"Invalid accelerator for {solver}. Choose from {choices}")
    if solver == "sevennet":
        # SevenNetCalculator ORs its flags with the environment. Do not let a
        # process-wide setting silently override an individual solver.
        enabled = [key for key in supported if os.getenv(f"SEVENNET_ENABLE_{key.upper()}") == "1"]
        if len(enabled) > 1:
            raise ValueError("Enable only one SevenNet accelerator via SEVENNET_ENABLE_*")
        if enabled:
            if requested is not None and requested != enabled[0]:
                raise ValueError(f"accelerator={requested!r} conflicts with SEVENNET_ENABLE_{enabled[0].upper()}=1")
            requested = enabled[0]
    if requested in (None, "none"):
        return None
    if not isinstance(device, str) or device.partition(":")[0] != "cuda":
        raise ValueError(f"accelerator={requested!r} requires a CUDA device")
    return requested


def accelerator_versions(params):
    """Check the runtime before building a model and identify the kernels for restart."""
    key = params.accelerator
    if key is None:
        return {}
    import torch

    device = torch.device(params.device)
    if (device.index or 0) >= torch.cuda.device_count():
        raise ValueError(f"CUDA device {device} unavailable for accelerator={key!r}")
    try:
        if key == "cueq":
            import cuequivariance_ops_torch
            import cuequivariance_torch

            if params.solver.lower() == "sevennet":
                from sevenn.nn.cue_helper import is_cue_available

                if not is_cue_available():
                    raise ImportError("SevenNet cannot use cuEquivariance")
            return {"cuequivariance": cuequivariance_torch.__version__,
                    "cuequivariance_ops": cuequivariance_ops_torch.__version__}
        if key == "flash":
            import flashTP_e3nn
            from sevenn.nn.flash_helper import is_flash_available

            if not is_flash_available():
                raise ImportError("SevenNet cannot use FlashTP")
            return {"flashTP": flashTP_e3nn.__version__}

        from sevenn.nn.oeq_helper import is_oeq_available

        if not is_oeq_available():
            raise ImportError("SevenNet cannot use OpenEquivariance")
        return {"openequivariance": version("openequivariance")}
    except (ImportError, OSError) as exc:
        raise ValueError(f"Cannot use accelerator={key!r} with {params.solver}. "
                         "Check the accelerator installation and CUDA support.") from exc


def check_accelerators(comm, params_root):
    """Stop all ranks before solver setup if any node cannot use a requested accelerator."""
    from .params import DFTParams

    sections = [params_root.get("sampling", {}).get("solver", {})]
    if "ensemble" not in params_root:
        sections.extend(params_root.get("observer", {}).get("solver", []))
    # The same on every rank, so that all ranks take part in the exchange below.
    sections = [s for s in sections if s.get("type", "").lower() in _ACCELERATORS]
    if not sections:
        return
    error = None
    try:
        for section in sections:
            accelerator_versions(DFTParams.from_dict(section))
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    # A rank that failed alone would leave the others waiting in their next collective.
    for rank, message in enumerate(comm.allgather(error)):
        if message:
            raise RuntimeError(f"Accelerator unavailable on rank {rank}: {message}")


def build_calculator(factory, accelerator, **options):
    """Construct an ASE or TorchSim calculator without silently losing acceleration."""
    if accelerator is None:
        return factory(**options)
    # Older calculators may accept arbitrary kwargs and silently ignore flags.
    flag = f"enable_{accelerator}"
    if flag not in signature(factory).parameters:
        raise ValueError(f"The installed {factory.__name__} does not support accelerator={accelerator!r}")
    with warnings.catch_warnings():
        # SevenNet can fall back even with the extension installed, e.g. for
        # checkpoints with biased linear layers.
        warnings.filterwarnings("error", message=".*fallback to e3nn", module=r"sevenn\..*")
        try:
            return factory(**options, **{flag: True})
        except UserWarning as exc:
            raise ValueError(f"Cannot use accelerator={accelerator!r} with this model: {exc}") from exc
