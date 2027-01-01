"""Resolve pretrained solver models without starting a calculator or downloading by default."""

from pathlib import Path

from .params import ALParams, DFTParams, native_reference


def _legacy_mace_models():
    # Before mace-torch 0.3.14 the URL table was local to the downloader.
    # 0.3.8 and 0.3.9 shipped a different default checkpoint.
    from importlib.metadata import version

    release = version("mace-torch").split("+")[0]
    patch = int(release.split(".")[2])
    default = "medium" if patch < 10 else "medium-mpa-0"
    filenames = {
        "small": "2023-12-10-mace-128-L0_energy_epoch-249.model",
        "medium": "2023-12-03-mace-128-L1_epoch-199.model",
        "large": "MACE_MPtrj_2022.9.model",
    }
    if patch >= 10:
        filenames.update({
            "small-0b": "mace_agnesi_small.model",
            "medium-0b": "mace_agnesi_medium.model",
            "small-0b2": "mace-small-density-agnesi-stress.model",
            "medium-0b2": "mace-medium-density-agnesi-stress.model",
            "large-0b2": "mace-large-density-agnesi-stress.model",
            "medium-0b3": "mace-mp-0b3-medium.model",
            "medium-mpa-0": "mace-mpa-0-medium.model",
        })
    if patch >= 11:
        filenames["medium-omat-0"] = "mace-omat-0-medium.model"
    return default, filenames


def _mace_checkpoint(name, allow_download):
    from mace.calculators import foundations_models as models

    # The helper downloads on a cache miss. Mirror just its local lookup.
    bundled = Path(models.local_model_path)
    if hasattr(models, "mace_mp_urls"):
        default = "medium-mpa-0"
        filenames = {k: Path(url).name for k, url in models.mace_mp_urls.items()}
        cache = Path(models.get_cache_dir())
    else:
        default, filenames = _legacy_mace_models()
        cache = Path.home() / ".cache/mace"

    if name is None:
        name = default
    if name == default and bundled.is_file():
        return bundled
    if name not in filenames:
        raise ValueError(f"Unknown MACE-MP model {name!r}")
    filename = "".join(c for c in filenames[name] if c.isalnum() or c == "_")
    path = cache / filename
    if allow_download and not path.is_file():
        return Path(models.download_mace_mp_checkpoint(name))
    return path


def _sevennet_checkpoint(name, allow_download):
    from sevenn import _const

    # sevenn.util.pretrained_name_to_path can download to either location.
    # Look up only the selected constant, as older versions ship fewer models.
    key = name.lower().replace("sevennet-", "7net-", 1)
    attr = {
        "7net-0": "SEVENNET_0_11Jul2024",
        "7net-0_11jul2024": "SEVENNET_0_11Jul2024",
        "7net-0_11july2024": "SEVENNET_0_11Jul2024",
        "7net-0_22may2024": "SEVENNET_0_22May2024",
        "7net-l3i5": "SEVENNET_l3i5",
        "7net-mf-0": "SEVENNET_MF_0",
        "7net-mf-ompa": "SEVENNET_MF_ompa",
        "7net-omat": "SEVENNET_omat",
        "7net-omni": "SEVENNET_omni",
        "7net-omni-i8": "SEVENNET_omni_i8",
        "7net-omni-i12": "SEVENNET_omni_i12",
    }.get(key)
    if attr == "SEVENNET_0_11Jul2024" and not hasattr(_const, attr):
        attr = "SEVENNET_0_11July2024"  # SevenNet 0.10.1
    if not attr or not hasattr(_const, attr):
        raise ValueError(f"Unknown model {name!r} for the installed SevenNet version")
    bundled = Path(getattr(_const, attr))
    if bundled.is_file():
        return bundled
    cached = Path.home() / ".cache/sevennet" / bundled.relative_to(_const._prefix)
    if cached.is_file():
        return cached
    if str(bundled) not in getattr(_const, "CHECKPOINT_DOWNLOAD_LINKS", {}):
        raise FileNotFoundError(f"Missing bundled SevenNet model {name!r}. Reinstall sevenn.")
    if allow_download:
        from sevenn.util import pretrained_name_to_path

        return Path(pretrained_name_to_path(name))
    return cached


def _chgnet_checkpoint(name, allow_download):
    import chgnet

    # CHGNet.load selects a bundled file and applies version-specific options.
    if name not in ("0.3.0", "0.2.0", "r2scan"):
        raise ValueError(f"Unknown CHGNet model {name!r}")
    directory = Path(chgnet.__file__).parent / "pretrained" / name
    path = next(directory.glob("*.pth.tar"), None)
    if path is None:
        raise FileNotFoundError(f"Missing bundled CHGNet model {name!r}. Reinstall chgnet.")
    return path


DEFAULT_ORB_MODEL = "orb-v3-conservative-20-omat"


def orb_loader(name):
    from orb_models.forcefield.pretrained import ORB_PRETRAINED_MODELS

    # Only periodic force fields, excluding molecular and dispersion-only models.
    if name not in ORB_PRETRAINED_MODELS or not (
        name.endswith(("-omat", "-mpa", "-v2")) and name.startswith("orb-")
    ):
        raise ValueError(f"Unknown or unsupported Orb model {name!r}")
    return ORB_PRETRAINED_MODELS[name]


def _orb_checkpoint(name, allow_download):
    from inspect import signature

    from cached_path import (
        cached_path, find_latest_cached, get_cache_dir, resource_to_filename,
    )

    # Use the installed Orb release's URL and cache, without a network
    # freshness check during sampling.
    url = signature(orb_loader(name)).parameters["weights_path"].default
    cached = find_latest_cached(url)
    if cached is not None:
        return cached
    if allow_download:
        return cached_path(url)
    return get_cache_dir() / resource_to_filename(url)


_MODELS = {
    "orb": (DEFAULT_ORB_MODEL, _orb_checkpoint),
    "mace": (None, _mace_checkpoint),
    "sevennet": ("7net-0", _sevennet_checkpoint),
    "chgnet": ("0.3.0", _chgnet_checkpoint),
}


def resolve_pretrained_checkpoint(solver, model_name=None, *, allow_download=False):
    """Return an absolute path. Only abics_download_model may request a download."""
    solver = solver.lower()
    if solver not in _MODELS:
        raise ValueError(f"Unsupported pretrained solver {solver!r}")
    default, lookup = _MODELS[solver]
    name = model_name if model_name is not None else default
    path = lookup(name, allow_download)
    if not path.is_file():
        command = f"abics_download_model {solver}" + (f" {name}" if name else "")
        raise FileNotFoundError(
            f"Missing local {solver} model {name or '(default)'} ({path}). "
            f"Run '{command}' once on the login node "
            "and make the checkpoint visible to all compute nodes."
        )
    with path.open("rb") as checkpoint:
        if not checkpoint.read(1):
            raise ValueError(f"Empty checkpoint: {path}")
    return str(path.resolve())


def pretrained_models(params_root, *, include_reference=False):
    """Collect distinct model requests for sampling and optionally reference generation."""
    sections = [params_root.get("sampling", {}).get("solver", {})]
    if "ensemble" not in params_root:
        sections.extend(params_root.get("observer", {}).get("solver", []))
    requests = []
    for section in sections:
        solver = section.get("type", "").lower()
        if solver in _MODELS:
            params = DFTParams.from_dict(section)
            if params.use_pretrained:
                requests.append((solver, params.pretrained))
    mlref = params_root.get("mlref", {})
    if include_reference and native_reference(mlref):
        params = ALParams.from_dict(mlref["solver"])
        if params.use_pretrained:
            requests.append((params.solver.lower(), params.pretrained))
    return list(dict.fromkeys(requests))


def check_pretrained_models(comm, params_root):
    """Stop all ranks before solver setup if any node lacks a requested model."""
    requests = pretrained_models(params_root)
    if not requests:
        return
    error = None
    try:
        for solver, name in requests:
            resolve_pretrained_checkpoint(solver, name)
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    for rank, message in enumerate(comm.allgather(error)):
        if message:
            raise RuntimeError(f"Pretrained model unavailable on rank {rank}: {message}")
