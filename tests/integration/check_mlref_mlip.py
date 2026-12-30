"""Re-evaluate two static samples per replica using the same pretrained model."""

import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import toml


params = toml.load("input.toml")
sampling = params["sampling"]
solver = sampling["solver"].copy()
solver.pop("base_input_dir")
params["mlref"] = dict(exec_mode="integrated", nreplicas=sampling["nreplicas"], ndata=2, solver=solver)
params["train"] = dict(type="aenet", exe_command={})
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    for rank in range(sampling["nreplicas"]):
        shutil.copytree(str(rank), root / "MC0" / str(rank))
    (root / "ALloop.progress").write_text("AL0\ntrain\nMC0\n")
    (root / "input.toml").write_text(toml.dumps(params))
    subprocess.run(["abics_mlref", "input.toml"], check=True, cwd=root)
    for rank in range(sampling["nreplicas"]):
        rows = np.loadtxt(root / "AL1" / str(rank) / "energy_corr.dat")
        assert rows.shape == (2, 3) and np.isfinite(rows).all()
        np.testing.assert_allclose(rows[:, 1], rows[:, 0], rtol=1e-6, atol=1e-4)
print(solver["type"], "reference energies match sampling")
