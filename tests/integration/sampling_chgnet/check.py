import os
import numpy as np

# The run must have produced the RXMC temperature file and per-replica observables.
assert os.path.exists("kTs.npy"), "kTs.npy was not produced"

obs = np.loadtxt(os.path.join("0", "obs.dat"))
obs = np.atleast_2d(obs)
assert obs.shape[0] >= 1, "no samples were recorded in 0/obs.dat"

# The exact total energy depends on the pretrained model version.
# Check the energy column for finite, negative values for this structure.
energy = obs[:, 3]
assert np.all(np.isfinite(energy)), "non-finite energies in obs.dat"
assert np.all(energy < 0.0), "expected negative total energies for MgAl2O4"

# Both solvers evaluate the same unperturbed structures with the same model.
assert not os.path.exists("baseinput")
assert not os.path.exists("observer-only")
np.testing.assert_allclose(obs[:, 4], energy, rtol=1e-6)
expected = np.loadtxt("energy.dat")[:, :2]
for path in ("sampling_observer_energy.dat", "observer_energy.dat"):
    np.testing.assert_allclose(np.loadtxt(path)[:, :2], expected, rtol=1e-6)

print("OK")
