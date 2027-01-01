# Validation record

[Beginner tutorial](../README.md) · [日本語](validation.ja.md)

## Environments and scope

The SevenNet-Omni example used Python 3.12.16, PyTorch 2.8.0+cu126,
SevenNet 0.13.0, ASE 3.29.0, mpi4py 4.1.2 and one NVIDIA RTX 6000 Ada GPU.
We built upstream ænet 2.0.5 at `8f35990f5e3dd6cb296b953448cb11694d0cff3d`.

## Two cycles with abics_al

The figures use a run with `7net-omni`, `modal = "mpa"` and sequential ASE.
We used the same 0.01 Å initial displacement and variable-cell FIRE and
BFGS stages as in the guide. We set `seed = 12345` in both `[mlref]` and
`[sampling]` for this run. The tutorial leaves these seeds unset, and
ænet training also varies between runs. All 80 reference structures
converged and mapped back onto the lattice.

Each of the eight replicas ran 6,400 Monte Carlo steps per cycle and saved
400 samples. We used the temperature exchange histories to reproduce the
reported means from the last 200 samples at each temperature. Error bars
show the estimated errors in `DOI.dat`. They do not account for all time
correlations. The largest change in this run occurred at 800 K, where
the DOI fell from 0.24125 to 0.053125. The curves are still changing.

![Mean degree of inversion at eight temperatures for both cycles](doi-two-cycles.png)

AL1 evaluated the first model. We also enabled `evaluate_final_model = true`
in `[al]` to evaluate the second model in AL2, equivalent to the optional
[extra reference step](reference.md#evaluate-the-second-model). All 40
additional relaxations converged. The two models were evaluated on different
samples. Errors are in eV per 56-atom cell.

| Model | Samples | Root mean square error | Mean absolute error | Largest absolute error |
| --- | --- | ---: | ---: | ---: |
| First | MC0 → AL1 | 0.17166 | 0.12004 | 0.48466 |
| Second | MC1 → AL2 | 0.06481 | 0.05397 | 0.14804 |

![Predicted and relaxed energies for the first and second models](energy-correlation.png)

## SevenNet performance

For the same 40 perturbed spinel configurations we timed reference calculations
on RTX 6000 Ada GPUs. Times include loading the model and file I/O. TorchSim
0.6.0 used batches of eight with `TORCHDYNAMO_DISABLE=1`. Memory is the peak allocation reported by PyTorch.

| SevenNet-Omni | ASE | TorchSim | TorchSim memory |
| --- | ---: | ---: | ---: |
| Default | 172.6 s | 168.7 s | 15.61 GiB |
| FlashTP 0.1.0 | 83.8 s | 24.5 s | 2.51 GiB |
| cuEquivariance 0.9.1, first use | 441.0 s | 417.2 s | 2.45 GiB |
| cuEquivariance 0.9.1, warmed | 104.1 s | 29.7 s | 2.45 GiB |

For this workload, ASE without acceleration used 2.16 GiB and took about
as long as plain TorchSim. See [optional GPU acceleration](reference.md#optional-gpu-acceleration)
to try the faster combinations. Timings depend on the hardware and kernel cache.

## Orb benchmark

In a separate two-cycle run with Orb 0.7.0 and TorchSim 0.6.0, all 80
training structures converged and mapped to lattice sites. Rerunning the
completed driver left the DOI files, reference manifests and progress file
unchanged. In a copy, we removed one completion marker and reduced the
batch size from eight to four. Only that structure was recalculated and
its energy was unchanged. We also checked a ten-structure CPU run with
ASE and 40 reference calculations with the standalone TorchSim script.

We compared the two Orb v3 conservative OMAT checkpoints on the **same 40
perturbed AL0 inputs**. Each run used the tutorial's variable-cell FIRE and
BFGS stages, `float32-highest`, batches of eight and one RTX 6000 Ada.
The table reports the median of three timed runs per model after an
eight-structure warm-up. Timings include GPU synchronization and exclude model
loading and file I/O. One additional timing that overlapped another GPU
calculation was excluded and repeated. Memory is peak PyTorch allocation.

| Checkpoint | Time for 40 structures | Memory | Converged per run |
| --- | ---: | ---: | ---: |
| `orb-v3-conservative-20-omat` | 11.21 s | 764 MiB | 40/40 |
| `orb-v3-conservative-inf-omat` | 28.05 s | 2,846 MiB | 40/40 |

ASE independently rechecked all 40 final geometries from the first timed
run of each model. Maximum forces including the cell stayed below 0.04 eV/Å.
The largest energy discrepancy with the same model was 0.000046 eV per cell.

We also compared single and batched predictions on fixed geometries. On
the ideal lattice, the 20-neighbor model selected different neighbors at
86 of 2,240 sites. The maximum energy difference was 0.114 meV/atom.
The `inf` model included 87–88 neighbors per site here, with no changes
in neighbor selection and a maximum difference of 0.00075 meV/atom.
With the tutorial's initial displacements, changing the batch size left
each model's neighbors unchanged. For both models the maximum energy
difference between single and batched calls was below 0.001 meV/atom.

The two Orb checkpoints have different weights. In the first runs the mean energy difference (inf minus 20) was
−3.547 meV/atom. After subtracting this offset, the RMS difference was
0.292 meV/atom. This comparison measures cost and consistency.
It does not determine which model is closer to first-principles energies.

## Earlier standalone results

The checks below used the [external scripts](../standalone/README.md) or
earlier versions of them. The seven-cycle study is a separate calculation.

### Upstream integration check

On 2026-11-12, the example in the abICS develop checkout was run end to end
against upstream ænet commit `8f35990f5e3dd6cb296b953448cb11694d0cff3d`
(version 2.0.5), built with CMake and GNU Fortran 12.3. All 80 references across
two cycles converged and mapped successfully. Both eight-replica, 6,400-step
Monte Carlo runs completed, producing finite 8-temperature result tables and
400 saved samples per replica. The ASE alternative also converged on two
56-atom inputs on CPU. Model weights were read from a local checkpoint.

The abICS unit suite passed: 60 tests, with five unavailable NequIP tests
skipped. The six example tests passed with its optional packages installed;
without those packages, the observer test passed and the five TorchSim tests
skipped. Bilingual command parity, relative links, and shell syntax were also
checked.

The ænet input-generation step was also checked with
`abics_gen_aenet_input input.toml`. Generated descriptor and training settings
match the former bundled templates; the prediction file lists Al and Mg in
sorted order. Using these generated files, all 40 previously validated AL0
reference structures mapped successfully, upstream ænet 2.0.5 completed 500
training iterations, and a subsequent energy prediction was finite. The three
input-generator unit tests also passed. This check reused reference structures
and did not repeat the Orb relaxations or Monte Carlo runs.

### Batched relaxation checks

On eight identical 56-atom inputs, compared with individual inference, the
maximum energy difference was 1.53 × 10⁻⁵ eV and the maximum force-component
difference was 2.98 × 10⁻⁶ eV/Å. Independent ASE reevaluation of 80 saved relaxed
structures differed from their saved energies by at most 3.05 × 10⁻⁵ eV.

A warmed benchmark used the same eight structures, model, precision, cell
filter, and optimizer. Three repeats in alternating order gave median times of
10.064 s for batch size 1 and 1.939 s for batch size 8 (5.19× speedup).
Model loading and file I/O were excluded. These are workload-specific timings,
not a comparison between different model versions or an expected speedup on
all hardware. Peak PyTorch-allocated memory in the 40-structure batched run was
0.747 GiB, excluding CUDA context and other non-PyTorch allocations.

An intentionally truncated optimization returned nonzero, preserved the input
structures, and wrote no `energy.dat` for either unconverged structure. Unit
tests also exercise mixed successful/failed batches, non-finite results,
existing-output protection, invalid tolerances, and the DOI observer. At the time of that check, tests
requiring TorchSim skipped when those optional dependencies were absent.

### Output-handling regression checks (2026-12-22)

The standalone example imported PyTorch, TorchSim, and Orb only when loading or running
an actual model. Ten example tests covered the DOI observer, mocked batched
outputs, and the ASE output path without these packages or model downloads.
The dedicated `umlp-example-cpu` CI job installed Python 3.12 and ASE 3.29.0 and
ran these tests. Other installations without ASE (or on Python 3.9) still
skip the output tests.

ASE failures with NaN or infinite energy now retain the input, save the last
structure and a JSON diagnostic (`energy_eV: null` plus `failure_reason`),
and write no `energy.dat`. Regression cases cover NaN, both infinities,
finite unconverged results, successful results, and existing-output protection.
The test calculators and optimizers are mocked: these checks do not repeat
Orb relaxation, ænet training, or Monte Carlo sampling.

## DOI convergence

The earlier Orb study with a 56-atom cell completed seven active learning cycles and
280 reference calculations. All reference relaxations converged and mapped
onto the lattice. Additional cycles used 25,600 MC steps per replica and
MPI ænet training. The last three maximum DOI changes across all eight
temperatures were 0.01781, 0.01250, and 0.01031.

The preselected criteria required changes <=0.02 for three consecutive updates
and correlation-aware standard errors <=0.01 in the last four models.
For independent validation, the model was frozen and two different random
seeds were used. An initial 25,600-step check differed by 0.02141 at 1,600 K,
so both runs were extended to 51,200 steps per replica. The final maximum
between-chain difference was 0.01320; the mean differed from the last active
learning cycle by at most 0.00953. Maximum per-chain blocked standard errors
were 0.00537 and 0.00595. The maximum combined standard error was 0.00388.

Temperature histories were used to reconstruct each temperature's DOI series.
The first half was discarded. The standard error was the largest batch-means
estimate over dyadic block sizes retaining at least eight blocks. Retained-half
stationarity and cold–hot–cold round trips were also checked.

| Temperature (K) | Mean DOI | Combined blocked SE |
| --- | --- | --- |
| 600 | 0.00668 | 0.00084 |
| 800 | 0.05320 | 0.00328 |
| 1000 | 0.12746 | 0.00388 |
| 1200 | 0.20277 | 0.00357 |
| 1400 | 0.25652 | 0.00327 |
| 1600 | 0.30164 | 0.00309 |
| 1800 | 0.33504 | 0.00303 |
| 2000 | 0.37375 | 0.00348 |

These are operational checks for this cell, UMLP, and on-lattice model.
They do not establish convergence with cell size, the accuracy of the UMLP,
or agreement with experiment. Two cycles in the beginner guide demonstrate
execution and are not a converged reference curve.

![DOI convergence across learning cycles](doi-convergence.png)
