# DPDM research extension implementation report

> Historical implementation report. The independent audit and current scientific
> status are in [SCIENTIFIC_AUDIT.md](SCIENTIFIC_AUDIT.md). In particular, the main
> ALMA example now uses an explicitly synthetic 20 K hydrostatic profile; the old
> cold extrapolation is preserved as `alma_settling_historical.toml`. Numbers below
> describe the previous implementation phase and are not silently relabeled as
> physically validated results.

Date: 2026-11-09. Existing repository modified in place; no remote push, external
repository rewrite, or invented Belmondo/ALMA dataset. This delivers functional
**reduced computational components in all five directions**, with numerical
verification. The full research program in the task brief remains broader than
these components.

## Per-direction status

| Direction | Status | Executable scope and validation limit |
|---|---|---|
| A — magnetic traps | Implemented with explicitly limited validation | Existing disk/dynamics extended with stricter import, pressure-preserving interpolation, stable/unstable drift roots, local relaxation diagnostics and direct ODE capture examples. Synthetic profiles and analytical benchmarks; no actual Belmondo input. |
| B — settling / ALMA | Implemented with explicitly limited validation | Existing Ito SDE reused; independent conservative finite volumes; size/density/diffusivity scan; published inferred upper-bound comparison and uncertainty API. No image fitting or Oph-specific gas reconstruction. |
| C — dipoles / coagulation | Implemented with explicitly limited validation | Signed permanent dipole energy/force/torques, selectable material response, central focusing and bouncing, conservative size-resolved population balance. Numerical kernels verified; locked orientation and uncertain materials limit physical inference. |
| D — evolving fields | Implemented with explicitly limited validation | Existing disk adapter plus 3D Cartesian spatial/time snapshot interpolation, portable input format, weighted Epstein-drag ensembles and boundary budgets. Synthetic prescribed gas; no self-consistent gas/MHD evolution. |
| E — ionization feedback | Implemented with explicitly limited validation | Electron-depleted mean-charge equilibrium, charged-species conductivity tensor, Ohmic/Hall/ambipolar exports and population→chemistry→Ohmic→moment loop. Default large-grain run is in the continuous-charge regime; discrete charges and complete non-ideal MHD are absent. |

The physical models, governing equations, sign conventions, units, boundary
conditions, numerical algorithms, verified references and failure modes are in
[models.md](models.md). In particular the induced external energy contains the
1/2 factor; the collision kernel includes the centrifugal barrier; vertical
finite-volume drift does not double-count the Ito D' term; and chemistry solves
charge neutrality with electron depletion.

## Source changes

Added:

- `include/dpd/numerics/pchip.hpp`: generic shape-preserving interpolation.
- `include/dpd/research/{coagulation,chemistry,transport,observations,experiments}.hpp`:
  public CGS model, field, population and observational APIs.
- `src/research/{coagulation,chemistry,transport,experiments}.cpp`: numerical/physical
  implementations and common configured execution path.
- `configs/research/{magnetic_traps,alma_settling,dipole_coagulation,mhd_ensembles,dust_ionization}.toml`:
  five main examples; `dust_ionization_smallgrain.toml` is separately marked exploratory.
- `configs/research/synthetic_profile_disk.toml` and `synthetic_disk.csv`: explicitly
  synthetic import fixture, reproducible with `scripts/research/generate_profile.py`.
- `scripts/research/{plot,run_all,benchmark,generate_profile}.py`: headless figures,
  source/config/artifact archival, repeated CPU timings and synthetic fixture generation.
- `tests/cpp/test_research.cpp`, `tests/research_example.cmake`,
  `tests/python/test_research.py`: numerical, integration, I/O and installed API checks.
- `docs/research/{models,REPORT,PROGRESS}.md`.

Extended existing `disk.hpp`, `disk.cpp`, `traps.cpp`, `config.cpp`, main CLI,
`python/bindings.cpp`, Python package exports, main/test CMake files, README,
architecture/testing docs and output ignores. The original ODE/SDE integration
implementations and calibrated reference configurations were not replaced.

## Verification actually executed

Hardware: Apple M5 ARM64, macOS 27.0.1, Apple clang 21, double precision, CPU only.

- Baseline before edits: **85/85 CTest passed**, 3.40 s.
- Final clean CPU configuration: **107/107 CTest passed**, including five research
  integration examples and all prior paper regressions. Last parallel run: 5.49 s.
- Debug AddressSanitizer + UndefinedBehaviorSanitizer: **107/107 passed**, 67.69 s.
  After switching the default feedback configuration to large grains, the research
  unit tests and the changed feedback example were additionally rechecked under
  sanitizers.
- Installed rebuilt Python wheel: **30/30 pytest passed**, 4.16 s. GUI tests needed
  localhost permission; the initial sandboxed baseline had 18 passing tests and
  9 GUI setup errors from forbidden socket binding. The successful final run
  included the GUI tests.
- Research unit group: 17 cases, including analytical and convergence checks.
- Headless plots generated for all five bundles and visually inspected; settling
  bound, magnetic/nonmagnetic growth, trap disappearance, snapshot trajectories,
  weighted line density and magnetic feedback are labeled by actual model scope.
- `git diff --check` passed. x86/MSVC runs were not performed locally; the existing
  CI matrix discovers the new CTest/Python cases automatically.

New numerical tests include signed dipole orientations, finite-difference
force/energy consistency, external-energy derivatives, material and focusing
limits, conservative coagulation/overflow and positivity, exact constant-kernel
number and second-moment laws, time/bin refinement, dust-free chemistry, depleted
charge neutrality, a mean-charge-valid large-grain case, conductivity/Hall/zero-B
limits, Fourier magnetic decay and energy dissipation, finite-volume stationary
refinement, transient SDE comparison, 4D affine snapshot interpolation, driven-drag
snapshot/time refinement, exact drag displacement, boundary weight budgets,
profile schema/domain rejection, PCHIP monotonicity and imported trap refinement.
No benchmark tolerance was weakened.

The original paper reference still gives **304661 yr** drift time, **251.147 yr**
first settling time, and **54.6303 m/s** maximum radial speed. Its pre-existing
warning about using linear Stokes drag at Re>1 remains visible; reproducing this
reference is not a new validation of that approximation beyond its regime.

## Exact reproduction commands

```sh
cmake -S . -B build-research-cpu -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DDPD_BUILD_PYTHON=OFF -DDPD_BUILD_GPU_EXPERIMENTS=OFF \
  -DDPD_BUILD_BENCH=OFF -DDPD_WERROR=ON
cmake --build build-research-cpu --parallel 4
ctest --test-dir build-research-cpu --output-on-failure --parallel 4
./build-research-cpu/tests/cpp/dpd_tests '[research]'

cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=Debug \
  -DDPD_SANITIZE=address,undefined -DDPD_BUILD_PYTHON=OFF \
  -DDPD_BUILD_GPU_EXPERIMENTS=OFF -DDPD_BUILD_BENCH=OFF
cmake --build build-asan --parallel 4
ctest --test-dir build-asan --output-on-failure --parallel 4

python -m pip install '.[test]'
python -m pytest tests/python -q
```

First CMake configuration needs the existing pinned dependency downloads; an
offline build can set `FETCHCONTENT_SOURCE_DIR_TOMLPLUSPLUS` and
`FETCHCONTENT_SOURCE_DIR_CATCH2` to existing source caches. No new third-party
scientific dependency was added.

All five standalone example commands:

```sh
./build-research-cpu/dustppd research configs/research/magnetic_traps.toml -o results/traps
./build-research-cpu/dustppd research configs/research/alma_settling.toml -o results/settling
./build-research-cpu/dustppd research configs/research/dipole_coagulation.toml -o results/coagulation
./build-research-cpu/dustppd research configs/research/mhd_ensembles.toml -o results/ensembles
./build-research-cpu/dustppd research configs/research/dust_ionization.toml -o results/feedback
python scripts/research/plot.py results/feedback
```

Replace the plot argument with any bundle to plot it. One command runs, archives
and plots all five:

```sh
MPLCONFIGDIR=/tmp/dpdm-matplotlib python scripts/research/run_all.py \
  results/research_final --exe build-research-cpu/dustppd --plot
python scripts/research/benchmark.py results/benchmark_new \
  --exe build-research-cpu/dustppd --repeats 3
```

Result directories must be new. The local final bundles are under
`results/research_final/` and repeated timings under
`results/research_benchmark_final/benchmark.json` (generated outputs are ignored
by Git). A bundle contains input TOML, metadata, summary, diagnostics and figures;
additional CSVs preserve populations, capture/trajectory data or density profiles.
`run_all.py` also saves source contents, source/config/executable SHA256 hashes,
Git revision/patch, commands and checksums. All numerical values below come from
executed calculations, not placeholders.

## Quantitative findings within the reduced assumptions

- Synthetic dead-zone scan: five stable roots across the field/size grid. The
  1 cm two-start trajectory grid captures 2/6 cases. This is a sparse deterministic
  diagnostic, not an astrophysical capture probability.
- Settling: maximum finite-volume normalization error across 27 size/density/
  diffusivity cases was about **1.8e-13**. At a=0.01 cm and the nominal gas density,
  equilibrium heights were approximately **0.233, 0.669, 1.398 au** for
  alpha_D=1e-5,1e-4,1e-3. The published **inferred upper bound** is 0.5 au; changing
  size and gas density changes compatibility. This does not reproduce ALMA images.
- Locked-remanence coagulation: maximum relative total-mass drift **3.4e-15**.
  After 1e6 s, mean resolved masses were **1.982e-14 g** without magnetic material
  and **3.407e-14 g** at magnetic volume fraction 0.1. This 1.72 ratio belongs to
  the prescribed orientation, speed and remanence model, not a general prediction.
- Snapshot example: **300 g** active weight, **0 g** escaped, exactly closed weight
  budget. Concentration results from the prescribed compressive velocity field;
  it does not establish self-consistent radial pressure trapping.
- Default large-grain feedback: initial |Z|≈228, remaining >200 through the run.
  Grain surface area decreases from **1.00e-9 to 3.32e-10 cm^-1**; electron density
  increases from **0.282 to 0.757 cm^-3**; Ohmic diffusivity decreases from
  **8.28e15 to 3.08e15 cm²/s**. Final RMS B is **0.005786 G**, versus
  **0.004916 G** with frozen initial chemistry. Hall/ambipolar coefficients are
  exported, not evolved. The separately supplied small-grain case reports the
  discrete-charge applicability flag and must not be interpreted quantitatively.

## Performance and limitations

The repeated benchmark saves three process wall times per case, including startup
and diagnostics I/O and excluding plotting/building. It uses the CPU-only Release
build. Measured median process times (three repeats) were:

| Calculation | Median seconds |
|---|---:|
| Original paper reference | 0.01084 |
| Magnetic traps | 0.01277 |
| Settling: 27 parameter cases | 4.70753 |
| Dipole coagulation | 0.00809 |
| Snapshot ensembles | 0.06170 |
| Large-grain ionization feedback | 0.00564 |

Raw samples are in the benchmark JSON.
These are small-example workstation timings, not scaling or comparative speedup
claims. The code caches pair kernels/remapping within each population advance and
uses stack-only field interpolation; it introduces no GPU prerequisite. The new
Cartesian ensemble is serial. Broader parallel profiling remains work to do.

Still incomplete relative to the full brief: real disk inputs with observational
uncertainties, vertical profile ingestion, statistically resolved trap residence/
escape probabilities, calibrated orientation distributions and collision kernels,
fragmentation, discrete-charge chemistry, a larger chemical network, native MHD
solver-specific adapters, vector Hall/ambipolar induction, self-consistent gas
momentum, and a global trap→settling→growth→ionization→MHD experiment. The present
Ohmic loop is deliberately local and reduced. Publication claims require further
physical validation and independent benchmark comparisons.

## Scientific hypotheses now testable and next experiments

1. Do signed prescribed magnetic stresses move or erase stable drift equilibria
   in externally computed disk profiles? Next: import real, provenance-preserving
   profiles, resolve their pressure extrema, and refine root/capture diagnostics.
2. Which size/gas-density/diffusivity combinations satisfy published inferred
   dust-height bounds? Next: constrain the gas profile independently, add opacity-
   weighted radiative transfer and observational likelihoods before inferring alpha.
3. How strongly does a locked attractive magnetic configuration alter early
   population growth compared with f=0? Next: independent pair trajectories with
   rotational dynamics, an orientation distribution and laboratory material data,
   then calibrated sticking/fragmentation.
4. Do finite stopping times change dust concentration in evolving gas snapshots?
   Next: use physically generated Cartesian snapshots and convergence in both
   snapshot cadence and particle step; then add relevant gravity/Lorentz dynamics.
5. Can surface-area evolution alter resistive magnetic decay even at fixed dust
   mass? Next: independent chemical-network comparisons, discrete charge states
   for small grains, induction split-step convergence and realistic collision rates.

These are candidate investigations; the current numerical verification does not
establish publication-ready astrophysical conclusions.
