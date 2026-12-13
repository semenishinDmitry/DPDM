# Independent scientific audit of DPDM

Audit date: 2026-11-09. This is the primary audit record; the earlier REPORT.md is
historical evidence of claims, not proof of correctness. All work remains in the
existing repository. No external MHD repository was changed and no remote push
was made.

## 1. Baseline, preservation and method

Base revision: `dd3d51b61ddfcd150151edd419130734449394e8` (v0.1.1). The tree already
contained the previous phase's uncommitted changes. They were preserved. Initial
status and tracked diff are in `validation/baseline_status.txt` and
`validation/baseline.patch`. The prior source archive and manifest under
`results/research_final` additionally identify the previously untracked research
sources. The audit adds `test_audit.cpp`, independent SciPy/probe studies, this
record and the Russian manuscript, and makes focused corrections described below.
No tolerance was loosened to accommodate a correction.

Baseline CPU CTest: **107/107 passed**, 6.18 s in this session. This did not prevent
seven initially failing edge-case regressions (nine assertions) in an eight-case
new audit group. See `validation/red_tests.log`. A separate subprocess test
reproduced an SDE infinite loop by a 0.5 s timeout; see
`validation/sde_time_stall_before.json`. Red tests were recorded before fixes.

Inspection covered the actual disk, drag/orbit, trap, SDE, ODE/BDF, research
population/transport/chemistry/experiment sources, C++/Python tests, TOML inputs,
result schemas and the earlier research docs. The audit explicitly distinguishes:
implementation correctness, validity of the chosen equations, convergence,
independent mathematical benchmarks, physical applicability, and observational
validation. A passing conservation test establishes only the stated budget.

## 2. Findings and corrections

| ID | Severity / kind | Demonstration and correction | Effect on scientific outputs |
|---|---|---|---|
| P1 | High physical interpretation | Historical ALMA gas law T=240 r^-9/8 gives 1.3496 K at 100 au. This cannot represent the targeted irradiated disk. Preserve `alma_settling_historical.toml`; main example now imports a clearly synthetic hydrostatic T100=20 K, Sigma100=1 g/cm² profile. | Changes the physical problem and inferred compatibility substantially; not a numerical refinement. Original paper reproduction untouched. |
| N1 | High operational robustness | SDE time t=1e20, dt=1 cannot advance; worker loop never terminated. Add finite-input/progress checks and TimeResolutionLost; scalar simulate_path returns false. | Ordinary SDE trajectories unchanged; previously hanging inputs now fail explicitly. |
| N2 | High data-integrity risk | A malformed snapshot's `states.at` exception was caught as a spatial exit, crediting weight to escaped dust. Validate snapshots before transport; distinguish invalid shape during sampling. | Valid synthetic budgets unchanged; corrupted fields now reject instead of appearing mass-conservative. |
| N3 | Moderate numerical cancellation | Stiff update `old+(eq-old)*f` erased a small terminal velocity; weak-drag displacement subtracted nearly equal terms. Use exponential relaxation toward eq and a small-x displacement series. | Exact-limit regressions now pass; ordinary snapshot output changes only at floating-point level. |
| N4 | Moderate numerical cancellation | eta_A was a subtraction of nearly equal resistivities and became zero at weak B. Use the nonnegative weighted complex variance identity below. | Restores quadratic weak-field limit. Ohmic feedback unchanged; ordinary Hall/ambipolar outputs differ by roundoff. |
| N5 | Moderate population edge case | Extreme pivot ratios can round product mass to a parent, giving zero net loss and division by zero. Use analytic catalytic limit for zero stoichiometry. | Ordinary example populations unchanged; well-posed represented wide-grid cases now remain finite. Tiny mass increments below floating precision are not magically recovered. |
| N7 | Moderate quadrature resolution | Fixed 6H grid returned zero Hd for a valid ultra-thin layer; resolve min(6H,10 times the constant-midplane-St width). | Restores finite Hd≈7.4692e-6 au in the alpha=1e-14 test; ordinary regimes agree within quadrature accuracy. |
| N6 | Moderate statistical / summary error | n_out=1 gave no tail samples and returned zero height/error. Earlier error estimator treated raw saved moments as independent-path moments. Use at least one tail output and sample variance of path-averaged z². Validate run sizes/times. | Mean default height is essentially unchanged; reported sampling errors change. Single-output results corrected. |
| V1 | Low figure-selection defect | Uniform trajectory thinning used a stride divisible by the three-size pattern and showed only one size. Select representatives within each size and label them. | Raw trajectories and budgets unchanged; scientific illustration now includes all sizes. |
| P2 | Moderate equation/API mismatch | Neutral stationary drift was callable with active Lorentz dynamics. Reject unsupported charged equilibrium requests explicitly. | Prevents physically misleading charged trap roots; neutral examples unchanged. |

A failed first independent pair benchmark is retained under
`validation/failed_pair_reference`: a large maximum DOP853 step skipped both
contact crossings in a free straight trajectory. This was a defect of the
**reference event setup**, not the DPDM focusing kernel. Reducing maximum step to
0.025 in dimensionless units resolved it; all twelve final contact cases pass.
The failed attempt is not presented as evidence against the physics.

The fixed-radius vertical model also repeatedly evaluated radial pressure and
field interpolation that its drag law never uses. Caching T, rho0 and H and
reusing the local drag result removes this overhead without changing the model.
A full-query comparison verifies St to 1e-13. Before caching, the new tabulated
physical example exceeded the 90 s sanitizer timeout; that failed performance
run is retained as `validation/asan_profile_timeout.log`. With caching, the full
sanitizer suite completed without increasing the timeout or relaxing accuracy.

### Stable ambipolar expression

Let `w_s=n_s q_s²/(m_s nu_s)`, signed `b_s=q_s B/(m_s c nu_s)`, and
`z_s=(1-i b_s)/(1+b_s²)`. Define weighted central complex variance
`V=sum w_s |z_s-z_mean|²`. Since `|z_s|²=Re(z_s)`,
`O P-(P²+H²)=O V`. Hence

`eta_A = c²/(4 pi) V/(P²+H²)`.

Weighted Welford accumulation avoids cancellation; large signed Hall parameters
use reciprocal forms. The physical conductivity model and sign convention are
unchanged. The two-species neutral analytical identity
`eta_A=eta_O |b_e| b_i` provides a regression at B=1e-18 G.

### Stable drag expression

For frozen coefficients, `eq=u+tau*a`, `x=h/tau`. Velocity is evaluated as
`eq+(old-eq) exp(-x)` when x is large and the expm1 update when small. Displacement
is `old*h+(eq-old)*h*phi(x)`, with
`phi=1-(1-exp(-x))/x = x/2-x²/6+x³/24-x⁴/120+...`.
The midpoint predictor uses the same stable displacement. This changes no force.

### Statistical expression

For independent paths, let `X_i` be each path's mean z² over the selected tail
outputs. The delta-method standard error of `sqrt(mean X)` is
`sqrt(sum (X_i-mean X)²/[N(N-1)])/(2 sqrt(mean X))`. Time correlations inside a path
are retained, rather than counted as new independent samples. This is still a
large-ensemble sampling estimate, not a bound on discretization or physical error.

## 3. Governing-equation audit table

Locations name stable functions instead of line numbers, which change during fixes.
References are classified in section 8. An independently derived elementary
identity does not become a validation of an astrophysical closure by citation.

| Process / equation | Code location | Reference / derivation | Assumptions and validity | Verification / result | Remaining correction or limit |
|---|---|---|---|---|---|
| Stellar gravity and centrifugal motion | `dust/model.cpp::rhs` | Central potential expanded in z/r; KOB25 mapping not independently verified | Thin disk; z/r small; cylindrical r, j=r vphi | Existing analytical/regression/Jacobian tests pass; equations dimensionally consistent | Full spherical gravity is not used; preserve historical regime |
| Epstein and linear Stokes drag | `model.cpp::drag_at` | Molecular-impact and creeping-flow limits; independent exponential relaxation | Subsonic Epstein, continuum Stokes with Re<1; legacy transition a=1.5 lambda | Relaxation, continuity and original checks pass | Re>1 warning persists in paper case; no general nonlinear drag |
| Gas pressure and hydrostatic H | `disk.cpp`, imported profiles | Ideal EOS; dP/dz=-rho Omega²z | Isothermal Gaussian gas, H=cT/Omega; CGS / explicit au boundary | New irradiated fixture is consistent by construction | Legacy outer temperature is physically invalid for ALMA; not modified for paper reproduction |
| Magnetic stress in beta | `Disk::beta_self_consistent`, cubic table beta | Radial Lorentz-force sign independently derived; DK14 full coefficient correspondence unresolved | Selected vertically averaged Bz Br term; no full Maxwell-stress divergence | Geometry reversal and zero-field tests; pressure/drift distinction correct | Sigma_eff=rho0H vs full sqrt(2pi)rho0H is a documented convention, not physically confirmed normalization |
| Stationary radial drift | `traps.cpp::stationary_vr_cms` | Linearized neutral drag/orbital balance; exact zero condition also from full stationary radial RHS | Neutral grains; no Lorentz; near-Keplerian drift law outside roots | Original integrated equilibria, stability, interpolation tests pass; reject active Lorentz | Root scan misses tangent/subgrid pairs; root precision not profile accuracy |
| Sweep-up growth | `model.cpp::rhs` | Cross-section mass collection | One tracer in prescribed reservoir | Original regression retained | Not population mass conservation; no fragmentation |
| Isolated OML / Lorentz force | `model.cpp::oml_potential`, RHS | Thermal collection with ne=ni; q(v-u)×B/c | Isolated-charge estimate; ideal electric field E=-u×B/c | Existing charge/current/Jacobian tests pass | Electron depletion and non-ideal E invalidate naive global coupling |
| Vertical physical flux | `diffusion.cpp`, `research/transport.cpp::vertical_density` | J=vs n-D rho d(n/rho)/dz | Terminal settling, Gaussian gas; adopted D(z) | Independent stationary quadrature, transient SDE/FV and refinement pass | D=alpha Omega H²/(1+St²) is an adopted vertical closure; YL radial result does not validate all vertical regimes |
| Ito drift | `VerticalDiffusion::drift` | Fokker-Planck expansion gives vs+D'+D ln(rho)' | Diagonal one-dimensional noise; drag derivative branch | Correct sign and no double counting in FV | Validity limited by terminal/drag closure, not algebra |
| Permanent dipole energy / force / torque | `coagulation.cpp::dipole_pair` | Independent gradient and rotational invariance | Gaussian CGS point moments; finite-grain contact approximation | Energy gradient, signed configurations, exchange symmetry, total angular torque balance pass | No resolved magnetic inclusions or spin integrator |
| Induced / saturated moment and external energy | `MagneticMaterial` | Spherical demagnetization; U=-integral m dB | Positive chi, frozen external-field response; phenomenological tanh | Half factor and energy derivative tests pass | No mutual induction, hysteresis or measured temperature curve |
| Focusing / bouncing | `focused_kernel` | Central energy and angular momentum barrier in U=-C/r³ | Locked attractive envelope C=2m1m2; prescribed v_inf, simple contact-speed threshold | Independent twelve-case capture study agrees | Not Hubbard's population/orientation model; repulsion is not averaged into population K |
| Fixed-pivot Smoluchowski | `coagulate` | Pair rate, diagonal 1/2, conservative interpolation weights | Compact spheres, symmetric supplied kernel, no fragmentation | Constant-kernel analytical moments, positivity, mass, bin/time refinement | Mean-rate step is not per-bin error control; overflow is inert; extreme grid limit corrected |
| Cartesian interpolation and coordinate adapter | `SnapshotField`, `DiskField` | Tensor-product interpolation and cylindrical rotation | Rectilinear CGS; source must supply valid states; stationary nt=1 | Affine space/time and manufactured refinements pass | Interpolated B not guaranteed solenoidal; seams producer's responsibility |
| Weighted drag ensembles | `research/transport.cpp::transport` | Exact frozen drag plus midpoint gas | One-way Epstein, optional constant acceleration; no default gravity/Lorentz | Exact velocity, displacement, acceleration; separate space/time convergence; budget tests | Not orbital/MHD simulation; midpoint validity and field resolution still constrain h |
| Ionization / charging | `chemical_equilibrium` | Three steady balances, positive quadratic and current root | One ion, equal T, unit sticking, negative mean potential, no photoemission | Independent simultaneous log-species solve: max relative difference ~1.1e-15 | Physical rates/network approximate; fractional small-grain charges invalid for q² conductivity |
| Conductivity tensor | `diffusivities`, `chemical_species` | Species force balance; WAR07 signs explicitly matched | Inertialess charged drift, neutral collision rates; Gaussian units | Dust-free/zero-B/Hall and corrected quadratic weak-B limits pass | Rate closure approximate; no full network validation |
| Reduced induction | `ohmic_diffuse`, experiment feedback | Periodic scalar By diffusion; Fourier decay | Uniform gas; updated local chemistry; Ohmic only | Decay, mean flux, dissipation and output-step refinement | No gas momentum or global dust/MHD; eta_A not evolved, Hall export only |
| DOPRI5 / BDF / Newton-Krylov | `src/ode/explicit.cpp`, `bdf.cpp`, `integrate.cpp` | Implemented coefficients, residuals and independent test problems | Forward ODE IVP; errors locally scaled | Existing exact/order/stiff/SciPy regressions retained | No claim of universal stiffness detector or global tolerance bound; no backwards/DAE solver |
| SDE schemes and RNG | `src/ode/sde.cpp` | Ito discretizations; OU / GBM limits | Milstein strong-order claim requires appropriate noise structure | Original OU/GBM/thread tests plus time-progress failure case | Generic noncommuting multidimensional noise not validated by scalar tests |

## 4. Independent studies and quantitative reproduction

Data: `validation/audited/`. Every replay saves its own config, numerical outputs
and summary. The ALMA replay deliberately uses `alma_settling_historical.toml` on
both old and corrected binaries to isolate algorithmic changes. The physically
changed gas experiment is separately in `validation/irradiated_settling`.

### A: traps

Five stable roots and 2/6 captures in the prescribed 1 cm two-start grid reproduce.
The magnetic stress acts through gas rotation for these neutral trajectories.
Pressure maxima, beta zeros and drift zeros are different with stress/accretion.
The signed Br geometry test is meaningful; reversing the entire B does not reverse
BzBr. Direct trajectory evidence supports stability within the same model, not
real-disk validation. Full stress normalization remains unresolved.

### B: vertical transport and observation

At the historical nominal case, exact Hd=0.66874114847 au. FV errors decrease
approximately quadratically: with 41,81,161,321 cells the height errors are about
2.80e-4,7.18e-5,1.82e-5,4.57e-6 au. Duration refinement shows approach to equilibrium;
time refinement is measured at finite time, not mistaken for equilibrium bias.
Ensemble samples of 1000,4000,16000 paths at four independent seeds separate Monte
Carlo scatter from the deterministic grid error.

The 0.5 au Oph 163131 number is a published **radiative-transfer-inferred upper
limit**, not an exact Gaussian height datum. The API's bound probability is not an
ALMA-image likelihood. The old gas at 100 au is too cold; the new synthetic
hydrostatic profile has T=20 K, Sigma=1 g/cm² and H≈8.995 au. It retains explicit
size/Sigma/diffusivity degeneracy and remains an illustrative gas model. The largest
size/lowest Sigma reaches St≈0.28: terminal settling can then incur roughly ten
percent-level inertial corrections even if SDE and FV agree. No unique observed
alpha, opacity or image reproduction follows.

### C: collisions and population

The baseline remanence setup reproduces mean masses 1.9816e-14 and 3.4067e-14 g
(f=0 and 0.1), ratio about 1.719. At q=1.5 and split fraction 0.002 the means are
1.9720e-14 and 3.3553e-14 g, ratio about 1.702. At smaller q and fraction 0.005
ratios remain near 1.70. Thus the enhancement persists for the **chosen attractive
closure**, while the old printed values are not fully converged to their displayed
precision. Velocity sweeps at 1,3,10,30,100 cm/s show sensitivity; no universal factor.

Independent SciPy DOP853 orbit calculations classify all 12 selected points
correctly around analytical b_max, including nonmagnetic and repulsive cases.
Maximum relative energy residual is 3.0e-9. These establish the central capture
formula, not realistic orientation distributions or sticking. Remanence 100 emu/cm³
and magnetic volume fraction 0.1 are selectable illustrative inputs; no laboratory
composition/temperature calibration is established. No fragmentation-barrier
conclusion is supported. Electrostatic collision barriers are also absent from
the population kernel; charge calculated elsewhere is not an automatic Coulomb
force in collisions.

### D: fields and particles

The synthetic example retains 300 g active, 0 g escaped. This is arbitrary weighted
mass with no transverse volume: it does not define a real disk dust/gas ratio.
Manufactured x=(1+t/2)² with u=sqrt(x)+tau/2 gives spatial errors
2.876e-4,7.015e-5,1.721e-5,4.330e-6 cm under successive doubling of grid intervals.
Temporal errors at h=.1,.05,.025,.0125 are 4.715e-4,1.244e-4,3.195e-5,8.096e-6 cm.
Both demonstrate near second-order convergence for this smooth problem. Exact
uniform acceleration and extreme stopping-time limits are tested separately.
No self-consistent pressure-force gas evolution, orbital gravity or Lorentz force
is inferred from this generic Cartesian example.

### E: chemistry and magnetic feedback

Independent simultaneous least-squares balances for five dust populations give
max relative species discrepancy 1.1e-15; this verifies the reduced mean-charge
mathematics. Default large-grain |Z|≈228 remains >200. It is much more defensible
than the separately retained small-grain mean-charge example, where the q²
conductivity closure is not physically meaningful.

The prior surface/ne/etaO/B numbers reproduce: surface 1e-9→3.322e-10 cm^-1,
ne .2821→.7570 cm^-3, etaO 8.277e15→3.0845e15 cm²/s, final B_rms .00578643 G versus
.00491590 G at frozen initial chemistry. Updating at 20,40,80,160 intervals gives
coupled final fields .00580177,.00578643,.00578000,.00578074 G. The ordering is not
strictly monotone because population splitting and diffusion substeps change
together; the robust result is slower decay under evolving surface area, not all
printed digits. A more complete network or inclusion of ambipolar induction can
change the physical result. Hall/ambipolar exports are not an evolved full MHD
system. The feedback is quasi-static chemistry plus first-order operator splitting.

The initial equal-grain energy diagnostic is saved separately in
`validation/physical_energy_diagnostics.json`. At the actual large-grain setup,
Coulomb contact energy / kinetic energy is 1.90e-5, while the adopted linear induced
magnetic contact envelope / kinetic energy is only 2.59e-10. The field-to-growth
leg of the default loop is thus negligible; the demonstrated effect is chiefly
growth→surface→chemistry→Ohmic decay. Coulomb barriers can matter in other regimes
and are not present in the collision kernel.

### Quantified algorithmic output changes

`validation/output_changes.json` compares the matched before/after replays:
maximum snapshot position change 1.2207e-4 cm on a 1e12 cm scale; SDE mean-height
change 1.35e-14 au; corrected sampling standard errors are 0.518-0.626 of the old
values. Electron density, etaO and magnetic amplitude match exactly in the
ordinary feedback replay; Hall changes by <=4.44e-16 relative, etaA by <=4.0e-15.
These are not assertions about newly changed physical inputs.

A subsequent edge-case regression found the fixed 6H stationary quadrature
returned zero for an otherwise valid ultra-thin layer (alpha_D=1e-14). Its red
log is `validation/thin_layer_red.log`. The quadrature now resolves the width of
the constant-midplane-St Gaussian upper envelope, using min(6H,10*width). In this
isothermal model St(z) is nondecreasing, so the narrower envelope captures the
populated layer without discarding a broad physical tail. Ordinary example values
remain within roundoff/quadrature accuracy; the thin case now gives a finite
height near 7.4692e-6 au. This is a numerical domain correction, not a physical
claim that alpha_D=1e-14 is realized in disks.

## 5. Tests and software changes

Added `tests/cpp/test_audit.cpp`: twelve cases, thirty assertions, with seven red
cases recorded before correction plus the separately timed-out SDE case and new
uniform-acceleration check. CTest discovers them in existing CI. The CPU-only
final suite passes **119/119**, 2.25 s in the recorded parallel run. No old
benchmark parameters or tolerances changed. Debug ASan+UBSan passed **119/119**, 39.37 s; the installed Python package passed
**30/30** in the recorded installed-package run. Logs are retained in validation.

Other additions: `tests/scientific/audit_probe.cpp`, `scripts/research/run_audit.py`,
`monograph_figures.py`, `build_monograph.py`, synthetic irradiated fixture generator
and configurations, the 16-chapter Russian manuscript plus appendices and figures.
Corrections are in `src/research/{transport,coagulation,chemistry,experiments}.cpp`,
`src/dust/{diffusion,traps}.cpp`, and `src/ode/sde.cpp`. The experiment extension
allows an explicit imported disk in settling; the historical input remains usable.

Final canonical five-example bundles are in `validation/final_examples`, generated
with the final executable. The main ALMA example uses 1000 paths for a fast CPU CI
workflow; the initial 4000-path hydrostatic sensitivity run is retained separately
as `irradiated_settling_4000paths`. `irradiated_settling` mirrors the canonical
1000-path example used by the final monograph. Its nominal exact heights at
alpha_D=1e-5,1e-4,1e-3 are approximately .13085,.41281,1.27630 au, compared with
.23305,.66874,1.39810 au in the historical cold gas setup. These differences reflect
physical input assumptions, not an inference of a unique observed alpha.

## 6. Reproduction

```sh
cmake -S . -B build-research-cpu -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DDPD_BUILD_PYTHON=OFF -DDPD_BUILD_GPU_EXPERIMENTS=OFF -DDPD_WERROR=ON
cmake --build build-research-cpu --parallel 4
ctest --test-dir build-research-cpu --output-on-failure --parallel 4
./build-research-cpu/tests/cpp/dpd_tests '[audit]'
python -m pip install -r docs/research/monograph/requirements.txt
MPLCONFIGDIR=/tmp/dpdm-matplotlib python scripts/research/run_audit.py \
  --output /tmp/dpdm-independent-audit-new
python scripts/research/monograph_figures.py
python scripts/research/build_monograph.py
```

The independent script compiles the small C++ probe against build-research-cpu;
SciPy solves the independent orbit/chemistry problems. An old binary is optional
but required for the **before** replay; use `--legacy-exe` to specify one. It never
fabricates historical data when unavailable. Stored committed CSVs are sufficient
to rebuild the monograph's plots without rerunning stochastic science. New output
directories are mandatory. The figure script intentionally reads the recorded
audited datasets; change those paths explicitly to publish a new run.

## 7. Audited scientific status

| Direction | Status | What remains unestablished |
|---|---|---|
| A | Numerically verified, with limited physical validation | Real disk profiles; complete/normalized Maxwell stress; stochastic residence statistics |
| B | Numerically verified, with limited physical validation | Universal vertical turbulence closure; actual Oph gas/opacity constraints; image likelihood |
| C | Exploratory model with significant assumptions | Real orientation/material distributions, spin, sticking and fragmentation |
| D | Numerically verified, with limited physical validation | Self-consistent gas snapshots, all orbital forces, two-way momentum feedback |
| E | Exploratory model with significant assumptions | Full reaction network, discrete small-grain charge, spatially coupled non-ideal MHD |

None of the five broad research directions is observationally validated by the
current examples. Several narrow mathematical/physical limits have strong
independent benchmarks; this is deliberately a different claim.

## 8. Sources and access limitations

Primary sources consulted:

- [Dudorov & Khaibrakhmanov 2014](https://arxiv.org/html/1403.5513v2): source model
  context and equations inspected. Exact vertical-stress convention correspondence
  remains unresolved; not claimed confirmed.
- [Youdin & Lithwick 2007](https://arxiv.org/html/0707.2975v1): distinguishes orbital,
  radial diffusion and vertical stirring. Does not justify unrestricted reuse of
  the simple radial Schmidt expression as a universal vertical closure.
- [Hubbard 2016](https://arxiv.org/html/1603.03326v1): relevant magnetic-collision
  framework; DPDM's locked central envelope is not asserted to reproduce it.
- [Wardle 2007](https://arxiv.org/html/0704.0970v3), equations 20–31: species drag,
  conductivity and diffusivity definitions match the explicitly documented signs.
- [Villenave et al. 2022](https://arxiv.org/abs/2204.00640): published inferred height
  bound and radiative-transfer interpretation verified; full observational pipeline
  and posterior not reproduced.
- [Bai 2011](https://arxiv.org/abs/1107.2935) and
  [Birnstiel, Fang & Johansen 2016](https://arxiv.org/abs/1604.02952): bibliographic
  context checked; their numerical models are not reproduced.

Kobozeva (2025) full primary thesis was not independently obtained. Historical
values are checked against the stored regression suite and existing documentation,
not newly certified as an exact transcription of the primary source. Numerical
method reference attributions from old docs are not presented as independently
verified bibliography where their original publications were not accessed.

## 9. Russian monograph and quality control

The editable manuscript has all 16 requested chapters and appendices, with
independently derived equations, actual experiment tables, mathematical and
physical limitations, a module map and verified/unverified bibliography labels.
The PDF is `DPDM_Physics_and_Numerical_Methods.pdf`; its build report records page
count, searchable text, outline count and input hashes. Rendering and automated
link/bounding-box checks are in `validation/pdf_qa`. No formula images were
substituted for explanatory prose: searchable Cyrillic text is embedded, while
mathematics and diagrams use vector graphics. The independent reference's failed
contact-event attempt and the first sanitizer timeout are retained, not erased.

```sh
python scripts/research/build_monograph.py
python scripts/research/check_monograph.py
```
