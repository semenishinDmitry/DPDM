# Research extensions progress

## Baseline (2026-11-09)
Repository inspected: core, disk/profile ingestion, traps, diffusion, configuration,
CLI, bindings, tests and scientific documentation. No applicable AGENTS.md found.
Working tree initially clean. Existing CTest: 85/85 passed, 3.40 s.

Reusable: CGS disk/drag, DOPRI5/BDF, trap stability search, Ito vertical diffusion,
per-path deterministic RNG, independent paper regressions. Gaps: conservative
population balance, depleted-plasma charging, snapshot sampling, deterministic
vertical transport, observational metadata, common research result bundles.

## Implementation sequence
1. Strengthen existing CSV validation and expose controlled boundary handling.
2. Independent conservative vertical transport using existing physical coefficients.
3. CGS dipole physics and conservative fixed-pivot population balance.
4. Explicit Cartesian snapshot sampling and weighted dust transport.
5. Self-consistent mean-charge equilibrium, species conductivities and reduced
   transverse-field Ohmic diffusion.
6. Configured examples, tests, convergence checks, provenance and plotting.

All new models are reduced models. No Belmondo data or external MHD repository
will be invented or modified. Completion and limitations are recorded below after
validation; compilation alone does not establish scientific correctness.

## Completed and verified in this session

- Existing CSV loader now rejects invalid schemas/values, preserves provenance and
  checks optional ideal-EOS pressure and full Gaussian surface density.
- Opt-in pressure-preserving PCHIP profiles and explicit radial rejection;
  original interpolation defaults retained. Synthetic import fixture executes.
- Existing traps extended with input checks and exact scan-node root handling;
  configured field/size scans and 1 cm direct ODE capture diagnostics.
- Existing vertical SDE reused; independent conservative finite-volume evolution,
  transient/stationary cross-checks and observational upper/lower limit API.
- CGS dipole forces, torques and external energies; selectable material response;
  centrifugal-barrier focusing and conservative positive population evolution.
- Explicit Cartesian disk/snapshot field adapters; weighted drag ensembles;
  independent forced-drag refinement, interpolation and boundary budget tests.
- Electron-depleted steady mean-charge chemistry and conductivity coefficients;
  conservative periodic Ohmic feedback with frozen-chemistry comparison. Default
  feedback moved to a verified continuous-charge regime; small-grain example
  retained separately and explicitly flagged.
- Shared TOML CLI/Python entry point, five CI examples, plots, input/source archival,
  checksums and repeated CPU benchmark scripts. README contradiction corrected.

Validation: CPU-only Release/Werror 107/107 CTest; ASan+UBSan 107/107; installed
Python 30/30; 17 research unit cases; original paper reference retained. Final
configuration-specific sanitizer recheck executed after selecting large grains.
Exact commands, measurements, statuses and remaining physical limitations are in
REPORT.md and models.md. Output bundle paths: results/research_final and
results/research_benchmark_final. No claim of complete gas–dust–MHD or image fitting.

## Independent audit follow-up

Primary record: SCIENTIFIC_AUDIT.md. Baseline 107/107; final CPU and ASan/UBSan
119/119. Twelve audit regressions include recorded failures before correction,
SDE time-stall protection, cancellation-safe transport and diffusivity, invalid
snapshot rejection, correct path-based sampling error, thin-layer quadrature and
neutral-only trap diagnostics. Independent trajectories/chemistry and convergence
CSV data are under validation/audited. The cold ALMA extrapolation is retained
historically; the main example now imports an explicitly synthetic 20 K Gaussian
hydrostatic profile. All 16 Russian chapters plus appendices and actual vector
figures are written. The PDF is generated, searchable, rendered and visually
reviewed; see monograph/build_report.json and validation/pdf_qa.
