# Editable Russian monograph

All 16 chapters and appendices are Markdown sources `01_*.md` through `17_*.md`.
`EQ|label|MathText` inserts numbered vector mathematics. `FIG|label|file|caption`
inserts a figure from `figures/`. `TABLE|label|caption` introduces a Markdown table.
`@eq:label`, `@fig:label`, `@tab:label` produce internal links; `[BIBKEY]` links to
the bibliography at the end of the appendices. Source-code references are paths,
not claims that every parameter regime is validated.

```sh
python -m pip install -r docs/research/monograph/requirements.txt
cmake --build build-research-cpu --parallel 4
python scripts/research/run_audit.py --output /tmp/dpdm-audit-new
python scripts/research/monograph_figures.py
python scripts/research/build_monograph.py
```

The figure script defaults to the committed audit tables in
`docs/research/validation/audited` and the separately recorded synthetic hydrostatic
settling run. To use a new audit, update those explicit paths deliberately. A PDF
rebuild never reruns the stochastic experiments silently. DejaVu fonts come from
matplotlib and are embedded in the PDF; LaTeX is not required. The renderer writes
`docs/research/DPDM_Physics_and_Numerical_Methods.pdf` and a build report. Formula
SVG caches live in ignored `build-monograph/`. The final PDF is rendered and
checked with PyMuPDF; representative inspection images and QA are in validation.

Final quality control:

```sh
python scripts/research/check_monograph.py
```

It renders every page into contact sheets, saves reading-size samples, checks
internal link destinations and page bounds, and verifies searchable Cyrillic text.
The actual manuscript includes model limitations and does not equate CI success
with physical or observational validation.
