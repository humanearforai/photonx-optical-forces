# Photon X — optical forces

**François McCluskey — version 1.0.0, 5 December 2026**

[Technical note and reproducible archive on Zenodo](https://doi.org/10.5281/zenodo.24873943)

Reproducible scalar Gaussian-waveguide calculation: geometric mode derivatives,
conditional separation forces and virtual work. At 10 µm, the balanced mixture
is **unstable at fixed modal powers and frequency**. This is not a vector-Maxwell
validation, a new fundamental force, a stable free structure or a gravity result.
The three-guide temporal example is explicitly conditional, not derived from R2b.

## Reproduce

Use Python 3 and NumPy in a copy of this repository:

```sh
python replication/reproduce.py
python collective/verifier_matrices.py
```

The first command overwrites outputs in that copy. Original execution used
Python 3.12.14 and NumPy 2.3.5. Read replication/RAPPORT_REPLICATION.txt for
provenance, convergence checks and limits. Before rerunning, verify the supplied
bytes with `python verifier_manifest.py`. Numerical arrays, PDF and figures
are in the complete Zenodo archive; this GitHub tree provides the text and code.
The manifest describes the complete archive, so download it for that check.

See README_SOUMISSION.txt for PDF rendering requirements and source provenance.

## Licenses and review

Original code: [MIT](LICENSE-MIT.txt). Original note, figures and numerical data:
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See LICENSES.txt.
AI-assisted preparation and a second-agent rerun use the same scalar solver;
Claude reviewed text/code and arithmetic but did not execute the solver.
Prior literature already establishes optical forces and intermodal interactions.
No priority claim is made for those principles.
