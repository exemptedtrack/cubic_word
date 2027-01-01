# Singular values of cubic word evaluation in matrix algebra mutations

Keegan Hagerty · Version 2 · 22 December 2026

This supplement accompanies the eight-page preprint. It contains the editable manuscript, both vector figures, the build script and three computational checks. The mathematical proofs are in the paper.

## Changes from the 19 December version

- Identifies the fixed-parameter cubic relations with the Livernet–Loday family and separates the common four-plane, the limiting six-plane and the Jordan kernel.
- Uses the polarized basis for the proof of the principal-angle formula. The real angle convention is the smaller angle between unoriented lines.
- Adds the conditioning of the rewrite from right-bracketed to left-bracketed words, the equal-spectrum example at q = 3 and q = −3, and an example changing the metric.
- Renumbers the results, updates the references and credits, and removes the tensor-restriction comparison. Equations (1)–(8) and (10) retain their original roles. Equation (9) now describes the moving kernel in polarized coordinates.

## Reproduce the computations

The checks require Python and NumPy. They were run with Python 3.12.14 and NumPy 2.3.5. From the extracted directory, run each command separately.

```sh
python verify.py
python direct.py
python check_cubic.py
```

- `verify.py` checks the ordinary Gram matrix for n = 2 through 5, the incidence identities, the complex block polynomial by integer interpolation, Hamilton multiplication and numerical consequences. Output is in `verification.txt`.
- `direct.py` evaluates all twelve words on normalized matrix units for n = 2, 3 and 4, at nine parameters. It checks spectra, the fixed three-plane and 81 ordered projector pairs at each size. Output is in `direct_results.txt`.
- `check_cubic.py` constructs the formal polarized basis, checks polynomial coefficients and ranks with integer and rational arithmetic, and tests the weighted metric. It also evaluates 14 parameters at n = 2 and 3, eight Hamilton cases and 169 ordered nonzero pairs at n = 2. Output is in `results.json`.

Each script exits with an error on a failed assertion. Floating-point residuals depend on the numerical environment. The two earlier scripts interleave the left and right columns by ordering. The polarized checker lists all six left columns before all six right columns. Group the columns consistently before comparing arrays. The checker's S, B, C, N correspond to the paper's A, B, C, N in Proposition 3. Its F and G are the paper's X and G.

At q close to −3.001 the condition number of the rewrite is approximately 192 million. A direct singular-value estimate had relative error up to 1.9 × 10⁻⁸. The checker retains that diagnostic and tests the product of the largest norms of separately solved forward and inverse rewrites. The latter agreed to within 1.3 × 10⁻¹² in the recorded run. This is the rewrite in Proposition 7, a different map from the one optimized in Theorem 6.

## Rebuild the paper

The computational checks above require no typesetting software. For the PDF, install the Python package `typst==0.15.2` in a separate environment if needed, then run `python build.py` in a writable copy of this folder. It writes `Cubic_Word_Spectrum_v2.pdf` in place. The paper uses the standard Typst serif and mathematics fonts and Calibri for running text and figure labels. Calibri must be available locally to reproduce the figure labels and original layout. The vector figures are `spectrum.svg` and `angles.svg`. No manuscript files outside this directory are needed.

The original build used the PDF/A-2b output setting. The publisher-facing PDF is distributed separately. File hashes in `SHA256SUMS.txt` cover the source and evidence files in this archive. See the final page of the manuscript for contributions and review status.
