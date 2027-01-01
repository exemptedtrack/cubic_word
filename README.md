# Singular values of cubic word evaluation in matrix algebra mutations

**Keegan Hagerty** · Preprint · Version 2 · 22 December 2026

[Read the paper (PDF)](Cubic_Word_Spectrum_v2.pdf) · [Download the supplement (ZIP)](Cubic_Word_Spectrum_v2_Supplement.zip) · [Browse the source](supplement/) · [Zenodo record](https://doi.org/10.5281/zenodo.25495205)

Three variables give six orderings and two ways to place parentheses. How do the relations among these twelve words change as matrix multiplication varies? The paper computes the singular values of the evaluation map and tracks its kernel. At $q=3$ and $q=-3$, the spectra agree. Only at $q=3$ can every right-bracketed word be rewritten using left-bracketed words.

## Reproduce the checks

From the repository root, use a Python environment with NumPy installed. The recorded runs used Python 3.12.14 and NumPy 2.3.5.

```sh
cd supplement
python verify.py
python direct.py
python check_cubic.py
```

| Check | Recorded output |
| --- | --- |
| [Gram matrices, polynomial identities and quaternions](supplement/verify.py) | [verification.txt](supplement/verification.txt) |
| [Direct evaluation on matrix units](supplement/direct.py) | [direct_results.txt](supplement/direct_results.txt) |
| [Polarized basis, ranks, angles and conditioning](supplement/check_cubic.py) | [results.json](supplement/results.json) |

The scripts exit with an error if a check fails. Floating-point residuals can vary by platform. The general proofs and contribution statement appear in the paper. This revision has not received independent human review.

## Rebuild the paper

The [Typst manuscript](supplement/manuscript.typ) uses two vector figures, [spectrum.svg](supplement/spectrum.svg) and [angles.svg](supplement/angles.svg). With the Python package `typst==0.15.2` installed, run `python build.py` from `supplement/`. The script writes a new PDF in that folder. The original layout uses Calibri.

See the [supplement guide](supplement/README.md) for changes from the first version, numerical tolerances near the exceptional parameter, and word-order conventions.

## Verify the files

Run these commands from the repository root with GNU Coreutils. The first checks the PDF and ZIP. The second checks the unpacked files against the original supplement manifest.

```sh
sha256sum -c SHA256SUMS.txt
(cd supplement && sha256sum -c SHA256SUMS.txt)
```
