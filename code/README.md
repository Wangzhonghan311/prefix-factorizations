# Reproducing the prefix factorization results

Run all commands from the repository root. The original checks use Python 3.14 and the pinned packages in requirements.txt. The additional checks use Node.js 22 and have no external dependencies. No datasets or network access are required after dependency installation. Run Python without optimization so assertions remain enabled.

## Seven Python checks

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r code/requirements.txt
.venv/bin/python -B code/run_all.py
```

- verify.py checks the singular value formulas, profile, original variance certificate, both correction rules and compression. It tests 67 unpadded sizes and 255 padded cases, rejects five deliberate faults and prints the normalized nuclear norm error up to dimension 1,048,576.
- validate.py checks seven symbolic identities and 4,356 rational pairs. Its final table uses each row maximum and root mean square multiplied by the largest column length, without squaring. NSR uses column normalization. The rect_QR columns refer to the rectangle correction in the finite-horizon section and rate_QR to the pointwise upper-bound lemma. At dimension 1,024 the six costs round to 3.080744, 2.991357, 3.106408, 3.039374, 3.248998, 3.177098. NSR was smaller in all 28 comparisons against those two original constructions.
- truncation.py checks block extraction, zero extension and realification for 40 complex examples, with negative controls for diagonal and conjugation errors.

- rms.py and multilayer.py test the clipped polar construction, the commutator identity and variance estimates.
- rotations.py and crosscheck.py evaluate the spectral rotations independently. The latter uses midpoint quadrature. At N = 65,536 the product is checked on an 85 by 85 submatrix. Finite diagnostics use experimental cutoffs, distinct from the asymptotic choices in Section 4.

See checks/results.txt for reference output. Last digits can vary with the math library.

## Three Node.js checks for the mean cost

```sh
node code/verify_variance.cjs
node code/verify_clipped_factorization.cjs
node code/evaluate_clipped_cost.cjs
```

- verify_variance.cjs checks the cosine Gram identity and direct singular-vector profiles at small dimensions, then checks the exact variance formula against an independently accumulated profile up to dimension 1,048,576. It uses compensated summation and an online variance algorithm.
- verify_clipped_factorization.cjs builds the full positive polar powers for seven cases from n=2 to n=128. It checks the exact product, retained unit column norms, inverse-polar kernel, trace cost identity and kernel energy bound.
- evaluate_clipped_cost.cjs evaluates the central-block row costs through the inverse-polar kernel for n=128,256,512,1024,4096,16384, with m=ceil(n/(ln n)^4). It uses O(N^2) arithmetic and O(N) memory, verifies that the resulting costs lie between the explicit lower bound and the full-row upper bound, and prints the observations as JSON.

At n=1024 the new feasible root mean square cost is 2.959548806496034; the exact variance lower bound is 2.951554116741332. Theorem 1 establishes the same asymptotic coefficient for both costs. The finite example above concerns RMS alone.

Floating-point checks support the implementation and detect finite formula errors. The exact identities, matching asymptotic bounds and coefficient pi/8 are proved in main.tex.

## Integrity and PDF

```sh
sha256sum --check SHA256SUMS
mkdir -p build
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
```

The tracked PDF is the v2.0.0 paper. For the archive build run `SOURCE_DATE_EPOCH=1798416000 tectonic --only-cached main.tex` with Tectonic 0.17.0 and its default resources already cached. Pagination and binary output can differ across TeX engines. The Actions workflow checks hashes, runs the first three Python and all three Node.js programs, and compiles twice with pdfLaTeX. Run the full seven-script suite locally as above.
