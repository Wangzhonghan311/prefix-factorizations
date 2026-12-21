# Numerical checks for prefix factorizations

Use Python 3.14 and install the pinned NumPy and SymPy versions in an isolated environment. No network calls or datasets are required after installation. Run without Python optimization so assertions are enabled.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py
.venv/bin/python -B validate.py
.venv/bin/python -B truncation.py
```

* verify.py checks the singular value formulas, profile, variance certificate, both correction rules and compression. It tests 67 unpadded sizes and 255 padded cases, rejects five deliberate faults and prints the normalized nuclear norm error up to dimension 1,048,576 by summation.
* validate.py checks seven symbolic identities and 4,356 rational pairs. Its final table uses each row maximum and root mean square multiplied by the largest column length, without squaring. NSR uses column normalization. The rect_QR columns refer to Section 6 and rate_QR to Lemma 3. The last column is the largest residual across product, triangularity, QR and length checks for both constructions. At dimension 1,024 the six costs round to 3.080744, 2.991357, 3.106408, 3.039374, 3.248998, 3.177098. NSR was smaller in all 28 comparisons.
* truncation.py checks block extraction, zero extension and realification for 40 complex examples, with negative controls for diagonal and conjugation errors.

Numerical results can vary slightly with BLAS and floating-point libraries. The checks support implementation review. The asymptotic bounds and the Schur multiplier identity are proved in the paper.
