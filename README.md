# Sharp Additive Constants for Prefix Matrix Factorizations and Triangular Truncation

Zhonghan Wang · [ORCID](https://orcid.org/0009-0005-0318-3804)

[DOI](https://doi.org/10.5281/zenodo.25467550) · [Paper page](https://wangzhonghan311.github.io/research/prefix-factorizations/) · [Preprint](prefix-factorizations.pdf) · [Source](main.tex) · [Reproduction guide](code/README.md)

We study factorizations of the lower triangular matrix of ones. Both the maximum and root mean square row costs, after multiplication by the largest column norm of the right factor, have optimum (ln n + γ + ln(16/π))/π + Θ(1/ln n), where γ is Euler’s constant. A column-weighted trace bound detects positive variance in the diagonal of the positive polar factor. An exact correction after diagonal scaling matches the lower bound up to order 1/ln n. The factors admit a causal realization for a known horizon. The same expansion holds for the spectral operator norm of triangular truncation.

At the seven tested horizons NSR was smaller in all 28 comparisons. We make no claim of practical superiority. The theorem concerns two factorization costs for a fixed horizon.

## Build

Run pdflatex twice on main.tex with a standard TeX Live installation, or use Tectonic. Run the three checks as described in the reproduction guide.

## Author contributions and AI use

Zhonghan Wang directed the research, set the objectives and verification criteria, and takes responsibility for the manuscript. OpenAI Codex assisted with the derivations, computational checks, literature review and drafting. Google Gemini provided a separate review of the main proof.

## Licensing

The paper and its TeX source are covered by [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The code in the code directory is covered by the [Apache License 2.0](LICENSE-APACHE).
