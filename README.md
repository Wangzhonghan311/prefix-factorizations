# Sharp Three-Term Asymptotics for Prefix Matrix Factorizations and Triangular Truncation

Zhonghan Wang · Preprint v2.0.0 · 28 December 2026

[Paper](prefix-factorizations.pdf) · [TeX](main.tex) · [Reproduction guide](code/README.md) · [Zenodo v2](https://doi.org/10.5281/zenodo.25715326) · [Hexagon v2](https://hexagonmath.org/2612.05182v2) · [Research page](https://wangzhonghan311.github.io/research/prefix-factorizations/) · [Release](https://github.com/Wangzhonghan311/prefix-factorizations/releases/tag/v2.0.0)

For the lower triangular matrix of ones, we minimize the largest column norm of the right factor times either the largest or the root mean square row norm of the left factor. Both optima equal (ln n + γ + ln(16/π))/π + π/(8 ln n) + O((ln ln n)³/(ln n)²). An exact variance identity for the polar diagonal gives the lower bound. Two hyperbolic rotations on disjoint spectral blocks cancel the diagonal imbalance and the spatial variation of the quadratic term. The same expansion holds for the spectral operator norm of inclusive and strict triangular truncation.

## What changed

[Version 1](https://doi.org/10.5281/zenodo.25467550) determined the additive constant and the order of the excess. The [intermediate revision](https://github.com/Wangzhonghan311/prefix-factorizations/commit/ad919caa040899627290031de79aa74ac94f93a1) established the finite variance identity and the RMS coefficient. This version matches that coefficient for the maximum cost and both triangular truncations. Appendix B gives the sharper RMS remainder O(ln ln n / (ln n)²).

At n = 1,024 the clipped construction has RMS cost 2.959549, compared with 2.991357 for the normalized square root and a lower bound of 2.951554. The finite checks use specific feasible factorizations. The asymptotic result follows from the proof.

## Reproduction

Install the packages in code/requirements.txt and run `python3 -B code/run_all.py`. The [guide](code/README.md) lists the three supplementary Node.js commands, build instructions and checksums. The reference output is in [checks](checks/).

## Author contributions and AI use

Zhonghan Wang directed the research, set the objectives and verification criteria, reviewed and understood the arguments and results, and takes responsibility for the manuscript. OpenAI ChatGPT assisted with the variance identity and RMS construction in the intermediate revision and with the two spectral rotations in this version. OpenAI Codex assisted with derivations, quantitative estimates, code, literature checks, drafting and verification. Google Gemini separately reviewed the original version's main proof.

## Licensing

The paper and TeX source are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache 2.0](LICENSE-APACHE).
