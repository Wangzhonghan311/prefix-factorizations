# Sharp Additive Constants for Prefix Matrix Factorizations and Triangular Truncation

Zhonghan Wang · [ORCID](https://orcid.org/0009-0005-0318-3804)

[Published v1.0.0 DOI](https://doi.org/10.5281/zenodo.25467550) · [Paper page](https://wangzhonghan311.github.io/research/prefix-factorizations/) · [Published v1.0.0 PDF](prefix-factorizations.pdf) · [Draft PDF](docs/mean-cost-draft.pdf) · [Current draft source](main.tex) · [Reproduction guide](code/README.md)

## December 22 revision: the exact next term for the mean cost

This branch contains the **v1.1.0 draft**. The root PDF, DOI and citation metadata still identify the published v1.0.0. The December 28 draft in docs/ includes the revised proof and distinguishes the inequalities from the algebraic identities. The Actions workflow builds the revised source and provides a separate draft PDF artifact.

For the lower triangular matrix of ones, let $\gamma_F$ be the optimal root mean square row norm times the largest column norm, and let $\gamma_2$ use the largest row norm instead. With

$$
A_n=\frac{\ln n+\gamma_E+\ln(16/\pi)}{\pi},
$$

the revised manuscript proves

$$
\gamma_F(T_n)=A_n+\frac{\pi}{8\ln n}
+O\!\left(\frac{\ln\ln n}{(\ln n)^2}\right).
$$

The proof combines an exact diagonal variance identity with a matching clipped polar factorization. Writing $\mu_n=\|T_n\|_*/n$ and $b=\operatorname{diag}|T_n|$, the finite identity is

$$
\frac1n\sum_j(b_j-\mu_n)^2
=\frac14-\frac{\mu_n^2-1/4}{2n+1}.
$$

It gives an explicit lower bound for both costs. For $\gamma_2$ and the spectral operator norm of triangular truncation, the existing expansion remains $A_n+\Theta(1/\ln n)$, with the improved lower limiting coefficient $\pi/8$. The exact next coefficient is established for $\gamma_F$.

Each construction admits square lower triangular factors for a known horizon.

## Finite computation

At $n=1024$, the new feasible root mean square cost is **2.959549**, compared with **2.991357** for normalized square root (NSR); the explicit lower bound is **2.951554**. These are rounded floating-point evaluations of specific factors. The earlier table remains a comparison of NSR with the two original correction constructions, in which NSR was smaller in all 28 comparisons.

The new scripts check the exact variance up to dimension 1,048,576, directly test the matrix construction up to dimension 128, and evaluate feasible mean costs up to dimension 16,384. The asymptotic result is proved analytically in the manuscript.

## Build and reproduce

Run pdflatex twice on main.tex with a standard TeX Live installation. The Actions workflow builds the draft and runs the original Python checks plus the three dependency-free JavaScript scripts. See the [reproduction guide](code/README.md) and [revision notes](docs/SECOND_ORDER.md).

## Author contributions and AI use

Zhonghan Wang directed the research, set the objectives and verification criteria, and takes responsibility for the manuscript. OpenAI Codex assisted with the derivations, computational checks, literature review and drafting of v1.0.0. Google Gemini provided a separate review of that version's main proof.

The December 22 revision was developed with ChatGPT. Separate agents derived and cross-checked the exact diagonal variance, matching mean-cost construction and analytic estimates. The coordinating agent integrated the proofs, ran the computations and prepared the revision. These were cross-checks within the same research session.

## Licensing

The paper and its TeX source are covered by [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The code in the code directory is covered by the [Apache License 2.0](LICENSE-APACHE).
