> Historical note on the intermediate RMS result. See [version 2.0.0](../README.md) for the common coefficient and quantitative bounds.

# Exact mean-cost next term: revision record

Status: v1.1.0 draft, December 22, 2026, clarified December 28 (Asia/Shanghai).

[Revised draft PDF](mean-cost-draft.pdf). The root-level PDF remains the published edition.

Base repository commit: 371694115e3645c04c1b5ca352da11f551e911c1.

## Changes

The manuscript now evaluates the positive polar diagonal variance exactly, proves the cosine Gram identity for arbitrary spectral weights, and obtains an explicit finite lower bound. A clipped normalization of a padded polar factorization supplies the matching mean upper bound. Its inverse kernel and discrete energy estimates yield

$$
\gamma_F(T_n)=\frac{\ln n+\gamma_E+\ln(16/\pi)}{\pi}
+\frac{\pi}{8\ln n}
+O\!\left(\frac{\ln\ln n}{(\ln n)^2}\right).
$$

The maximum cost retains its previous two-sided order bound and gains the lower limiting coefficient pi/8. The sharp mean-cost construction and the pointwise maximum-cost construction are separate; each can be compressed to square lower triangular factors.

The finite-horizon discussion keeps the original comparison and adds the new feasible mean cost at n=1024. The abstract, main theorem and scope statements were updated together. Three standalone scripts reproduce the new finite checks.

## Verification and limits

The analytic proof was cross-checked by multiple agents in the same ChatGPT research session. Direct matrix and scalar computations accompany the proof. This revision has not undergone external peer review or formal verification.

The Actions run associated with the revision commit is the execution record for the current repository files. It runs the original Python checks, the three added JavaScript scripts, the integrity manifest, and two passes of pdflatex. Consult the run status and artifacts for the actual outcome.

The exact next coefficient for the maximum cost and exact finite optima remain open here. The published DOI, citation metadata and root-level PDF continue to describe v1.0.0 until a new release is approved.

## Contributions

- Research direction and objectives: Zhonghan Wang.
- New mathematical derivation and same-session cross-checks: ChatGPT coordinating agent and three research agents.
- Manuscript integration, code execution and repository changes: ChatGPT coordinating agent.
- Original v1.0.0 contributions: retained in the manuscript; its Google Gemini review is not presented as a review of this revision.
- External review and author approval of the revised release: pending.
