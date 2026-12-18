# PC-90294 | Sharp endpoint laws for XOR with quantum memories

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2867) · [Paper (PDF)](proof.pdf) · [Proof and references](submission/proof.md) · [Outputs](check_output.txt) · [Research log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions, 50% each for supervision and computational resources. Research, proof, checks, code and drafting with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** For independent uniform bits with finite-dimensional quantum memories, let $x,y$ be the two input mutual informations in bits. Let $M(x,y)$ be the supremum of the mutual information between the XOR and the two memories. Put $T=\max(x,y)$ and $G(x,y)=x+y-F(x,y)$, with $F$ the classical Mrs. Gerber function.

- As $T\to0$ with both inputs positive, $1\le M/G\le1+O(1/\ln(1/T))$ with no restriction on $x/y$ or the memory dimensions.
- If the smaller input is at least a fixed positive fraction of $T$, the relative error is $O(T^\eta)$ for some positive exponent. This gives a fixed-ratio expansion and a necessary spectral concentration property for near maximizers.
- Duality transfers the estimates to small conditional entropies. The pointwise conjecture remains open here. In particular we do not claim the sign of a smaller correction.

The proof uses a distribution on pairs of eigenvalues and two trace comparisons. The integral with a varying spectral cut in §7 recovers higher-order terms needed for the power remainder.

## Diagnostics

The site specifies expert review. The proof is analytic. No counterexample is asserted. From the repository root, using Python 3.12.3 with NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0, run with assertions enabled:

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/spectral.py
python3 -IB submission/limits.py
~~~

[spectral.py](submission/spectral.py) compares entropy by eigenvalues with determinant quadrature, checks finite trace inequalities and product reweighting, and includes a case where the spectral envelope is strictly above the information. [limits.py](submission/limits.py) evaluates the fixed-ratio expansion, very unequal inputs and the pure-state moving cut. The calculations are numerical; compare with [check_output.txt](check_output.txt) allowing roundoff. No constants uniform over all spectra are inferred from samples.

To build the paper with Pandoc and TeX Live (newtx and sourcesanspro):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected UTC events](trace/actions.jsonl) include technical drafts, searches and exploratory and final checks. Descriptions are edited, outputs excerpted, private paths and unrelated work omitted. Empty output means no retained text. The paper supersedes all preliminary notes.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
