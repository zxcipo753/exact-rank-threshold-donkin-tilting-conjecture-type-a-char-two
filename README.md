# The exact rank threshold for Donkin's tilting module conjecture in type A in characteristic two

Qian Peng and Peiwei Wu · December 29, 2026

[Read the article](main.pdf) · [LaTeX source](main.tex) · [Citation](CITATION.cff)

Zenodo [concept DOI for all releases](https://doi.org/10.5281/zenodo.25738086) · [Version DOI for the archived paper and verification data (v1.0.0)](https://doi.org/10.5281/zenodo.25738087)

For $G=\mathrm{SL}_{n+1}$ over an algebraically closed field of characteristic two, fix any $r\ge 1$. Donkin's prescribed tilting lift works for every $2^r$-restricted label exactly when $n\le 6$. In ranks $n\ge 7$ the label $(2^{r-1}-1)\rho$ fails.

For the first kernel of $\mathrm{SL}_8$, the restriction of $T(2\rho)$ contains exactly two copies of $Q_1(1100011)$ in addition to the required $Q_1(0)$. In dimension $N=n+1\ge 8$, the label obtained by prefixing $N-8$ zeros has multiplicity at least $2\binom{N}{8}$. The paper proves equality except that the total at $N=10,12,14,16$ remains undetermined. It makes no claim to a full decomposition at other labels.

## Reproduce the finite calculations

Run the following command from this directory with Python 3.8 or later and assertions enabled. The program uses only the standard library and runs offline.

```sh
OMP_NUM_THREADS=1 python3 -B verify.py
```

The program rebuilds the matrices from root actions over the binary field. The two records below are compared with regenerated outputs.

- [sl7.tsv](sl7.tsv) contains all 102 proper comparisons for the 36 restricted tops up to diagram reversal. The columns give the top and tested Dynkin labels, weight dimension, raising rank, projective count, rank on one restricted argument, rational tilting count and contribution from higher shifts. The seven nonzero corrections appear in Table 1.
- [sl8_certificate.txt](sl8_certificate.txt) gives the four hexadecimal masks for the extension obstruction in Section 8.3. Bit zero is the least significant bit and indexes the first basis vector. The masks $v,\gamma,\ell$ use the PBW basis of the original weight space $V_a$. For $\alpha$, concatenate the target bases of $K$ in increasing order of $i$ and, for each $i$, in increasing order of $e$. Use the same PBW enumeration within each nonzero target and retain zero rows. The program checks the vector and functional identities, both rank calculations in Section 6, and the intervals used to exclude other contributors.

At the decisive weight the projective count is 132. Restricting the form to rational highest vectors gives rank 98 by both bordered elimination and direct projection. Four lower tilting summands contribute eight copies each, leaving $132-98-4\cdot 8=2$. The separate restriction map on Hom spaces has cokernel dimension $132-28-103=1$.

The interpretation of the ranks and the arguments for other dimensions and higher kernels are proved in the article. The script checks finite arithmetic.

## Build and integrity

To check the supplied files, run the checksum command before rebuilding the PDF. A new PDF can have a different creation timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
```

Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).
