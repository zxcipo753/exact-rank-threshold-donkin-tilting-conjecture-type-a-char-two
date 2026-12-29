# The exact rank threshold for Donkin's tilting module conjecture in type A in characteristic two

Qian Peng and Peiwei Wu · December 29, 2026

[Read the article](main.pdf) · [LaTeX source](main.tex) · [Citation](CITATION.cff)

[Zenodo concept DOI for all versions](https://doi.org/10.5281/zenodo.25738086) · [Stage-1 verification](#check-the-stage-1-companion)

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

## Check the Stage-1 companion

The separate archive `Donkin-lean4-stage1-v102.tar.gz` contains the Lean 4 project `Donkin`, the proof export and two sets of replay logs. **All ten numbered results have partial coverage. None is proved in full in Lean.** The project proves ranks for explicit matrices, the mask identities and separation, a one-dimensional matrix quotient and conditional reductions for the two rank calculations. The paper identifies the matrices and multiplicities with rational representations and treats the higher kernels.

Put the archive in the directory containing this README and use a fresh subdirectory for extraction. Run these commands with Python 3.10 or later and assertions enabled.

```sh
mkdir stage1
tar -xzf Donkin-lean4-stage1-v102.tar.gz -C stage1
cd stage1
shasum -a 256 -c SHA256SUMS
python3 -B audit.py Donkin.ndjson.xz logs
python3 -B audit.py Donkin.ndjson.xz recheck
python3 -B closure.py
python3 -B coverage.py ../main.tex
python3 -B generate.py --check
python3 -B coordinates.py
python3 -B mask_order.py
cd ..
```

The two audits compare the saved export with each replay. The closure check follows declaration dependencies and replays the pivot schedules in Python. The last three checks regenerate matrix inputs, verify the changes of basis and check the order of the certificate coordinates. For the scope of each proof and instructions for a fresh kernel replay, see `stage1/SCOPE.md` and `stage1/README.md`.

The replay metadata in `verification.json` refers to the original v1.0.1 source. The coverage check accepts exactly that source and the v1.0.2 source. Lines 1–467 are byte-identical, including all ten numbered statements. Keep `verify.py`, `sl7.tsv` and `sl8_certificate.txt` beside the TeX file for this check. The [tagged source tree](https://github.com/zxcipo753/exact-rank-threshold-donkin-tilting-conjecture-type-a-char-two/tree/v1.0.1) includes the certificate omitted from the v1.0.1 Zenodo file list.

## Build and integrity

To check the supplied files, run the checksum command before rebuilding the PDF. A new PDF can have a different creation timestamp.

```sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
```

Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).
