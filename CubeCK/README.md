# Mutual Information and Noise Stability on the Continuous Cube under Neumann Heat Flow


Lei Yu, Nankai University • December 16, 2026


## Manuscript

- [PDF](Cube_CK.pdf)
- [LaTeX source](Cube_CK.tex)

Theorem 1 compares every measurable binary function of a uniform point in (0,π)^n to a coordinate cut at the midpoint, at all positive times for the Neumann heat semigroup with generator Δ. The correlation parameter is exp(−t), or exp(−π²τ) on the unit cube. Information is measured in nats. No constraint is imposed on the probability of the bit. Equality characterizes coordinate half slabs up to reflection and null sets.

Theorem 2 is the order-two noise stability result. For an arbitrary measurable set E the variance of its posterior is maximal exactly for coordinate half slabs. At half volume this is equivalent to both the one-sided and two-sided second-moment inequalities. By reversibility the two-copy experiment uses time 2t. Theorem 5 proves a comparison for two sets with sharp Gaussian correlation and identifies the equality cases.

The PDF and LaTeX source contain the arguments apart from the cited results and the finite checks in this archive. The cited theorems, including the sextic cube profile in Appendix A of Yu and the Gaussian barycenter inequality of Barchiesi, Brancolini and Julin, are used as inputs. These proofs have not been formalized in Lean or peer reviewed.

## Reading the paper

- Pages 1–3 state the two main results and introduce the heat kernel, the two versions of q-stability, and Tsallis information. Pages 4–5 discuss related work, including the high-noise results of Yu [8, Corollary 1] and [10, Theorem 1.5]. Pages 6–8 describe limiting regimes and the proof of Theorem 1 and give the contents.
- Section 2 gives common preliminaries. Sections 3–4 on pages 11–18 prove Theorems 2 and 5 analytically. The symbolic checks are optional.
- Sections 5–15 develop the balanced information estimates. The extension to arbitrary means in Sections 16–21 begins on page 61. Here m denotes twice the probability of the bit minus one and c is the largest normalized first cosine coefficient after compression.
- Section 16 controls the change in the diffusion comparison as a function of volume. The change is quadratic in m.
- Sections 17–19 cover the range through correlation 0.93 using entropy dissipation, a first projection bound with an extra coordinate, and comparisons on pairs of fibers.
- For s = √(2t) in [0.06,0.42], Section 20 covers c ≥ 0.99. When c < 0.99 and |m| ≤ 0.73, Theorems 27 and 30 give a deficit above 0.00054 at s = 0.42. Theorem 32 would force this deficit below 0.000515 if the competitor matched or beat the slab anywhere in this range. Theorem 33 covers s ≤ 0.06. For s ≥ 0.42 the correlation is below 0.93.
- Pages 73–74 ask for the largest intervals containing 2 for balanced two-sided and one-sided q-stability, and the largest interval containing 1 for unrestricted Tsallis mutual information. A planar example rules out sufficiently large orders even at a fixed time. The third problem concerns prescribed volumes near one half. The AI disclosure is on page 74.
- Appendix A on pages 75–77 treats small prescribed volumes. Proposition 34 rules out a slab of that volume as a maximizer in dimensions at least two. Theorem 35 gives uniqueness up to reflections at fixed dimension and time for sufficiently small volume and determines the limiting shape and the asymptotic expansion. This appendix is analytic.
- Appendix B on pages 77–78 describes the alternative arithmetic and gives a two-way index of 23 groups of finite calculations. Click a green clover to move between the proof and the index.
- The 56 references appear on pages 79–80. The explicit isoperimetric profile used in Sections 7 and 13 is from Appendix A of [45], version 3.

## Reproduce the computations

Tested on Linux with GNU Bash, g++ 14.2.0 with signed 128-bit integer support and the undefined behavior sanitizer, Python 3.12.16 and mpmath 1.3.0. Keep assertions enabled. The scripts create temporary build directories. The second script uses GNU sed and requires no third-party Python package.

```bash
sha256sum -c SHA256SUMS
bash verify.sh > rerun.txt 2>&1
tail -1 rerun.txt
bash integer_recheck.sh > integer_rerun.txt 2>&1
tail -1 integer_rerun.txt
```

The expected last lines are “All checks passed.” and “Integer recheck passed.” The corresponding logs are verification.txt and integer_verification.txt. An exit code of zero is required in each case. The second script repeats the Python checks that use mpmath.iv with 45-place integer enclosures for elementary functions. The first run includes all C++ verifiers and the rational checks. The second run repeats the transfer calculation and the selected Python checks listed in integer_recheck.sh. It shares the analytic argument and does not independently certify the translation of the inequalities into code.

For the optional algebra in Section 4, run the following commands using Python with SymPy 1.14.0. The recorded output is copula_check.txt. The script checks ten polynomial and differential identities. It does not check the maximum principle or the analytic inequalities.

```bash
python3 copula_check.py > copula_rerun.txt
diff -u copula_check.txt copula_rerun.txt
```

To rebuild the paper with Tectonic, run `tectonic Cube_CK_All_Volumes.tex`. The 80-page PDF in this archive was built with Tectonic. The bibliography, tables, and calculation index are included in the single LaTeX source file. The build needs no external figures or BibTeX data.

## Guide to the programs

| Sections | Files | Estimates |
| --- | --- | --- |
| 3–4 | copula_check.py | Optional verification of ten symbolic identities in Section 4 |
| 5 | constants_check.py | Polynomial and first coefficient thresholds |
| 6–8 | energy_check.py, anchor_check.py, ninth_check.py | Angular inequality, comparison at two times, and the ninth eigenvalue |
| 9–10 | one_check.cpp, mid_check.cpp | One-dimensional curvature and integrated curvature bounds |
| 11 | shape90_check.cpp, shnew93_check.cpp, shnewB_check.cpp | Large coefficient comparison and deficit at the fixed time |
| 12 | fnew_check.py, fnew_pairs.cpp, fnew_gap.py, fnew_gap.cpp | Integrated spectral weights, comparison on reflected pairs and fixed-time gaps |
| 13 | Paper, analytic proof | Small-time argument with elementary numerical estimates given in the text |
| 14 | locplus_check.cpp | Piecewise linear certificate on pairs of fibers for 356 intervals |
| 15 | rgeom_check.py, transfer.cpp, transfer.py | Concave minorant, 720 scale intervals, and slab correction |
| 16 | arbpde_check.py | Dependence of the heat comparison and the five time estimates on the volume |
| 17 | arbenergy_check.py, arbenergy_pairs.cpp, arbenergy_gap.cpp | Constant mode, correction on pairs and fixed-time gap |
| 18 | arbroot_check.py, arbscalar_check.py | Bridge at correlation 0.69, centered angular inequality and integration down to zero correlation |
| 19 | arbshapeSmall.cpp, arbshape90.cpp, arbshape93.cpp, arbshapeB.cpp | Profile curvature and comparison with a large coordinate coefficient for arbitrary means |
| 20 | arb_loc.cpp | Modified local comparison on 356 intervals |
| 21 | Sections 13 and 15 with the volume bound from Section 16 | Analytic changes to the two estimates, using the earlier arithmetic checks |
| Appendix A | Paper, analytic proof | Fixed volume, small-volume asymptotics, uniqueness and shape |
| Appendix B | integer_bounds.py, integer_recheck.sh | Elementary integer interval operations and an alternative run |

Some C++ programs include one_check.cpp or fnew_pairs.cpp. Keep the files together. The helper boxes_check.py supplies a normal integral bound imported by constants_check.py. That script also retains supplementary constant checks for special cases from an earlier draft. These extra tests are not needed for Theorem 1.
