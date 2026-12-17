# Relative Isoperimetry in the Four-Dimensional Cube

The manuscript studies relative Euclidean perimeter in the open unit cube. The portions of a set's boundary lying on the faces of the cube have zero cost.

## Reading guide

- Section 1 gives the proposed profile, the classification of minimizing regions, a diagram of the transitions, and a comparison for boxes. Sections 1.2 and 1.3 discuss the history of the problem and the origins of the methods.
- Section 2 gives the geometric reductions, including the passage from arbitrary minimizers to monotone representatives. Sections 3–5 treat the first transition and the interiors of the two cylindrical branches.
- Sections 6–8 treat the middle transition. The radial moment coefficients for Section 7 are in `radial/radial_duals.json`.
- Sections 9–12 treat the final transition. Section 11 derives the coupled perimeter bound. The last test in Section 12 uses `trace4/gains.hpp`.
- Section 13 assembles the profile, classification and rectangular box results. Appendices A and B give supplementary estimates. Appendix C lists the numerical checks.

## Building the manuscript

Run the following commands from the extracted directory with a standard TeX Live installation including Latin Modern, AMS packages, microtype, booktabs and TikZ. The diagram is drawn directly in LaTeX. The generated bibliography and compiled PDF are included.

```sh
pdflatex -halt-on-error Cube4_Isoperimetry.tex
bibtex Cube4_Isoperimetry
pdflatex -halt-on-error Cube4_Isoperimetry.tex
pdflatex -halt-on-error Cube4_Isoperimetry.tex
```

## Manuscript

- [PDF](Cube4_Isoperimetry.pdf)
- [LaTeX source](GaussianIsoperimetry.tex)
  
## Reproducing the finite estimates

Use Python 3 with NumPy and a C++17 compiler supporting signed 128-bit integers and undefined behavior sanitization. The recorded run used Python 3.12.16, NumPy 2.3.5 and GCC 14.2.0. Keep all assertions enabled and preserve the directory structure. No external data or optimization solver is needed.

```sh
python3 verify.py
```

The driver uses g++ by default. The environment variable `CXX` selects another compatible compiler. With an OpenMP-enabled GCC the command used to generate the included log was

```sh
JOBS=4 USE_OMP=1 OMP_NUM_THREADS=4 python3 verify.py
```

The driver builds temporary executables. The expected final line is `All 14 checks passed.` Detailed counts are recorded in `verification.txt`. To check the files before rebuilding, use `sha256sum -c SHA256SUMS` on Linux or `shasum -a 256 -c SHA256SUMS` on macOS.

## Scope of verification

The checks concern finite inequalities used in the argument, including two supplementary estimates. They do not establish the geometric reductions, the applicability of the cited results, or the translation from the mathematical inequalities to the code. These steps require independent review. The manuscript includes a disclosure of the use of generative AI. No formal proof assistant was used.
