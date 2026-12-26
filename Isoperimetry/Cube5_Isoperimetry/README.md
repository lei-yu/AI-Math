# Relative Isoperimetry in the Five-Dimensional Cube

**Lei Yu** · 26 December 2026

[Read the paper (PDF)](Cube5.pdf) · [LaTeX source](Cube5.tex) · [Verification code](verification/) · [Recorded logs](logs/)

How much of the boundary of a region must lie inside a unit cube if its volume is fixed? In the relative isoperimetric problem, the part of the boundary that lies on the walls of the cube is free.

This manuscript presents a **candidate proof** of the sharp perimeter bound in dimensions one through five and classifies the proposed equality cases. All eight groups of finite inequalities passed in the recorded run. The geometric reductions and their correspondence with the code still require independent mathematical review.

## Main result

Let $I_5(V)$ be the infimum of the relative Euclidean perimeter among subsets of the unit five-cube of volume $V$. Write $v=\min(V,1-V)$. The proposed formula is

$$
I_5(V)=\min\left\{
\left(\frac{625\pi^2 v^4}{12}\right)^{1/5},
(8\pi^2 v^3)^{1/4},
\left(\frac{9\pi v^2}{2}\right)^{1/3},
\sqrt{\pi v},\,1
\right\}.
$$

For $0<V\leq 1/2$, the five terms correspond, in order, to a corner five-ball, a corner four-ball extended along one axis, a corner three-ball extended along two axes, a quarter-disk extended along three axes, and a slab. At each transition, the two adjacent families tie. For $V>1/2$, take complements.

The fifth coordinate lowers the proposed minimum perimeter compared with the four-cube precisely when

$$
0<v<8\pi^2(96/625)^4\approx 0.043950.
$$

The main difficulty comes later, at $v=4\pi/81$. Two model sections have the same volume and perimeter, yet their projections along a common radial axis have lengths $2/3$ and $4/9$. Choosing the best shape independently at each height can therefore produce sections that cannot be nested. Section 1.4 explains how directional variations and face traces help recover this information.

## Reading guide

Page numbers refer to the [92-page manuscript](Cube5.pdf). The linked table of contents is on pages 7–8.

| Pages | What to look for |
| --- | --- |
| 1–6 | Theorem 1.1, the five branches in Figure 1, related work, and a guide to the proof |
| 9–17 | Reflection, first and second variations, profile comparison, and section estimates |
| 18–33 | Joint constraints on sections and the variable compression construction |
| 34–59 | Circular fibers, the three-ball branch, and the transition from disks to slabs |
| 60–85 | The first two transitions and the four-ball branch between them |
| 85–88 | Completion of the induction, equality cases, flat tori, rectangular boxes, and stability |
| 89–90 | Appendix A. An independent eight-interval check of the height estimate in Section 12 |
| 91–92 | Appendix B. Computational checks, AI disclosure, and references |

## Build the paper

Run the commands below from the directory containing [Cube5.tex](Cube5.tex). Use TeX Live with Latin Modern, TikZ, microtype, fancyhdr, and the AMS packages.

~~~sh
latexmk -pdf Cube5.tex
~~~

Alternatively, run pdfLaTeX three times to resolve the table of contents and cross-references.

~~~sh
for pass in 1 2 3; do
  pdflatex -no-shell-escape -halt-on-error Cube5.tex || break
done
~~~

The bibliography is in [references.tex](references.tex), and [profile.tex](profile.tex) draws Figure 1 with TikZ. The build requires no external images, BibTeX database, or verification run.

## Reproduce the finite checks

### Inspect the files

Run these commands **before rebuilding the PDF**. The checksum manifest includes the distributed PDF, whose metadata may change when rebuilt. The second command lists the eight entry points without running the calculations.

~~~sh
sha256sum -c SHA256SUMS
python3 -B verify.py --list
~~~

### Run the checks

The recorded run used Linux, Python 3.12.14, and GCC 14.2.0. Keep Python assertions enabled and leave `PYTHONOPTIMIZE` unset. The C++ checks require C++20, signed 128-bit integers, and UndefinedBehaviorSanitizer (UBSan).

The following command runs only the five-dimensional comparison at $v=4\pi/81$.

~~~sh
CXX=g++ JOBS=3 python3 -B verification/joint/check.py
~~~

Use the top-level runner to run all eight groups in sequence.

~~~sh
CXX=g++ JOBS=3 python3 -B verify.py
~~~

The [top-level runner](verify.py) works on a temporary copy of [verification/](verification/) and writes fresh logs to a new directory whose name starts with `cube5-run-` in the current working directory. It stops if a group exits with an error or its last output line does not begin with `PASS`. The original [logs](logs/) remain unchanged.

| Entry point under `verification/` | Estimate | Recorded output |
| --- | --- | --- |
| [joint/check.py](verification/joint/check.py) | Five-dimensional comparison at $b$ | [Log](logs/joint_check.log) |
| [joint/lower.py](verification/joint/lower.py) | Lower-dimensional comparisons at $b$ | [Log](logs/joint_lower.log) |
| [disk/check.py](verification/disk/check.py) | Circular fibers | [Log](logs/disk_check.log) |
| [three/check.py](verification/three/check.py) | Open three-ball branch | [Log](logs/three_check.log) |
| [last/check.py](verification/last/check.py) | Disk branch and the disk–slab transition | [Log](logs/last_check.log) |
| [first/check.py](verification/first/check.py) | First transitions in dimensions four and five | [Log](logs/first_check.log) |
| [four/check.py](verification/four/check.py) | Four-ball branch and initial bounds at $a$ | [Log](logs/four_check.log) |
| [crossing/check.py](verification/crossing/check.py) | Remaining cases at $a$ | [Log](logs/crossing_check.log) |

Here $a=6561/(8192\pi^2)$ and $b=4\pi/81$. Appendix B explains the reported margins and how to interpret the logs.

The archived logs come from an earlier run of the eight entry points. The top-level runner was added later. Its `--list` mode has been checked, and an end-to-end run through this wrapper remains untested.

### Independent checks

The [supplement](supplement/) contains two short Python checks that can be run separately. Compare their output with [constants.txt](supplement/constants.txt) and [height.txt](supplement/height.txt).

~~~sh
python3 -B supplement/constants.py
python3 -B supplement/height.py
~~~

## Use of generative AI

ChatGPT (OpenAI) assisted with proof strategies, estimates, verification code, and manuscript preparation. Pages 1 and 91 of the [paper](Cube5.pdf) describe its role and the scope of the computational evidence.
