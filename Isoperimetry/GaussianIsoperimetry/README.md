# Exact Gaussian Isoperimetry in Product Spaces

**Lei Yu** — Nankai University

This repository accompanies the manuscript *Exact Gaussian Isoperimetry in Product Spaces*. It contains the paper and the exact-rational computational certificates used in its proof of the explicit small-volume result for Euclidean cubes (Theorem 17.1).

## Manuscript

- [PDF](GaussianIsoperimetry.pdf)
- [LaTeX source](GaussianIsoperimetry.tex)

The paper gives a one-factor entropy-profile criterion for exact Gaussian isoperimetry at small volumes in product spaces. Section 16 extends the uniform bounds to suitable nonsmooth limits via Milman's approximation principle. Section 17 treats relative Euclidean isoperimetry in cubes and establishes

$$
\inf_{n\ge 1} I_n^\square(a)=\pi I_{\mathrm G}(a),
\qquad 0<a\le \Phi(-6.57),
$$

where $I_{\mathrm G}=\varphi\circ\Phi^{-1}$ is the standard Gaussian isoperimetric profile and $\Phi$ is the standard Gaussian distribution function. The endpoint is approximately $2.5157631\times10^{-11}$.

## Reproduce the computational certificates

Use Python 3 and SymPy. The certificates have been tested with Python 3.13.5 and SymPy 1.14.0. From the repository directory, run:

```bash
python3 -m pip install -r requirements.txt
python3 cube_calibration_certificate.py
```

A virtual environment can be used to avoid changing the system Python installation:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python cube_calibration_certificate.py
```

On Windows PowerShell, activate the environment with `.\.venv\Scripts\Activate.ps1` instead. Do not run the verifier with `python -O`, which disables assertions. The verifier also rejects optimized mode explicitly.

The program requires no external data, numerical optimizer, or sampling grid. All sign decisions are made with exact rational arithmetic using SymPy and Python's `fractions.Fraction`. Decimal values printed in the output are approximate representations of the certified rational lower bounds, not the values used to decide the inequalities.

### 1. Polynomial calibrations (Section 17.3)

The seven pairs of Bernstein polynomials $P,R$ are stored in `DATA` in `cube_calibration_certificate.py`. Their first Bernstein coefficients are $1$ and $1/3$, respectively; each remaining coefficient is given as an integer divided by $10000$. The variable `x` in the polynomial certificate corresponds to $u=s^2$ in the paper.

For each row the verifier constructs $J,H_0,S,N,D_{\beta,\lambda}$ as in Lemma 17.2 and checks:

- Strict positivity of $S(u)/u$ on $[0,1]$.
- Strict positivity of $D_{\beta,\lambda}(u)/u$ at both endpoints of the stated finite interval of $\lambda^2$ when $\beta<1$.
- For the last row, strict positivity of $D_{1,\sqrt{40}}(u)/u^2$ and $N(u)/u$ on $[0,1]$.

The divisions are exact polynomial divisions. Positivity is certified by conversion to the Bernstein basis and recursive exact de Casteljau subdivision at the midpoint. Positive Bernstein coefficients certify positivity on the entire subinterval. Affine dependence on $\lambda^2$ yields the full parameter intervals, including the unbounded last interval.

### 2. Gaussian volume barriers (Section 17.4)

The seven rows of Table 1 are reproduced below.

| $\beta$ | Interval for $\lambda^2$ | $z_b$ | $z_a$ |
|---:|:---:|---:|---:|
| 0.90 | [22, 27] | 5.88 | 6.22 |
| 0.93 | [27, 30] | 6.22 | 6.28 |
| 0.95 | [30, 34] | 6.28 | 6.33 |
| 0.97 | [34, 36] | 6.33 | 6.41 |
| 0.98 | [36, 38] | 6.41 | 6.45 |
| 0.99 | [38, 40] | 6.45 | 6.50 |
| 1.00 | [40, ∞) | 6.50 | 6.57 |

For every row, with $\lambda_0$ the square root of the left endpoint, the program verifies the two strict barrier inequalities of (17.10) in the equivalent form given in Section 17.4:

$$
\beta z_b>\lambda_0,\qquad
d-\lambda_0 m(z_b)>e^{-(z_a^2-z_b^2)/2}\bigl(\beta-\lambda_0 m(z_a)\bigr),
$$

where $m(z)=\Phi(-z)/\varphi(z)$, and $d$ is the previous row's $\beta$ (or a rational lower bound for $\sqrt{2/\pi}$ in the first row).

Two independent sets of rational bounds are implemented:

- Alternating Taylor bounds for the integral representation of the Mills ratio, integer square-root enclosures, and the degree-16 Taylor lower bound for the positive exponential.
- The rational upper and lower Mills-ratio bounds in the paragraph “Independent verification of the barriers,” with symbolic checks of their derivative identities and the degree-11 Taylor lower bound for the positive exponential.

Both methods certify every row. The last row gives the explicit endpoint $\Phi(-6.57)$.

### Expected output

A successful run ends with:

```text
PASS: all seven independent rational Mills-ratio barrier certificates.
PASS: all polynomial and Gaussian barrier certificates.
```

See [verification_results.txt](verification_results.txt) for a complete successful run. A failed assertion or an exact polynomial division failure causes the verifier to terminate with an error.

## Repository contents

| File | Purpose |
|---|---|
| `GaussianIsoperimetry.pdf` | Author-supplied manuscript |
| `GaussianIsoperimetry.tex` | Author-supplied LaTeX source (renamed to match the PDF) |
| `cube_calibration_certificate.py` | Exact-rational polynomial and Gaussian barrier verifier |
| `requirements.txt` | Python dependency versions |
| `verification_results.txt` | Recorded successful verifier output |
| `README.md` | Documentation and reproduction instructions |

The manuscript source is self-contained, with its bibliography in the LaTeX file. With a standard TeX Live or MacTeX installation, it can be compiled by running `pdflatex GaussianIsoperimetry.tex` twice (or until cross-references stabilize).

## Scope of verification

The Python script checks the finite algebraic and rational inequalities needed for the explicit cube threshold. It does not formalize or verify the analytic, geometric, BV, approximation, or central-limit arguments of the manuscript. The qualitative cube result in Corollary 17.5 is independent of the polynomial certificates. No Lean code is distributed in this repository. The manuscript is preserved as supplied, including its original acknowledgements and references to separate formalization work.

## Citation

Lei Yu, *Exact Gaussian Isoperimetry in Product Spaces*, manuscript.
