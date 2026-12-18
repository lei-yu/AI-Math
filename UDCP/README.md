# Opposite-Order Couplings on Random Projections and Pentagon Codes for the Binary Adder Channel

Research draft by Lei Yu. All rates are in bits per channel use.

    1.32107747005175 < C_Sigma < 1.457678321288

The exact unrestricted sum capacity remains open in this work.
Theorem 8.1 is an exact result for specified first-user codebooks
and restricted second-user templates.

## Manuscript

- [PDF](UDCP.pdf)
- [LaTeX source](UDCP.tex)

## Guide to the relative entropy estimates

- Corollary 5.2 defines Delta with the original randomization in Section 4.5.
  It is a sign-averaged and order-averaged divergence divided by blocklength.
- Theorem 5.4 proves Delta >= 10^-9 at every rate and blocklength.
  The proof uses the original index probabilities, including their
  interpolation on the probability grid. Equations (22) and (23)
  are lower bounds on the same quantity and are combined with weights
  0.02 and 0.98.
- Theorem 5.6 establishes a rate-dependent bound, including Delta > 10^-5
  for R <= 1.45. Its fixed-order inequality holds for deterministic
  choices with 2 <= 2^(2 beta_i) <= 2.837.
- Theorem 5.7 uses a separate rule with endpoint randomization. Its
  relative entropy is Delta_ep. The two gaps are never added together.
  The main gain comes from the change in the parameters. Appendix A
  lists the full set of 61 endpoint vectors.

## Reproduce the checks

Use Python 3.10 or later, standard library only, with assertions enabled.
Run from the extracted folder. Keep the files together because the
new scripts import the earlier arithmetic and parameter tables.
No numerical optimizer is required. The endpoint computation is the
largest and can take several minutes.

    python3 cert.py
    python3 pentagon.py
    python3 udcp_lower.py
    python3 udcp_obstruction.py
    python3 udcp_baseline.py
    python3 udcp_upper.py
    python3 udcp_delta.py
    python3 udcp_endpoints.py
    python3 udcp_endpoint_gap.py
    python3 udcp_response.py

Verification.txt records the output from all ten runs.

- cert.py checks the scalar entropy contradiction in Theorem 3.1.
- pentagon.py checks the six-bit seed, collision graph, edge witnesses
  and counts for the length-1200 construction.
- udcp_lower.py includes the four-state families and lower bounds on
  the weighted template counts for Theorem 7.1.
- udcp_obstruction.py checks the colliding example in Theorem 5.3.
  The rate of 1.438 is feasible for a relaxation only.
- udcp_baseline.py checks the preliminary 17-projection converse.
- udcp_upper.py checks the nine-projection rule of Section 4.5 and
  supplies reusable integer routines and constants.
- udcp_delta.py verifies the response and variance inequalities for
  Theorem 5.4 and the final contradiction.
- udcp_endpoints.py evaluates the right side of (33) divided by kappa.
  The successive rows in W_ENDPOINTS are the rows of Appendix A.
- udcp_endpoint_gap.py verifies the bound on Delta_ep in (34) and
  the final directed comparison.
- udcp_response.py verifies the scalar constants in Theorem 5.6.

## Compile

With a TeX distribution containing amsart, geometry, mathtools,
booktabs and hyperref, run the following command twice.

    pdflatex -interaction=nonstopmode -halt-on-error UDCP_Region.tex

The bibliography is in the TeX file. The numerical certificates cover
the finite computations. They do not constitute a formal verification
of the mathematical arguments. Independent author review and Lean
verification remain outstanding.
