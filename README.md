# First common horizon in Brill–Lindquist data

[Research note](proof.pdf) · [LaTeX](proof.tex) · [Audit](audit.md) · [Development record](log.md)

Does the first outermost common minimal surface occur at a quadratic fold for every ratio of the two bare masses? The note gives an argument for sufficiently small ratios, with a two-term asymptotic for the critical coordinate separation. The assertion over all ratios remains open in this submission.

## Reproduce

Use Python 3.12 with SciPy, NumPy, SymPy, mpmath and Matplotlib. Tested versions were 3.12.3, 1.18.1, 2.5.5, 1.14.0, 1.3.0 and 3.11.2 respectively.

~~~sh
sh run.sh
python3 -B figure.py
latexmk -pdf -interaction=nonstopmode -halt-on-error proof.tex
~~~

The first command produces [output.txt](output.txt) on our machine. Last digits and small residuals depend on the numerical libraries. The other commands rebuild [the plot](fold.png) and the paper using TeX Live with newtx and Helvetica fonts.

- [identities.py](identities.py) checks curvature, projection and inner expansion formulas and integrates the original first correction at 75-digit precision.
- [check.py](check.py) verifies rational polynomial primitives for the two reduced cap integrals and the scaled vertex. It also tests 24 invalid records. A constant of integration may vary freely.
- [shoot.py](shoot.py) matches the two full nonlinear shots using flux, DOP853 and logarithmic angles. Positive polar cutoffs introduce truncation error. The last two columns report the equatorial residual and the parameter change with tighter integration tolerance.
- [angle.py](angle.py) checks the fitted parameters in a second integration with meridian inclination and RK45. It tests 32 parameter perturbations. Both programs work with q=exp(−L) and scaled quantities so that adding the coordinate separation shift to 1 never hides it through cancellation.
- [figure.py](figure.py) plots the limiting shot and sampled finite shots. The curves connecting the latter guide the eye.

All computations are auxiliary. They do not certify that a fixed numerical shot is globally outermost, give a rigorous cutoff in mass ratio, or replace the analytic argument. See [actions.jsonl](actions.jsonl) for selected technical excerpts.
