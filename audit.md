# Scope and cross-checks

## Literature and status

Checked on 26 December 2026. Pook-Kolb et al. studied common surfaces in this family, including numerical area curves for ratios 1 through 1/5 (their Fig. 8). Hui and Lin §3.2.1 give finite-separation tests with a multigrid method. Convert their critical separations to our units by dividing by half the larger bare mass. Booth, Cox and Okpala discuss local degeneracy and bifurcations. Xie and Prasad obtain the square-root structure under nonvanishing reduced coefficients. Their parameter is slice time. Applying that expansion here would require verifying the two nonvanishing conditions at the actual outermost onset. The initial-data study of Elizondo Lopez and Booth ([arXiv:2610.37938v2](https://arxiv.org/abs/2610.37938v2)) also considers a cosmological term. No source checked supplied the all-ratio conclusion for the stated vacuum data. The exact question is our formulation.

The screen included Brill–Lindquist, common apparent horizon, extreme mass ratio and trapped-surface terms. The catalogue entries PC-12998 and PC-15611 concern horizon dynamics and quasinormal modes. The use of Brill–Lindquist geometry in issue 6919 concerns Bartnik mass. Searches can miss differently worded prior work.

## Proof checks

- The more massive bare mass is 2 and its isolated horizon radius is 1. Neither the physical individual masses at the internal ends nor a proper separation is fixed instead. The stability input is for time-symmetric minimal surfaces with unrestricted normal tests.
- A draft used an incorrect sign at the minimum of log-radius. When s is negative the companion term can increase the derivative. Section 3 now uses only a lower bound of −o(1), proved at fixed negative distance from zero. Section 7 only needs convergence to zero. A separate reading verified the corrected inequality.
- Reviewed Andersson–Metzger's barrier convention and their trapped-region definition. Checked the diameter condition in the compact curvature estimate and the boundary distance in the local estimate. The static lapse is allowed to vanish on the throat, so the argument treats open zero patches and their boundary separately.
- At the north pole h/Q must diverge before expanding. The uniform complex estimates are used to obtain derivatives of the reduced equation. Pointwise real convergence alone would not establish a fold.
- The cap derivative splits as 3/4 and −1. Keeping just the prefactor reverses the net sign. SymPy checks the pullback to polynomials in inverse radius. Direct quadrature of the expression containing the logarithm at 75 digits agrees with −1/4 to better than 10^−65.
- In 16 matched examples the separate inclination formulation agreed to better than 10^−6. Moving either fitted parameter by 0.01 was detected in 32 trials. A separate review also solved the equation using log tan of the half angle at the four central clearances and reproduced the displayed heights.

## Limits

The proof is proposed for review. It gives no explicit positive ratio at which its estimates become effective. The tests are neither rigorous enclosures of nonlinear shots nor a search for all interior branches. A zero eigenvalue, two numerical roots or apparent agreement of a fitted exponent would be insufficient on their own.
