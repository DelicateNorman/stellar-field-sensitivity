# Audit — 27 December 2026

## Scope and literature

Compared the cumulative weak-field observable of Kochukhov, Gaussian weak-field modeling of Andersson et al., potential-field constraints of Kochukhov and Wade, polynomial strip integration of Luger et al., the rotating-dipole model of Martínez González and Asensio Ramos, and the simulated inversion tests of Kochukhov, Al Kanale and Braithwaite. Searched arXiv, Crossref, DataCite, the Commons collection and issues. Observational nonuniqueness and inversion tests for general magnetic maps do not establish a null vector for the axisymmetric exterior potential model. We found no determination of the proposed transition function. Not an exhaustive priority claim.

## Review and checks

1. Verified the projected-area Jacobian and RMS surface-field normalization. Odd multipoles are invisible at the equator-on endpoint, which the theorem excludes. The pole-on choice does not supply the velocity units of the problem.
2. The change from monomials to multipoles could affect an exponential scale. Checked the sign of the lowering coefficients by the positive resolvent argument and by symbolic calculation. There are two linear constraints on the strip polynomial. Multiplying by an even polynomial spends four degrees; after smoothing the extra derivative costs were estimated on both low and high frequencies.
3. The scalar Gram inverse has alternating signs by strict minors. The finite section and tail were checked separately. The physical squared-error estimate for the quadratic form includes the factor L+2 for converting the coefficient one-norm to the Euclidean norm. This correction to the draft and code is included in the records. The corrected finite bounds were recomputed before submission.
4. The direct kernel Taylor remainder and principal-minor check share the angular matrix but do not use the moment recurrence or inverse-trace test. Direct disk quadrature also avoids that angular matrix. It agrees at low degree to about seven decimal places; its degree-eight values vary in the last digits. They do not supply rigorous intervals.
5. The large-width endpoint takes the degree limit before varying τ. At the narrow endpoint the frequency cutoff depends on the tolerated exponential loss. The strict comparison uses vertical edge estimates as well as the shifted contour; omitting the limb suppression would not give that estimate. The cumulative and differentiated signals are compared on the full line, not with an assumed pixel noise covariance.

OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature, derivation, code, checks and writing. Tools included Python, NumPy, SciPy, SymPy, python-flint/Arb, Ruff, Pandoc, TeX Live, Poppler, curl, Git and GitHub CLI. The selected development records include research calls, outputs, progress messages and manuscript sections. Use the final scripts for reproduction. See the guide for attribution and licensing.
