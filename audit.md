# Scope and checks

## What the continuum claim covers

- Unit follower load, no internal dissipation, no tip mass, total external drag γ uniformly spread over one patch. The adjoint end conditions include the load in both equations.
- Fixed λ and ε tending to zero, placement s in the full closed band. Below threshold the destabilizing mode number diverges. Its simple-pole perturbation interval may shrink.
- Above threshold the positive constant in the gain bound is existential. The proof keeps the exact nearest mode at resonance and splits off the constant kernel from the remainder. Positivity has to survive suppression of the mean. A positive unscaled mean product alone would not justify passing to finite gain.
- The contour continuation fixes geometry first. It proves strict modal stability in the stated interval. It gives no bound on transient amplification, no critical assertion at equality and no stability theorem for arbitrary strength.

## Independent checks

The disk enclosures for the undamped spectrum use the exact second-derivative energy identity. The determinant check in constants.py works with the clamped basis for both adjoint and direct boundary pairs. The limiting slope is −2 sin τ because the exponential at the first node is sin τ − cos τ. The code brackets τ using opposite signs and monotonicity proved on the relevant interval. The later-node estimate separates the first maximum by a large margin.

The mode experiment uses the tip basis instead of the clamped basis. A first run of a generic secant solver moved to another node at index 8. Scaling both starting distances by the inverse wave number fixed the branch. The signed separation multiplied by b³ tends toward exp(−τ)/sin τ. The products at midpoint centers have opposite signs at width coefficients .25 and .38 for the six sample indices.

For damped roots, a 384-bit interval matrix exponential and the two-point analytic disk bound check four finite cases. A separate floating calculation at 100 decimal digits uses distinct spatial characteristic roots and an unscaled state. The centers agree within 10⁻⁵⁶. This second calculation is a consistency test only. All four ratios h/ε³ are below .20. None of these disks would disprove the proposed statement.

An additional independent reading checked the adjoint sign, completeness, uniform angle under gain suppression, crossing argument and the four damped roots. The proof of the infinite-dimensional estimates still requires mathematical review.

## Literature scope

We used the linear equations of Tommasini et al. for the column before localizing the drag. Experiments with end mass and work on point dashpot placement are relevant context. The latter was checked at the abstract and bibliographic level. The Cosserat-rod onset problem has a different model. We did not locate the stated all-gain question with a cubic placement-dependent width scale in the sources screened on 26 December 2026. This search cannot exclude other prior formulations.
