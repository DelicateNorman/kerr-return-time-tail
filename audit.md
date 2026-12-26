# Verification and scope

## Physical definitions

- Compared the equations with Fujita and Hikida, arXiv:0906.1420v2, Sections 2 and 3.1. Only separation is taken from the bound-orbit treatment. Here E=1 and there is no outer apoapsis. For this energy the angular equation reduces to a harmonic oscillator in cos θ. The radial acceleration in Mino time is R′/2, continued through the simple turning root.
- Checked the angular measure against Singh and Kesden, arXiv:2306.08054v2, Eq. (21). We retain the flat full-loss-cone angular factor as a definition. We choose the spin measure, periapsis-phase measure and cuts separately. We make no claim about a measured spin distribution, stellar disruptions, proper time, photon arrival times or observational event rates.
- The spherical-orbit critical inclination appears in Hod, arXiv:1707.05680v1, Eqs. (23)–(25). A pointwise orbit expansion alone does not give a tail integrated over spin and impact parameters. Also checked the scope of W. Xin on inclination diffusion and R.-Q. Pan on photon rings. Neither addresses this timelike tail in the stated ensemble. Searches for marginally bound scattering, Kerr time delays, geodesic capture and near-extremal dynamics did not identify an earlier answer. This is a limited search.

## Analytic checks

1. Recovered the cubic independently from the unreduced separated equation. The decreasing h branch with h<0 cannot have R′(x)>0. The reconstructed orbits satisfy q>0 and have no larger root. The changes of variables use absolute Jacobians.
2. Near the negative-u boundary it is necessary to retain δ in the logarithm. The additional logarithmic moment converges with the v² weight. Replacing δ by x there would give an invalid lower bound.
3. In the positive-u region the pole formula can have b=2k. One inverse hyperbolic tangent then has zero argument. A direct evaluation at k=0 is avoidable because the measure has no atom there. The model identity is exact only for the homogeneous model.
4. The moving boundary estimate uses an interval sandwich uniform in phase. Replacing the integrated polar term by its mean inside a step function could affect a finer expansion.
5. An independent pass rederived the cubic, Jacobian, threshold bounds, addition formula and coefficient K. No interchange of the fixed-u asymptotic expansion with integration through u=0 is needed.

## Numerical checks and exclusions

We compared six finite delays including negative u, zero u, a turning point near the observation radius and small w. Relative deviations were below 10⁻⁹. The two-dimensional quadrature agreed with I(u) to within 10⁻⁸ at four u including 10⁻⁷. The rounded A and K checks use Arb at 180 bits, independently of those quadratures. The analytic identity for A uses u=6 sin²v.

The finite slopes in delay.py use differences of (x√u D−F)/(x/u) in log(u/x). At fixed u the 1/Y term in the intermediate radial range gives −8+u[14+(2−u)/(6−u)]. Here 8u comes from the factor r, 6u from the smooth radial part and the remainder from the mean polar term. The bounded endpoint oscillation can perturb finite slopes. We use this test to check the sign and the approach to −8 at small u. It gives no certified remainder in the integrated tail. The fixed-node illustration clips the color range and does not enter the checks.

We have no proof of B, C or H. In particular the transition layer's relative width by itself does not show that the fractional coefficient survives matching with the outer solution.
