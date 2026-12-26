# Evidence and limitations

## Scope

The physical observable is the growth rate of a moment generating function at fixed tilt. Velocity is a smooth, real, time-independent parallel shear on a rectangular periodic section, with zero average and unit root mean square. Molecular diffusivity is one. A larger transverse cost means a shorter second period. No claim concerns arbitrary stirring, walls, an optimized rate function after Legendre transformation or a constraint on viscous dissipation.

The primary papers in the note cover large deviations in shear dispersion, elliptic standing waves, sharp cylinder inequalities and their degenerate stability. Searches also covered periodic potential optimization and transverse symmetry breaking. Nearby Physics Commons items include PC-3128 on spontaneous stochasticity and PC-15700 on stratified shear waves. Neither concerns this constrained exponential moment. A limited search cannot establish priority.

## Proof checks

- The one-dimensional parameter is fixed by a variance after rescaling the eigenfunction. We differentiate at fixed period, exclude multiple repeats and distinguish parameter m from modulus sqrt(m).
- Removing translation and scale precedes the quartic calculation. Relaxation includes both the constant and second transverse Fourier modes. The latter has a factor one half in its squared norm. A preliminary Hessian normalization was corrected by re-expanding the homogeneous deficit. The final lower bound uses two completions of squares. The symbolic test checks the entire polynomial identity. An independent floating-point check reconstructs the degree-eight deficit at nine amplitudes for each of nine parameters, and uses a gradient integral to check the fourth-order estimate.
- Near zero, the reduced functional has an exactly vanishing derivative at the stripe endpoint. A leading expansion alone would not fix the endpoint maximizer. Near one, the argument uses the sharp cylinder theorem at equality together with a neighborhood uniform in the length of the torus. These compactness and reduction arguments require expert review. The note gives no explicit cutoff for either endpoint regime.

## Finite checks

- The two-sided integer Fourier representation of the squared trial gives exact moments by convolution. The independent tensor test uses evenness of these particular examples. If the largest index is k, the fourth power has degree at most 4k and 2k+1 midpoint nodes on a half-period suffice for cosine polynomials. Complete integrals are recomputed by the AGM with an enclosed tail. The two enclosures overlap with differences bounded by 10^(-50).
- Fifteen strict wins below the critical cost include one at relative detuning 10^(-12). The verifier rejects their use at the critical cost, bad formats and false gains. A separate test translates each example by one quarter period, introducing imaginary coefficients while preserving its moments.
- The search used 14 elliptic parameters, three transverse costs, six starts and a 24 by 24 even cosine basis. The largest apparent gain at threshold was about 1.7 times 10^(-16). Re-evaluating a rounded candidate from each critical search at 320 bits gave fourteen negative differences. This concerns the rounded polynomials only. There is no global exclusion of other shapes or parameters.
