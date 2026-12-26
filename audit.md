# Review notes and limitations

## Physics and scope

We checked the equations and claims of the sources in Section 14. Tsuzurugi version 16 addresses compatibility at prescribed axial wave numbers, guarantees at shifted zero and an interval of common instability. Islam et al. give an attainable upper envelope over wavevectors and grouped angular measures. The earlier Physics Commons angular-cap question uses a common flux and arbitrary directions. The hidden-growth question uses a single prescribed wave number with an increasing list of noisy moments. Here the angular law is chosen first and its peak is taken over all real axial wave numbers. In particular, the shifted zero mode provides a lower bound that is strictly too low for this benchmark.

We searched for fast-flavor growth, temporal instability, angular moment constraints and related limits. We found no determination of the small-flux prefactor. The search is limited to the literature and project records inspected. A related result using different terminology might exist.

The given support condition, reflection, fixed ratio of the two supplied moments, axial symmetry, collisionless model and unrestricted wave numbers matter. The finite-beam minimizers are not presumed to be physically realized in any specific astrophysical fluid. The proof does not cover nonaxisymmetric perturbations, initial-value amplification over finite times or nonlinear flavor equilibration.

## Proof checks

- Negative wave numbers can make the numerator change sign. Taking its weighted mean in the imaginary equation before bounding the variance rules out nonreal squared frequencies. Replacing k by its absolute value is used only after this step.
- A zero-velocity population cancels from the signed distribution. It is allowed when replacing the inverse moment equality by a budget. The budget is shown to bind at any positive-flux optimum. Imposing it as an equality in advance would obscure compactness.
- The relaxed dual is obtained by finite separation followed by a limit. At positive velocity the kernel extends by zero at infinite wave number to growth ratio. Integration removes a possible dual atom there. The finite-support contradiction counts the endpoint at one separately and includes a possible additional root to the right.
- The degree argument for uniqueness at finite flux is applied to the mean of two optima so that the support count applies to their union. The primal zeros are double because the active ratios are interior in the positive half-line.
- The exact sign tests have been cross-checked using a different symbolic implementation with rational polynomial root counts. The five numerators have no roots on their test intervals and are positive at zero. The resulting upper estimate for j is below 0.309. The strict inequality j < 1/π is needed to exclude the continuous limit.
- Cut identities are passed to limits at points without limiting atoms. The argument uses uniform local mass bounds before the stronger site-count bound is available. The cutoff estimate in Section 9 needs only a finite second moment of the exponentially decaying kernel against uniformly locally bounded measures.
- The complex strip argument divides out only finitely many zeros at a time. Neighboring phase increments bound the sum over all sites by monotone convergence. The bounded block sums then force exact equilibrium. Poisson summation reduces the concavity argument to spacings at least π.
- The cutoff in the original velocity variable is small. Pushing the discarded portion up to that cutoff preserves mass and costs only a quadratic error in the mean. The reverse estimate uses the squared exponential weight in the integrated dual inequality. Both are needed for the factor two in the rate.
- Numerical checks of peaks are illustrative. The rational checker verifies the finite inequalities only. Neither computes the optimal lattice spacing or establishes convergence of the prefactor.
