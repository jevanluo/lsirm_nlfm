# factorana native workflows

The two independent files use the same observed Verbal Aggression data as the Mplus examples. Neither file sources another script or defines a likelihood, gradient, helper, or callback function.

- binary_factorana.R: binary logistic LSIRM. The input file uses 0/1; the native logit component receives categories 1/2.
- grm_probit_factorana.R: three-category cumulative-probit LSIRM. This is the ordered-probit counterpart of the logistic GRM; factorana 1.7.1 has no native cumulative-logit GRM component.

Each file reads the responses, obtains data-based starts, defines and fits the model, recovers the parameters and person EAP scores, and saves the results and interaction maps. Install the dependencies listed in the opening comment in your usual R library. Run each script from this folder so it can find the data.

When working through the scripts interactively, start the ordered-probit example in a fresh R session. Its ordered cutpoints are recovered from the named parameter vector. The `_thresh_1` slot is the first cutpoint and `_thresh_2` is the increment to the second. To inspect saved coefficients, use `native_parameters` from `results/grm_probit/fit.rds`, or restore the names from the `parameter` column when reading `native_parameters.csv`.

## Native parameterization and constraints

The native factors are alpha, u1 and u2. All primary-trait loadings are fixed to one, its variance is estimated, and the two coordinate factors share variance gamma. Coordinate-square loadings are fixed at -0.5, and primary-trait square loadings are zero. Item-coordinate loadings are v. The reported unit-coordinate representation is

    z = u/sqrt(gamma)
    w = v/sqrt(gamma)
    lambda = sqrt(gamma)*v
    beta = factor_threshold - sum(v^2)/2

Thus the fixed native quadratic coefficient -0.5 corresponds to canonical q = -gamma/2. All reported maps use canonical z and w.

factorana 1.7.1's native quadratic-loading equality-name mapping is not used. Its exposed Rcpp constraint setter fixes the quadratic coefficients, and its native factor-variance equality ties variance 3 to variance 2. The native variance-3 input slot is retained in the score vector so that its derivative contributes to the common variance. The native likelihood copies variance 2 into variance 3; maxLik fixes the unused variance-3 input slot and excludes that score column from optimization. The native input vectors have 74/98 slots, while the optimizer estimates exactly 73/97 parameters.

The fitting call passes factorana's existing evaluate_loglik_only_cpp and evaluate_obs_scores_cpp functions directly to maxLik. No custom objective or gradient is defined. The native active gradient was checked against finite differences, including the primary-trait variance and the shared coordinate variance. In the full 24-item binary probe, the maximum error over the selected active entries was 2.58e-7. Altering the unused third input slot changed the likelihood by exactly zero. The smaller four-item probe checked every active entry and agreed within 1.66e-7.

## Outputs and integration

Each model has its own results subfolder with native and recovered parameter CSVs, person scores, an RDS record of the actual maxLik fit and native model specification, integration-stage results, and PDF/SVG/PNG interaction maps. The saved record is not represented as a result from factorana's estimate_model_rcpp function.

The scripts fit with seven-point quadrature followed by 15-point quadrature per integration dimension. Person EAP scores use the final rule, and an independent inline probability calculation checks the integrated likelihood. These finite-grid examples do not establish parameter stability under every higher quadrature rule; the grid is editable in the visible fit block. Model-parameter standard errors are not computed. Person-score standard errors are conditional on the fitted parameters.

The maps contain all 316 persons and 24 items. Colors and shapes indicate behavior, and numbers identify items in data/item_names.csv. No uncertainty regions are drawn. Reporting reflections are applied jointly to item and person coordinates, and distances are preserved.

## Executed runs

Both full seven-to-15-point runs reported successful optimization (code 0). The binary logit fit estimated gamma = 0.140762 and primary-trait variance = 2.679058, with native log likelihood -3816.542186. The ordered-probit fit estimated gamma = 0.382232 and primary-trait variance = 0.630679, with native log likelihood -6045.079686.

These examples use one data-based start and finite 15-point fixed integration. The binary gamma estimate differs from the archived Mplus estimate of 0.273144 obtained with 31-point adaptive integration. The scripts demonstrate the complete workflow; a numerical comparison of parameter estimates needs further quadrature/start refinement. Implementation checks do not establish that parameter estimates are stable across integration rules.
