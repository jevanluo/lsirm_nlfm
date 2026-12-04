# Native mirt workflows

Run binary_mirt.R or grm_mirt.R from this folder, with the whole script. Each file reads the supplied Verbal Aggression data, obtains data-based starting values, defines the model and constraints, fits it, reads results, obtains native EAP scores, and exports the interaction map. Neither file defines a helper or callback function, sources another script, or reads another method's estimates.

Install mirt, ggplot2, ggrepel and svglite before running. In RStudio, set the working directory to the source-file folder. At the command line:

    Rscript binary_mirt.R
    Rscript grm_mirt.R

Both models use logit responses. The model syntax has three Gaussian base factors (T, Z1, Z2) and two deterministic products (Z1*Z1, Z2*Z2). All 48 quadratic loadings share one negative coefficient q. All 24 primary-trait loadings share one coefficient a, with Var(T)=1. This estimates alpha=a*T and Var(alpha)=a^2. The coordinate factors are independent with unit variances, and one item has its second loading fixed at zero to set an axis.

The scripts use native mirt EM estimation, its Gaussian prior and rectangular quadrature, followed by native fscores(..., method="EAP"). They start with 21 quadrature points per dimension and refine at 31. MAXQUAD=40000 permits the 31^3 grid, which exceeds the package default ceiling. AIC and BIC are calculated from the native log likelihood and free-parameter count because the generic AIC/BIC methods return an empty result for these fits in the tested mirt version.

The item positions are w=lambda/gamma, where gamma=-2*q. Baseline thresholds subtract ||lambda||^2/(2*gamma) from the factor thresholds. These operations use the unstandardized coefficients. The same reflections are applied to person coordinates, item positions and linear loadings for reporting. The item dictionary identifies the numbers printed in the map.

Results are under results/binary/ and results/grm/. The scripts save the native fit immediately after estimation, then export item_parameters.csv, person_scores.csv, native_parameters.csv, fit_summary.csv, reporting_orientation.csv, sessionInfo.txt, and PDF/SVG/PNG interaction maps. Person-score standard errors condition on the fitted model parameters. Parameter standard errors are not requested in these instructional fits.

The explicit input checks expect the supplied 316 persons and 24 items. To fit a different test, the item ranges, input checks and item names need to be edited. Numerical settings are visible in each file; these are example fits and do not claim a universal sufficient quadrature count or a verified global maximum.
