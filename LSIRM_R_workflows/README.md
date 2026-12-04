# Six native R workflows for LSIRM

Each example is a separate, complete script:

1. Read the observed responses and item dictionary.
2. Obtain starting values from those responses.
3. Define the model and its restrictions.
4. Fit the model.
5. Read the fitted results and recover LSIRM parameters.
6. Obtain person scores and draw the interaction map.

The six examples contain **no user-defined functions, anonymous callbacks, sourced helpers, or shared fitting engine**. They use ordinary package calls, matrices, assignments and loops. Every script can be read and modified on its own.

| Package | Binary workflow | Ordered workflow | Fitting route |
|---|---|---|---|
| OpenMx | openmx/openmx_binary.R | openmx/openmx_grm.R | Native OpenMx matrices, algebras, analytic gradient and mxRun |
| mirt | mirt/binary_mirt.R | mirt/grm_mirt.R | Native factor-product syntax, equality constraints, mirt and fscores |
| factorana | factorana/binary_factorana.R | factorana/grm_probit_factorana.R | Native factorana model and compiled likelihood/score functions; maxLik optimizer |

All three binary workflows use **logit**. The OpenMx and mirt ordered workflows use the **logistic GRM**. The factorana ordered workflow uses **ordered probit**, its native ordered-response option. It is clearly labeled and should not be described as a cumulative-logit GRM.

## Run an example

Install the packages you need in your own R library. For the complete collection:

    install.packages(c("OpenMx", "mirt", "factorana", "maxLik", "Rcpp",
                       "ggplot2", "ggrepel", "svglite", "ragg", "jsonlite"))

Keep the data folder beside its software's two scripts. Set the R working directory to that software folder and run the chosen script from start to finish. For example, from inside the mirt folder:

    Rscript binary_mirt.R
    Rscript grm_mirt.R

In RStudio, set the working directory to the script's folder and click Source. The examples do not depend on the old generalized scripts, Mplus, or saved estimates from another implementation. When sourced in an R session, the model and its fitted object remain available after execution.

The scripts load the packages from your regular R library and read the supplied files directly from `data/`.

## Data and outputs

Every software folder contains the same Verbal Aggression response files used by the earlier Mplus examples: 316 persons and 24 items. The first column identifies persons. Binary input uses 0/1; ordered input uses 1/2/3. The scripts visibly perform any recoding required by their package. item_names.csv gives the item dictionary. No observations are excluded.

Each script writes to its own results subfolder. Outputs include:

- item_parameters.csv: fitted loadings, recovered item positions and baseline thresholds;
- person_scores.csv: primary-trait and coordinate EAP scores with conditional standard errors;
- fit_summary.csv: link, parameter count, interaction weight, trait variance, likelihood and numerical settings;
- native_parameters.csv and a native or compact fitted-result RDS file;
- interaction_map.pdf, interaction_map.svg and interaction_map.png;

The scripts retain all persons and items in the map. Gray points represent persons; colored symbols and item numbers identify items. Colors and shapes indicate behavior. All reported coordinate changes are reflections applied jointly to item positions, person positions and linear loadings. No map is rescaled to resemble a different fit.

The score standard errors are conditional on the estimated model parameters. These examples do not calculate parameter standard errors or draw position-uncertainty ellipses.

## Parameter scales

OpenMx and mirt use unit-variance coordinate factors. Their common quadratic coefficient gives gamma = -2*q. Item positions are w = lambda/gamma, and baseline thresholds are b - ||lambda||^2/(2*gamma). A common primary loading on a unit-variance factor estimates the primary-trait variance.

factorana uses an equivalent scale: native coordinates u have shared variance gamma, and their quadratic coefficients are fixed at -0.5. If v denotes the native item loading, then:

    z = u / sqrt(gamma)
    w = v / sqrt(gamma)
    lambda = sqrt(gamma) * v
    beta = b - ||v||^2 / 2

The factorana exports include native coordinates/loadings as well as the recovered unit-coordinate scale. Its primary loadings are fixed at one and its primary-trait variance is estimated directly.

## Package documentation

- [OpenMx algebra fit function](https://openmx.ssri.psu.edu/docs/OpenMx/latest/_static/Rdoc/mxFitFunctionAlgebra.html)
- [mirt nonlinear products and model constraints](https://philchalmers.github.io/mirt/reference/mirt.model.html)
- [mirt person scoring](https://philchalmers.github.io/mirt/reference/fscores.html)
- [factorana model and native likelihood interfaces](https://cran.r-project.org/web/packages/factorana/refman/factorana.html)
- [maxLik likelihood and score-matrix interface](https://cran.r-project.org/web/packages/maxLik/refman/maxLik.html)
