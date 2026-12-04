# OpenMx workflows

Each file is one complete example with no user-defined helper or callback functions:

- openmx_binary.R: binary logit LSIRM.
- openmx_grm.R: three-category logistic graded-response LSIRM.

Run from this folder:

    Rscript openmx_binary.R
    Rscript openmx_grm.R

Install OpenMx, ggplot2, ggrepel and svglite once in your usual R library.

The numbered stages are data import, observed-response starting values, quadrature, model/constraints, fitting, parameter recovery, person scores and interaction maps. The data are the same Verbal Aggression responses used in the Mplus analyses: 316 persons and 24 items. The first data column is the person ID. The item dictionary preserves the original item order.

OpenMx's flexible matrix/algebra interface expresses the logit marginal likelihood directly. This is a custom likelihood written entirely in OpenMx algebras and optimized by mxRun; it does not use the default normal-response RAM likelihood. The explicit matrix likelihood and its native analytic derivatives account for much of the script length.

A single gamma creates q = -gamma/2 for both coordinates and every item. Two coordinate factors and their deterministic squares represent the interaction. The primary factor T has unit variance, and one common coefficient SD(alpha) sets the free primary-trait variance. One anchor loading is fixed at zero to set orientation. The same reflections are applied to person positions, item positions and linear loadings for reporting.

Each example uses one observed-data start, an initial 11-point Gaussian rule per base factor, and refinement at 31 points. More starts and quadrature checks can be added when using the scripts for a substantive analysis. The examples fit gamma between 0.01 and 5 and recover positions only for gamma > 0. Parameter standard errors and Hessians are not computed; the reported person-score standard errors are conditional on the fitted model parameters.

Outputs are written under results/binary or results/grm: item_parameters.csv, person_scores.csv, fit_summary.csv, native_parameters.csv, fit_record.rds, sessionInfo.txt, and the interaction map in editable PDF/SVG plus a 300-dpi PNG. The full OpenMx fit remains in memory as fit. The compact fit_record.rds avoids serializing its large quadrature caches.

Map numbers refer to data/item_names.csv. Gray points show all persons; item colors and shapes indicate Curse, Scold and Shout. The figures display point estimates and EAP scores, without uncertainty ellipses.
