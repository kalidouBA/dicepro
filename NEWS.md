# dicepro (development version)

* New **`dicepro_robust()`** (*DICEPro Robust*): one platform factor per gene, shrunk toward their median, a residual column that holds only the expression the known cell types do not explain, a Huber loss on relative residuals and an exact sum to one; `dicepro_robust_prepare()` selects the genes. Adds `nnls` and `quadprog` to Imports.
 * added the missing the **log-Jacobian of the arcsinh transform** into the objective in `nmf_lbfgsb()` 
* **changed the sum-to-one violation** in `nmf_lbfgsb()` (it was `|1 - total violation|`), and `best_hyperParams()` now filters and builds the Pareto front on the total violation directly.

# dicepro 1.0.2

 * First release of dicepro
 * Semi-supervised deconvolution of bulk RNA-seq data
 * Integration of supervised methods (CIBERSORTx (CSx), CIEBRSORT (CS), FARDEEP, DCQ)
 * Discovery of unknown cell types using NMF with L-BFGS-B optimization
 * Automatic hyperparameter selection via Pareto frontier
 * Includes benchmark datasets BlueCode and CellMixtures
