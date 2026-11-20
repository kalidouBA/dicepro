# dicepro (development version)

 * added the missing the **log-Jacobian of the arcsinh transform** into the objective in `nmf_lbfgsb()` 
* **changed the sum-to-one violation** in `nmf_lbfgsb()` (it was `|1 - total violation|`), and `best_hyperParams()` now filters and builds the Pareto front on the total violation directly.

# dicepro 1.0.2

 * First release of dicepro
 * Semi-supervised deconvolution of bulk RNA-seq data
 * Integration of supervised methods (CIBERSORTx (CSx), CIEBRSORT (CS), FARDEEP, DCQ)
 * Discovery of unknown cell types using NMF with L-BFGS-B optimization
 * Automatic hyperparameter selection via Pareto frontier
 * Includes benchmark datasets BlueCode and CellMixtures
