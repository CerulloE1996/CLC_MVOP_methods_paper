# CLC_MVOP_methods_paper

Code, simulation study scripts, figures, and summary tables for the methodological paper introducing the co-morbidity
latent class multivariate ordinal probit (CLC-MVOP) model, with simulation study and application to the Adult
Psychiatric Morbidity Survey 2007 (APMS 2007).

All models are fitted using [BayesMVP](https://github.com/CerulloE1996/BayesMVP), which runs as an extension of
[NicoStan](https://github.com/CerulloE1996/NicoStan) (documentation: https://cerulloe1996.github.io/NicoStan/).
The companion applied APMS 2007 autism and BPD paper repository is at
[autism_BPD_paper](https://github.com/CerulloE1996/autism_BPD_paper).

## Data

The APMS 2007 individual-level data are not included. They are available to eligible researchers on application from
the UK Data Service (Study Number 6379). Scripts read `apms07arch.dta` from the project directory.

## Reproducibility Guide

### 1. Simulation Study (`sim_study_CLC_MVOP_LKJ3_3_final/`)
- `make_the_CLC_DGMs_with_no_calibration_and_check_them_by_simulating.R`: constructs and verifies the 6 data-generating
  mechanisms (DGMs 1--6) directly from the empirical APMS 2007 fits.
- `settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R` and
  `sim_study_CLC_MVOP_LKJ3_3_final/override_settings_for_LKJ3_3_final.R`: full 288-cell factorial design settings.
- `CLC_MVOP_run_sims.R`, `CLC_MVOP_sim_helpers.R`, `R_fn_simulate_CLC_MVOP_data.R`,
  `CLC_MVOP_set_the_sampling_iterations_of_every_cell_from_the_pilot.R`: simulation runner, data generator, and
  pilot-based iteration sizing.
- `R_table_the_CLC_MVOP_sim_results_for_the_paper.R`: generates the cell-level summary CSVs
  (`summary_of_every_cell_for_the_paper.csv`, `value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv`,
  `true_values_of_DGM_1.csv`--`true_values_of_DGM_6.csv`) and all 6 simulation study figures
  (`Sim_study_RMSE_*.png`, `Sim_study_Bias_*.png`, `Sim_study_Coverage_*.png`).

### 2. APMS 2007 Application, Model Comparison, Diagnostics & Sensitivity Analyses
- `R_bridge_APMS_2007.R`, `R_bridge_covariates_v2.R`, `R_covariates_expanded.R`: reads APMS 2007 and builds the
  ordinal outcomes, 11 demographic/clinical covariates, 12 phase-one strata, and priors.
- `R_run_APMS_CLC_real_data_BayesMVP.R`, `R_run_APMS_CLC_prior_only_check.R`,
  `R_fn_build_locked_APMS_4_prior_sets.R`: fits the 25 model specifications, prior-only checks, and marginal LOO.
- `correlation_residuals_of_the_locked_baseline_fits/correlation_residuals_of_each_fit.R`: produces the model-fit
  correlation residual plot (`correlation_residuals_of_each_fit.png`) and ranking table.
- `R_table_the_sensitivity_fits_of_LOO_1.R` -> `sensitivity_fits_of_LOO_1/rows_of_the_sensitivity_table.txt`.
- `R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R`, `R_figure_1`--`R_figure_5` -> outputs in
  `paper_tables_of_the_locked_baseline/`.
- `table_of_the_marginal_LOO_of_the_locked_baseline_fits.R` -> `table_of_the_marginal_LOO_of_the_locked_baseline_fits.md`.
- `R_table_min_ESS_nRhat_and_percent_divergent_of_every_CLC_real_fit.R` ->
  `min_ESS_nRhat_and_percent_divergent_of_every_CLC_real_fit.csv`.
- `R_table_CI_against_partial_CI_of_the_perfect_reference_fits_15_Dec.R` ->
  `table_CI_against_partial_CI_of_the_perfect_reference_fits.csv`.
- `R_prove_the_marginal_LOO_of_BayesMVP_matches_Stan.R`, `R_fn_sim_bin_COVID_19_LC_MVP_data.R`,
  `R_fn_sim_mixed_bin_ord_LC_MVOP_data.R`: verifies BayesMVP marginal LOO against Stan.

All scripts run from the repository root directory with relative paths, and accept configuration through named R `inputs` lists (no command-line arguments or environment variables).

## Author

Enzo Cerullo
