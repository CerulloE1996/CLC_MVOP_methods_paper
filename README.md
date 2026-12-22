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

The saved model fits are not included either, because they contain the participants' covariates. The scripts for the tables and
figures of the APMS analysis read them from `real_APMS_CLC_MVOP_fits/`, and `R_run_APMS_CLC_real_data_BayesMVP.R` reads one
of them for its starting values.

## Reproducibility Guide

### 1. Simulation Study (`sim_study_CLC_MVOP_LKJ3_3_final/`)
- `make_the_CLC_DGMs_with_no_calibration_and_check_them_by_simulating.R`: builds uncalibrated CLC-MVOP data-generating
  mechanisms from posterior medians of the empirical APMS 2007 fits and verifies them by simulation.
- `settings_of_the_CLC_MVOP_sim_study_every_cell_on_the_local_HPC.R` and
  `sim_study_CLC_MVOP_LKJ3_3_final/override_settings_for_LKJ3_3_final.R`: full 288-cell main factorial design plus
  24 reference-test comparison cells (312 cells total). The tracked settings files keep the initial-stage
  `MCSE_target = 0.50` and `min_runs_needed = 30`; the published final 312-cell run lowered the stopping target via a
  separate `CLC_SIM_SETTINGS_FILE` override to `MCSE_target = 0.25` percentage points across the largest of the three
  parameter-group jackknife MCSEs (clinical-band Se, clinical-band Sp, and prevalences) with no fixed minimum replicate
  count.
- `CLC_MVOP_run_sims.R`, `CLC_MVOP_sim_helpers.R`, `R_fn_simulate_CLC_MVOP_data.R`,
  `CLC_MVOP_set_the_sampling_iterations_of_every_cell_from_the_pilot.R`: simulation runner, data generator, and
  pilot-based iteration sizing.
- `R_table_the_CLC_MVOP_sim_results_for_the_paper.R`: summarises the kept fits of each cell.
- `R_table_the_CLC_MVOP_sim_ranking_tables.R`: makes the simulation tables of the paper from the results of the 312 cells
  (15,352 kept fits) in `sim_study_CLC_MVOP_LKJ3_3_final/`:
  `value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv`,
  `RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds`, `simulation_results_by_test.csv` and
  `value_and_MCSE_of_the_DGM_1_comparisons_with_binary_references_for_the_paper_tables.csv`. The same folder has the
  results of every estimand (`RMSE_bias_coverage_and_width_of_every_estimand_and_cell_for_the_paper_tables.csv`), the true
  values of the six DGMs (`true_values_of_DGM_*.csv`) and the six simulation figures (`Sim_study_*.png`).
- `R_table_the_LKJ_pilot_simulations_of_the_correlation_priors.R`: the table of the pilot simulations of the LKJ priors.
- `R_Brugha_weighted_and_naive_M1_M2_estimators_on_the_simulated_datasets.R`: the weighted and naive estimators of the
  prevalence of both conditions on the simulated datasets (sources `R_fn_sim_CLC_v11_BayesMVP.R`; outputs in
  `Brugha_and_naive_estimators_on_the_CLC_sim_datasets/`).
- `simulation_app/`: the interactive simulation tables (R shiny; `app.R`, `results.tsv`, `style.css`), online at
  https://cerulloe1996.github.io/CLC_MVOP_methods_paper/.

### 2. APMS 2007 Application, Model Comparison, Diagnostics & Sensitivity Analyses
- `R_bridge_APMS_2007.R`, `R_bridge_covariates_v2.R`, `R_covariates_expanded.R`: reads APMS 2007 and builds the
  ordinal outcomes, 11 demographic/clinical covariates, 12 phase-one strata, and priors.
- `R_run_APMS_CLC_real_data_BayesMVP.R`, `R_run_APMS_CLC_prior_only_check.R`,
  `R_run_APMS_CLC_locked_priors_BayesMVP.R`, `R_fn_build_locked_APMS_4_prior_sets.R`: fits the 25 model specifications,
  prior-only checks, and marginal LOO. Source `R_run_APMS_CLC_prior_only_check.R` in the project directory after setting
  `inputs_of_this_fit` to a named R list with 6 keys (`config_name`, `corr_mode`, `output_dir`, `n_burnin`, `n_iter`,
  `seed`); source `R_run_APMS_CLC_locked_priors_BayesMVP.R` after setting `inputs_of_this_fit` with its 10 required keys
  (`prior_set_name`, `corr_mode`, `use_label_constraint`, `prior_only`, `output_dir`, `n_chains_burnin`,
  `n_chains_sampling`, `n_burnin`, `n_iter`, `seed`); `R_run_APMS_CLC_real_data_BayesMVP.R` reads `inputs_of_this_fit`
  with upper-case keys.
- `correlation_residuals_of_the_locked_baseline_fits/correlation_residuals_of_each_fit.R`: produces the model-fit
  correlation residual plot (`correlation_residuals_of_each_fit.png`) and ranking table.
- `R_table_the_sensitivity_fits_of_LOO_1.R` -> `sensitivity_fits_of_LOO_1/rows_of_the_sensitivity_table.txt`.
- `R_table_the_posteriors_of_the_best_CLC_fits_side_by_side.R`, `R_figure_1`--`R_figure_5` -> outputs in
  `paper_tables_of_the_locked_baseline/`.
- `R_table_the_nonzero_accuracy_covariates_of_the_best_CLC_fits.R` and
  `R_table_the_prevalence_covariate_odds_ratios_of_the_best_CLC_fits.R`: the covariate effects on the accuracy of each test
  and on the prevalences (outputs in `paper_tables_of_the_locked_baseline/`).
- `R_table_the_priors_of_the_APMS_CLC_MVOP_models_for_the_paper.R`: the tables of the priors.
- `R_check_weighted_APMS_positive_rates_against_the_model.R`: the published APMS 2007 prevalences, reproduced from the survey
  data and step by step to CLC-MVOP (`output_of_the_published_APMS_prevalence_tables.txt`).
- `sensitivity_fits_of_LOO_1/LOO_of_the_pooled_covariate_effects_fits.tsv` and
  `sensitivity_fits_of_LOO_1/clinical_estimates_of_the_pooled_covariate_effects_fits.tsv`: the exact re-LOO and the clinical-band
  estimates of the fits with partially pooled covariate effects (their table, and the two
  `APMS_marginal_pooling_*.pdf` figures drawn by `R_figure_5_marginal_LOO_comparison_of_the_models.R`).
- `R_table_min_ESS_nRhat_and_percent_divergent_of_every_CLC_real_fit.R` ->
  `min_ESS_nRhat_and_percent_divergent_of_every_CLC_real_fit.csv`.
- `R_table_CI_against_partial_CI_of_the_perfect_reference_fits.R` ->
  `table_CI_against_partial_CI_of_the_perfect_reference_fits.csv`.
- `R_prove_the_marginal_LOO_of_BayesMVP_matches_Stan.R`, `R_fn_sim_bin_COVID_19_LC_MVP_data.R`,
  `R_fn_sim_mixed_bin_ord_LC_MVOP_data.R`: verifies BayesMVP marginal LOO against Stan.

All scripts run from the repository root directory with relative paths.

## Author

Enzo Cerullo
