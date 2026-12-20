## The pilot simulations for the pooled-correlation LKJ prior (table_LKJ_pilots_of_the_sim of the CLC-MVOP methods paper).
## DGM 2, N = 7500, 10% verified, pooled correlations and cut-points, Beta(2, 3) weights; LKJ(2), LKJ(3) and LKJ(4) on both
## components; true correlations one draw from the free prior, one draw from the clinically bounded prior, or at their
## medians. Each folder is summarised by R_table_the_CLC_MVOP_sim_results_for_the_paper.R (same kept fits, same locked
## clinical middle bands, same RMSE and coverage), then: Overall = mean of the Se, Sp and prevalence sets.
## Writes table_of_the_LKJ_pilots_of_the_sim_in_LaTeX.txt (the rows and the note) and its CSV.
##
## ---- Settings ------------------------------------------------------------------------------------------------
LKJ_pilot_script_dir <- getwd()
LKJ_pilot_runs_dir <- if (dir.exists(file.path(LKJ_pilot_script_dir,
                                               "sim_study_CLC_MVOP_DGM_2_LKJ3_3_B23_one_draw"))) {
        LKJ_pilot_script_dir
} else {
        file.path(dirname(LKJ_pilot_script_dir), "Autism_BPD_paper")
}
LKJ_pilot_out_dir <- LKJ_pilot_script_dir
##
## (one row a pilot folder, in the order of the table)
LKJ_pilot_rows <- data.frame(folder = c("DGM_2_LKJ2_2_B23_one_draw", "DGM_2_LKJ3_3_B23_one_draw", "DGM_2_LKJ4_4_B23_one_draw",
                                        "DGM_2_LKJ2_2_B23_bounds_one_draw", "DGM_2_LKJ3_3_B23_bounds_one_draw",
                                        "DGM_2_LKJ4_4_B23_bounds_one_draw", "DGM_2_LKJ2_2_B23_medians", "DGM_2_LKJ3_3_B23_medians"),
                             label = c(rep("Free, one draw", 3), rep("Bounded, one draw", 3), rep("Free, medians", 2)),
                             eta = c(2, 3, 4, 2, 3, 4, 2, 3),
                             stringsAsFactors = FALSE)
##
LKJ_pilot_summaries <- list()
for (LKJ_pilot_index in seq_len(nrow(LKJ_pilot_rows))) {
        LKJ_pilot_folder <- file.path(LKJ_pilot_runs_dir, paste0("sim_study_CLC_MVOP_", LKJ_pilot_rows$folder[LKJ_pilot_index]))
        LKJ_pilot_summary_dir <- file.path(tempdir(), LKJ_pilot_rows$folder[LKJ_pilot_index])
        if (!dir.exists(LKJ_pilot_summary_dir)) dir.create(LKJ_pilot_summary_dir)
        inputs <- list(CLC_SIM_SCRIPT_DIR = LKJ_pilot_script_dir,
                       CLC_SIM_OUTPUT_DIR = LKJ_pilot_folder,
                       CLC_SIM_TABLE_OUT_DIR = LKJ_pilot_summary_dir,
                       CLC_SIM_INCLUDE_PILOTS = "1",
                       CLC_SIM_ALLOWED_NS = "7500",
                       CLC_SIM_MAKE_FIGURES = "0")
        ## (the summary CSV is written before the LaTeX of the main tables, which these one-cell folders do not need)
        try(source(file.path(LKJ_pilot_script_dir, "R_table_the_CLC_MVOP_sim_results_for_the_paper.R")), silent = TRUE)
        LKJ_pilot_summary <- utils::read.csv(file.path(LKJ_pilot_summary_dir, "summary_of_every_cell_for_the_paper.csv"),
                                             stringsAsFactors = FALSE)
        if (nrow(LKJ_pilot_summary) != 1L) stop(paste0("Expected one cell in ", LKJ_pilot_folder))
        LKJ_pilot_summaries[[LKJ_pilot_index]] <- LKJ_pilot_summary
}
LKJ_pilot_all <- do.call(rbind, LKJ_pilot_summaries)
LKJ_pilot_table <- data.frame(label = LKJ_pilot_rows$label, eta = LKJ_pilot_rows$eta, n_kept = LKJ_pilot_all$n_kept,
                              RMSE_Se = LKJ_pilot_all$Se_RMSE, RMSE_Sp = LKJ_pilot_all$Sp_RMSE,
                              RMSE_prev = LKJ_pilot_all$prev_RMSE, RMSE_PrA = LKJ_pilot_all$PrA_RMSE,
                              cov_Se = LKJ_pilot_all$Se_cov, cov_Sp = LKJ_pilot_all$Sp_cov,
                              cov_prev = LKJ_pilot_all$prev_cov, cov_PrA = LKJ_pilot_all$PrA_cov,
                              stringsAsFactors = FALSE)
LKJ_pilot_table$RMSE_overall <- (LKJ_pilot_table$RMSE_Se + LKJ_pilot_table$RMSE_Sp + LKJ_pilot_table$RMSE_prev) / 3
LKJ_pilot_table$cov_overall <- (LKJ_pilot_table$cov_Se + LKJ_pilot_table$cov_Sp + LKJ_pilot_table$cov_prev) / 3
utils::write.csv(LKJ_pilot_table, file.path(LKJ_pilot_out_dir, "table_of_the_LKJ_pilots_of_the_sim.csv"), row.names = FALSE)
##
## (best per column within each set of true values: lowest RMSE; coverage closest to 95%)
LKJ_pilot_RMSE_cols <- c("RMSE_Se", "RMSE_Sp", "RMSE_prev", "RMSE_PrA", "RMSE_overall")
LKJ_pilot_cov_cols <- c("cov_Se", "cov_Sp", "cov_prev", "cov_PrA", "cov_overall")
LKJ_pilot_cells <- matrix("", nrow = nrow(LKJ_pilot_table), ncol = 10)
for (LKJ_pilot_col in 1:5) {
        LKJ_pilot_x <- round(LKJ_pilot_table[[LKJ_pilot_RMSE_cols[LKJ_pilot_col]]], 2)
        LKJ_pilot_best <- ave(LKJ_pilot_x, LKJ_pilot_table$label, FUN = min) == LKJ_pilot_x
        LKJ_pilot_text <- formatC(LKJ_pilot_x, format = "f", digits = 2)
        LKJ_pilot_cells[, LKJ_pilot_col] <- ifelse(LKJ_pilot_best, paste0("\\textbf{", LKJ_pilot_text, "}"), LKJ_pilot_text)
        LKJ_pilot_digits <- if (LKJ_pilot_cov_cols[LKJ_pilot_col] == "cov_PrA") 0 else 1
        LKJ_pilot_x <- round(LKJ_pilot_table[[LKJ_pilot_cov_cols[LKJ_pilot_col]]], LKJ_pilot_digits)
        LKJ_pilot_best <- ave(abs(LKJ_pilot_x - 95), LKJ_pilot_table$label, FUN = min) == abs(LKJ_pilot_x - 95)
        LKJ_pilot_text <- formatC(LKJ_pilot_x, format = "f", digits = LKJ_pilot_digits)
        LKJ_pilot_cells[, 5 + LKJ_pilot_col] <- ifelse(LKJ_pilot_best, paste0("\\textbf{", LKJ_pilot_text, "}"), LKJ_pilot_text)
}
LKJ_pilot_latex <- character(0)
for (LKJ_pilot_index in seq_len(nrow(LKJ_pilot_table))) {
        if ((LKJ_pilot_index > 1) && (LKJ_pilot_table$label[LKJ_pilot_index] != LKJ_pilot_table$label[LKJ_pilot_index - 1])) {
                LKJ_pilot_latex <- c(LKJ_pilot_latex, "\\hline", "%%%%")
        }
        LKJ_pilot_latex <- c(LKJ_pilot_latex,
                             paste0(LKJ_pilot_table$label[LKJ_pilot_index], " & (", LKJ_pilot_table$eta[LKJ_pilot_index], ") & ",
                                    paste(LKJ_pilot_cells[LKJ_pilot_index, 1:5], collapse = " & "), " &"),
                             paste0("  ", paste(LKJ_pilot_cells[LKJ_pilot_index, 6:10], collapse = " & "), " \\\\"),
                             "%%%%")
}
## (marginal prior of each correlation under LKJ(eta) with K = 4 tests: 2 Beta(eta - 1 + K / 2, eta - 1 + K / 2) - 1)
LKJ_pilot_K <- 4
LKJ_pilot_upper_4 <- formatC(2 * stats::qbeta(0.975, 4 - 1 + LKJ_pilot_K / 2, 4 - 1 + LKJ_pilot_K / 2) - 1, format = "f", digits = 2)
LKJ_pilot_upper_6 <- formatC(2 * stats::qbeta(0.975, 6 - 1 + LKJ_pilot_K / 2, 6 - 1 + LKJ_pilot_K / 2) - 1, format = "f", digits = 2)
LKJ_pilot_kept <- if (min(LKJ_pilot_table$n_kept) == max(LKJ_pilot_table$n_kept)) paste0("$", min(LKJ_pilot_table$n_kept), "$") else
                    paste0("$", min(LKJ_pilot_table$n_kept), "$ to $", max(LKJ_pilot_table$n_kept), "$")
LKJ_pilot_note <- c(paste0("DGM 2, $N = 7500$, $10\\%$ verified, $\\text{Beta}(2, 3)$ weights (", LKJ_pilot_kept, " kept fits each);"),
                    "RMSE (percentage points) and $95\\%$ coverage. Best per set of true values in bold.",
                    paste0("With four tests, LKJ$(\\eta)$ gives each correlation the marginal prior ",
                           "$2\\,\\text{Beta}(\\eta + 1, \\eta + 1) - 1$:"),
                    paste0("$95\\%$ interval $(-", LKJ_pilot_upper_4, ", ", LKJ_pilot_upper_4, ")$ for LKJ$(4)$ and $(-",
                           LKJ_pilot_upper_6, ", ", LKJ_pilot_upper_6, ")$ for LKJ$(6)$."))
LKJ_pilot_out_file <- file.path(LKJ_pilot_out_dir, "table_of_the_LKJ_pilots_of_the_sim_in_LaTeX.txt")
writeLines(c("%% Rows of table_LKJ_pilots_of_the_sim, written by R_table_the_LKJ_pilot_simulations_of_the_correlation_priors.R",
             LKJ_pilot_latex, "%% Note", LKJ_pilot_note), LKJ_pilot_out_file)
print(LKJ_pilot_table, digits = 3, row.names = FALSE)
cat("Written:", LKJ_pilot_out_file, "\n")
