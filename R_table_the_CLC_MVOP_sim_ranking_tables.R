## DGM-pair ranking tables for the CLC-MVOP simulation study (Paper 1),
## matching the Best/Worse statistical-equivalence ranking layout of Cerullo (2025, arXiv:2509.18489)
## while ordering rows N = 500 then 7500 (columns), V = 10% then 50%, and weak then clinical.
##
## Reads:
##   RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds
##   (override via inputs[["CLC_SIM_RDS_PATH"]])
## Optional cross-check:
##   value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv
##   (override via inputs[["CLC_SIM_STAR_CSV_PATH"]])
## Writes:
##   table_of_the_sim_rankings_for_the_paper_in_LaTeX.txt
##   (output directory override via inputs[["CLC_SIM_RANKING_OUT_DIR"]])
##
## Run:
##   Rscript R_table_the_CLC_MVOP_sim_ranking_tables.R

## ---- Script inputs (named R list) ---------------------------------------------------------------------------
if (!exists("inputs")) {
        inputs <- list( CLC_SIM_SCRIPT_DIR = NULL,
                        CLC_SIM_RDS_PATH = NULL,
                        CLC_SIM_STAR_CSV_PATH = NULL,
                        CLC_SIM_RANKING_OUT_DIR = NULL)
}

script_dir_use <- (if (!is.null(inputs[["CLC_SIM_SCRIPT_DIR"]])) inputs[["CLC_SIM_SCRIPT_DIR"]] else (getwd()))

rds_candidates <- c(
  (if (!is.null(inputs[["CLC_SIM_RDS_PATH"]])) inputs[["CLC_SIM_RDS_PATH"]] else ("")),
  file.path(script_dir_use, "sim_study_CLC_MVOP_LKJ3_3_final",
            "RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds"),
  file.path(dirname(script_dir_use), "Autism_BPD_paper", "sim_study_CLC_MVOP_LKJ3_3_final",
            "RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds")
)
rds_candidates <- rds_candidates[nzchar(rds_candidates)]
rds_path <- rds_candidates[file.exists(rds_candidates)][1L]
if (is.na(rds_path) || !file.exists(rds_path)) {
  stop(paste0("Could not locate RMSE_and_bias_of_every_cell_and_model_for_the_paper_tables.rds. ",
              "Set inputs[[\"CLC_SIM_RDS_PATH\"]]."))
}

csv_candidates <- c(
  (if (!is.null(inputs[["CLC_SIM_STAR_CSV_PATH"]])) inputs[["CLC_SIM_STAR_CSV_PATH"]] else ("")),
  file.path(script_dir_use, "sim_study_CLC_MVOP_LKJ3_3_final",
            "value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv"),
  file.path(dirname(script_dir_use), "Autism_BPD_paper", "sim_study_CLC_MVOP_LKJ3_3_final",
            "value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv")
)
csv_candidates <- csv_candidates[nzchar(csv_candidates)]
star_csv_path <- csv_candidates[file.exists(csv_candidates)][1L]
## Every copy of the star CSV that exists must be the same file: a stale copy (one cell from fewer
## replicates) once gave wrong rows to the gap table.
copies_of_the_star_CSV_that_exist <- unique(csv_candidates[file.exists(csv_candidates)])
if (length(unique(tools::md5sum(copies_of_the_star_CSV_that_exist))) > 1L) {
  stop(paste0("The copies of the star CSV differ; make them the same file first: ",
              paste(copies_of_the_star_CSV_that_exist, collapse = ", ")))
}

out_dir <- (if (!is.null(inputs[["CLC_SIM_RANKING_OUT_DIR"]])) inputs[["CLC_SIM_RANKING_OUT_DIR"]] else
              (script_dir_use))
if (!dir.exists(out_dir)) stop(paste0("Output directory does not exist: ", out_dir))
out_tex_path <- file.path(out_dir, "table_of_the_sim_rankings_for_the_paper_in_LaTeX.txt")

d <- readRDS(rds_path)
if (!is.data.frame(d)) stop("Expected a data.frame in RDS.")

required_cols <- c("DGM", "N", "V", "prior", "model", "overall", "MCSE_overall", "overall_abs_bias")
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols) > 0L) stop(paste0("Missing RDS columns: ", paste(missing_cols, collapse = ", ")))

main_models <- c(
  "CLC_sepCorr_poolCut",
  "CLC_poolCorr_poolCut",
  "CLC_poolCorr_sepCut",
  "CLC_sepCorr_sepCut",
  "2LCcorr",
  "2LCCI"
)

d_main <- d[d$model %in% main_models, , drop = FALSE]
if (nrow(d_main) != 288L) {
  stop(sprintf("Expected 288 main factorial cells, found %d.", nrow(d_main)))
}

## Anchor assertion against published table_simulation_RMSE_overall and table_simulation_bias_overall
## (DGM 1, N = 500, V = 10%, weak prior).
chk <- d_main[d_main$DGM == "DGM_1" & d_main$N == 500 & d_main$V == "V10" & d_main$prior == "weak", ,
              drop = FALSE]
chk <- chk[match(main_models, chk$model), , drop = FALSE]
exp_rmse <- c(3.95, 3.94, 3.87, 3.93, 5.00, 4.99)
exp_bias <- c(2.75, 2.76, 2.75, 2.74, 4.20, 4.15)
if (!identical(round(chk$overall, 2), exp_rmse)) {
  stop(sprintf("Anchor RMSE mismatch on DGM_1/500/V10/weak: got %s",
               paste(sprintf("%.2f", chk$overall), collapse = ", ")))
}
if (!identical(round(chk$overall_abs_bias, 2), exp_bias)) {
  stop(sprintf("Anchor bias mismatch on DGM_1/500/V10/weak: got %s",
               paste(sprintf("%.2f", chk$overall_abs_bias), collapse = ", ")))
}

## Optional 288-cell cross-check against value_MCSE_star_and_crosses_of_every_cell_for_the_paper_tables.csv
fn_is_best_group <- function(sub_df) {
  sub_df <- sub_df[order(sub_df$overall, sub_df$overall_abs_bias, sub_df$model), , drop = FALSE]
  best_val <- sub_df$overall[1L]
  best_mcse <- sub_df$MCSE_overall[1L]
  sub_df$in_best <- (sub_df$overall - best_val) <= 1.96 * sqrt(sub_df$MCSE_overall^2 + best_mcse^2)
  sub_df
}

if (!is.na(star_csv_path) && file.exists(star_csv_path)) {
  sc <- utils::read.csv(star_csv_path, stringsAsFactors = FALSE)
  sc_ov <- sc[sc$measure == "overall", , drop = FALSE]
  if (nrow(sc_ov) != 288L) stop(sprintf("Expected 288 overall rows in star CSV, found %d.", nrow(sc_ov)))
  n_mism <- 0L
  for (g in sort(unique(d_main$DGM))) {
    for (nn in c(500L, 7500L)) {
      for (vv in c("V10", "V50")) {
        for (pr in c("weak", "clin")) {
          sub_c <- d_main[d_main$DGM == g & d_main$N == nn & d_main$V == vv & d_main$prior == pr, , drop = FALSE]
          s <- fn_is_best_group(sub_c)
          for (k in seq_len(nrow(s))) {
            rc <- sc_ov[sc_ov$DGM == g & sc_ov$N == nn & sc_ov$V == vv & sc_ov$prior == pr &
                        sc_ov$model == s$model[k], , drop = FALSE]
            if (nrow(rc) != 1L) {
              stop(sprintf("Missing star CSV row for %s %d %s %s %s", g, nn, vv, pr, s$model[k]))
            }
            st_b <- isTRUE(rc$star[1L] == TRUE || rc$star[1L] == "*" || rc$star[1L] == "TRUE")
            if (s$in_best[k] != st_b) {
              n_mism <- n_mism + 1L
              message(sprintf("Star mismatch: %s %d %s %s %s (computed=%s, csv=%s)",
                              g, nn, vv, pr, s$model[k], s$in_best[k], st_b))
            }
          }
        }
      }
    }
  }
  if (n_mism > 0L) stop(sprintf("Found %d star mismatches against CSV.", n_mism))
  message("Verified 288/288 star equivalence flags against CSV (unrounded values).")
}

## Short labels with zero lone "CLC" and zero lone "2LC"
short_model_label <- c(
  CLC_sepCorr_poolCut  = "sepCorr/poolCut",
  CLC_poolCorr_poolCut = "poolCorr/poolCut",
  CLC_poolCorr_sepCut  = "poolCorr/sepCut",
  CLC_sepCorr_sepCut   = "sepCorr/sepCut",
  `2LCcorr`            = "2LC-MVOP corr",
  `2LCCI`              = "2LC-MVOP CI"
)

fn_wrap_pairs_tex <- function(entries, sep_pair = ", ", suffix_end = ".") {
  n <- length(entries)
  if (n == 0L) return("")
  lines <- character(0)
  idx <- 1L
  while (idx <= n) {
    take <- min(2L, n - idx + 1L)
    chunk <- entries[idx:(idx + take - 1L)]
    line <- paste(chunk, collapse = sep_pair)
    if (idx + take - 1L < n) {
      line <- paste0(line, ",")
    } else {
      line <- paste0(line, suffix_end)
    }
    lines <- c(lines, line)
    idx <- idx + take
  }
  lines
}


fn_make_cell_multiline <- function(sub_df) {
  s <- fn_is_best_group(sub_df)
  mk_entry <- function(row_i) {
    sprintf("%s [%.2f, %.2f]", short_model_label[[s$model[row_i]]],
            s$overall[row_i], s$overall_abs_bias[row_i])
  }
  best_idx <- which(s$in_best)
  worse_idx <- which(!s$in_best)
  fmt_rng <- function(vals) {
    lo_s <- sprintf("%.2f", min(vals))
    hi_s <- sprintf("%.2f", max(vals))
    if (lo_s == hi_s) lo_s else paste0(lo_s, "--", hi_s)
  }
  best_rng <- fmt_rng(s$overall[best_idx])
  lines <- c(
    sprintf("\\textbf{Best (%s):}", best_rng),
    fn_wrap_pairs_tex(vapply(best_idx, mk_entry, character(1L)))
  )
  if (length(worse_idx) > 0L) {
    worse_rng <- fmt_rng(s$overall[worse_idx])
    lines <- c(
      lines,
      sprintf("\\\\[2pt] \\textbf{Worse (%s):}", worse_rng),
      fn_wrap_pairs_tex(vapply(worse_idx, mk_entry, character(1L)))
    )
  }
  txt_out <- paste(lines, collapse = " \\\\ ")
  txt_out <- gsub(" \\\\ \\\\[2pt]", " \\\\[2pt]", txt_out, fixed = TRUE)
  paste0("\\makecell[tl]{", txt_out, "}")
}

fn_wrap_text <- function(txt, width = 108L, indent = "    ") {
  words <- strsplit(gsub("\\s+", " ", trimws(txt)), " ", fixed = TRUE)[[1L]]
  lines <- character(0)
  cur <- ""
  for (w in words) {
    cand <- if (!nzchar(cur)) w else paste(cur, w)
    if (nchar(cand) <= width || !nzchar(cur)) {
      cur <- cand
    } else {
      lines <- c(lines, paste0(indent, cur))
      cur <- w
    }
  }
  if (nzchar(cur)) lines <- c(lines, paste0(indent, cur))
  lines
}

table_specs <- list(
  list(
    dgms = c("DGM_1", "DGM_2"),
    dgm_nums = c("1", "2"),
    dgm_titles = c(
      DGM_1 = "DGM 1: CLC-MVOP, pooled correlations, pooled cutpoints",
      DGM_2 = "DGM 2: CLC-MVOP, separate correlations, pooled cutpoints"
    ),
    label = "table_sim_ranking_DGMs_1_2",
    caption = paste0("Simulation study: model rankings by overall RMSE for DGMs 1 and 2 ",
                     "(CLC-MVOP, pooled cutpoints)."),
    dgm_note = paste(
      "DGM 1 generates data from CLC-MVOP with pooled correlations and pooled cutpoints;",
      "DGM 2 uses separate correlations and pooled cutpoints."
    )
  ),
  list(
    dgms = c("DGM_3", "DGM_4"),
    dgm_nums = c("3", "4"),
    dgm_titles = c(
      DGM_3 = "DGM 3: CLC-MVOP, pooled correlations, separate cutpoints",
      DGM_4 = "DGM 4: CLC-MVOP, separate correlations, separate cutpoints"
    ),
    label = "table_sim_ranking_DGMs_3_4",
    caption = paste0("Simulation study: model rankings by overall RMSE for DGMs 3 and 4 ",
                     "(CLC-MVOP, separate cutpoints)."),
    dgm_note = paste(
      "DGM 3 generates data from CLC-MVOP with pooled correlations and separate cutpoints;",
      "DGM 4 uses separate correlations and separate cutpoints."
    )
  ),
  list(
    dgms = c("DGM_5", "DGM_6"),
    dgm_nums = c("5", "6"),
    dgm_titles = c(
      DGM_5 = "DGM 5: 2LC-MVOP, correlated tests (independent conditions)",
      DGM_6 = "DGM 6: 2LC-MVOP, conditionally independent tests (independent conditions)"
    ),
    label = "table_sim_ranking_DGMs_5_6",
    caption = paste0("Simulation study: model rankings by overall RMSE for DGMs 5 and 6 ",
                     "(2LC-MVOP, independent conditions)."),
    dgm_note = paste(
      "DGM 5 generates data from two separate correlated 2LC-MVOP models (one per condition,",
      "independent given group);",
      "DGM 6 sets all within-class correlations to zero."
    )
  )
)

common_note_tail <- paste(
  "Entries show overall mean RMSE and overall mean absolute bias in brackets as [RMSE, $|$bias$|$],",
  "in percentage points (pp), averaged equally over middle-band Se, Sp, and the five prevalences.",
  "Within each scenario, Best lists the lowest-RMSE model together with every model within",
  "$1.96\\sqrt{\\text{MCSE}_{1}^{2}+\\text{MCSE}_{2}^{2}}$ of it (using unrounded values);",
  "Worse lists the remaining models. Models are ranked from lowest to highest overall RMSE.",
  "Short labels denote the four CLC-MVOP specifications (poolCorr/poolCut, sepCorr/poolCut,",
  "poolCorr/sepCut, sepCorr/sepCut, where poolCorr/sepCorr indicate pooled or class-specific correlations",
  "and poolCut/sepCut indicate pooled or class-specific cutpoints) and the two separate two-class models",
  "(2LC-MVOP corr and 2LC-MVOP CI).",
  "$N$ = sample size; $V$ = verification fraction (share of individuals receiving a reference test);",
  "weak = weakly informative priors (Se and Sp prior standard deviations multiplied by $1.5$);",
  "clinical = clinically informed APMS 2007 priors;",
  "MCSE = Monte Carlo standard error; Se = sensitivity; Sp = specificity."
)

all_tex <- character(0)
for (idx_spec in seq_along(table_specs)) {
  spec <- table_specs[[idx_spec]]
  t_lines <- c(
    "%%%%",
    "%%%%",
    "%%%%",
    "%%%%",
    "\\begin{table}[H]",
    "%%%%",
    "\\centering",
    "%%%%",
    "\\caption{\\footnotesize{",
    fn_wrap_text(spec$caption, width = 104L, indent = "    "),
    "}}",
    sprintf("\\label{%s}", spec$label),
    "%%%%",
    "\\renewcommand{\\arraystretch}{1.15}",
    "\\resizebox{\\textwidth}{!}{%",
    "%%%%",
    "\\begin{tabular}{ll|l|l}",
    "%%%%",
    "\\hline",
    "\\hline",
    "$V$ & Prior & $N = 500$ & $N = 7500$ \\\\",
    "%%%%",
    "\\hline",
    "\\hline"
  )
  for (g in spec$dgms) {
    t_lines <- c(
      t_lines,
      sprintf("\\multicolumn{4}{l}{\\textit{%s}} \\\\", spec$dgm_titles[[g]]),
      "\\hline",
      "%%%%"
    )
    row_i <- 0L
    for (vv in c("V10", "V50")) {
      v_lab <- paste0(sub("^V", "", vv), "\\%")
      for (pr in c("weak", "clin")) {
        row_i <- row_i + 1L
        pr_lab <- if (pr == "clin") "clinical" else "weak"
        sub500 <- d_main[d_main$DGM == g & d_main$N == 500L & d_main$V == vv & d_main$prior == pr, , drop = FALSE]
        c500 <- fn_make_cell_multiline(sub500)
        sub7500 <- d_main[d_main$DGM == g & d_main$N == 7500L & d_main$V == vv & d_main$prior == pr, ,
                          drop = FALSE]
        c7500 <- fn_make_cell_multiline(sub7500)
        t_lines <- c(t_lines, sprintf("%s & %s & %s & %s \\\\", v_lab, pr_lab, c500, c7500))
        if (row_i < 4L) t_lines <- c(t_lines, "%%%%", "\\hline", "%%%%")
      }
    }
    t_lines <- c(t_lines, "%%%%", "\\hline")
  }
  # Replace trailing single \hline with double \hline closing the tabular cleanly
  t_lines <- c(
    t_lines,
    "\\hline",
    "%%%%",
    "\\end{tabular}}",
    "%%%%",
    "\\par\\vspace{2pt}",
    "%%%%",
    "{\\raggedright\\scriptfootnotesize",
    fn_wrap_text(paste(spec$dgm_note, common_note_tail), width = 108L, indent = "    "),
    "\\par}",
    "%%%%",
    "\\end{table}",
    "%%%%",
    "%%%%",
    "%%%%",
    "%%%%"
  )
  if (idx_spec > 1L) all_tex <- c(all_tex, "", "")
  all_tex <- c(all_tex, t_lines)
}

writeLines(all_tex, con = out_tex_path, useBytes = TRUE)
message(sprintf("Wrote %d lines (%d tables) to %s", length(all_tex), length(table_specs), out_tex_path))
##
## ---- the rows of the paper's table of the gap of each model to the best model
##      (this script reads the same CSV)
##
## Panel A: the gap of the 2 2LC models to the best model of each scenario (the overall RMSE, the RMSE
##      of the prevalences and their mean absolute bias, in percentage points), averaged over the 8
##      scenarios of each DGM (N x V x prior set), from the table file the paper's RMSE and bias tables
##      are made from; then the largest gap of each measure
paper_table_values <- read.csv(star_csv_path)
paper_table_values$scenario <- paste(paper_table_values$measure, paper_table_values$DGM,
                                     paper_table_values$N, paper_table_values$V, paper_table_values$prior)
paper_table_values$gap <- paper_table_values$value -
  ave(paper_table_values$value, paper_table_values$scenario, FUN = min)
gap_rows <- c()
for (dgm in sort(unique(paper_table_values$DGM))) {
  cells <- c()
  for (measure in c("overall", "prev", "prev_abs_bias")) {
    for (model in c("2LCcorr", "2LCCI")) {
      g <- paper_table_values[(paper_table_values$DGM == dgm) & (paper_table_values$measure == measure) &
                                (paper_table_values$model == model), ]
      if (nrow(g) != 8) stop(paste0(dgm, " ", measure, " ", model, " has not got exactly 8 scenarios"))
      cells <- c(cells, sprintf("$%.2f$", mean(g$gap)))
    }
  }
  gap_rows <- c(gap_rows, paste0("DGM ", sub("DGM_", "", dgm), " & ", paste(cells, collapse = " & "), " \\\\"))
}
largest <- c()
for (measure in c("overall", "prev", "prev_abs_bias")) {
  for (model in c("2LCcorr", "2LCCI")) {
    g <- paper_table_values[(paper_table_values$measure == measure) & (paper_table_values$model == model), ]
    largest <- c(largest, sprintf("$%.2f$", max(g$gap)))
  }
}
gap_rows <- c(gap_rows, "%%%%", "\\hline", "%%%%",
              paste0("Largest, any scenario & ", paste(largest, collapse = " & "), " \\\\"))
##
## Panel B: the same gap, worked out the same way (averaged over the 8 scenarios of each DGM), for the
##      4 CLC-MVOP models in DGMs 5 and 6 (the two DGMs with independent conditions), so that the gap
##      quoted for them in the abstract and the conclusions is printed in a table; columns: each
##      measure, then DGM 5 and DGM 6
CLC_models_in_the_column_order_of_the_paper_tables <- c("CLC_sepCorr_poolCut", "CLC_poolCorr_poolCut",
                                                        "CLC_poolCorr_sepCut", "CLC_sepCorr_sepCut")
CLC_gap_rows <- c()
for (model in CLC_models_in_the_column_order_of_the_paper_tables) {
  cells <- c()
  for (measure in c("overall", "prev", "prev_abs_bias")) {
    for (dgm in c("DGM_5", "DGM_6")) {
      g <- paper_table_values[(paper_table_values$DGM == dgm) & (paper_table_values$measure == measure) &
                                (paper_table_values$model == model), ]
      if (nrow(g) != 8) stop(paste0(dgm, " ", measure, " ", model, " has not got exactly 8 scenarios"))
      cells <- c(cells, sprintf("$%.2f$", mean(g$gap)))
    }
  }
  CLC_gap_rows <- c(CLC_gap_rows, paste0(sub("^CLC_(.*)_(.*)$", "\\1/\\2", model), " & ",
                                         paste(cells, collapse = " & "), " \\\\"))
}
largest <- c()
for (measure in c("overall", "prev", "prev_abs_bias")) {
  for (dgm in c("DGM_5", "DGM_6")) {
    g <- paper_table_values[(paper_table_values$DGM == dgm) & (paper_table_values$measure == measure) &
                              (paper_table_values$model %in%
                                 CLC_models_in_the_column_order_of_the_paper_tables), ]
    largest <- c(largest, sprintf("$%.2f$", max(g$gap)))
  }
}
CLC_gap_rows <- c(CLC_gap_rows, "%%%%", "\\hline", "%%%%",
                  paste0("Largest, any scenario & ", paste(largest, collapse = " & "), " \\\\"))
gap_tex_path <- file.path(out_dir, "table_of_the_gap_to_the_best_model_for_the_paper_in_LaTeX.txt")
writeLines(c("%%%% Panel A: the 2 2LC-MVOP models, every DGM", gap_rows, "%%%%",
             "%%%% Panel B: the 4 CLC-MVOP models, DGMs 5 and 6", CLC_gap_rows),
           con = gap_tex_path, useBytes = TRUE)
message(sprintf("Wrote the rows of both panels of the gap table to %s", gap_tex_path))
##
## ---- the rows of the paper's 8 tables of the sim's RMSE and mean absolute bias (overall, Se, Sp and the
##      prevalences), from the same CSV (every cell's value, MCSE, star and crosses, written by
##      sim_study_CLC_MVOP_locked_baseline/write_the_live_head_to_head_of_the_locked_baseline_sim.R:384-418):
##      each cell is the value, its marks (the star and the crosses of that writer) and the MCSE in brackets;
##      rows N = 500 then 7500, V = 10% then 50%, weak then clinical; columns in the order of main_models
DGM_titles_of_the_paper_tables <- c(DGM_1 = "DGM 1: CLC-MVOP, correlations pooled, cutpoints pooled",
                                    DGM_2 = "DGM 2: CLC-MVOP, correlations separate, cutpoints pooled",
                                    DGM_3 = "DGM 3: CLC-MVOP, correlations pooled, cutpoints separate",
                                    DGM_4 = "DGM 4: CLC-MVOP, correlations separate, cutpoints separate",
                                    DGM_5 = "DGM 5: 2LC-MVOP, correlated tests",
                                    DGM_6 = "DGM 6: 2LC-MVOP, conditionally independent tests")
measures_of_the_paper_tables <- c(overall = "overall mean RMSE",
                                  overall_abs_bias = "overall mean absolute bias",
                                  Se = "mean RMSE of sensitivities",
                                  Sp = "mean RMSE of specificities",
                                  prev = "mean RMSE of prevalences",
                                  Se_abs_bias = "mean absolute bias of sensitivities",
                                  Sp_abs_bias = "mean absolute bias of specificities",
                                  prev_abs_bias = "mean absolute bias of prevalences")
RMSE_and_bias_tex <- c()
for (measure in names(measures_of_the_paper_tables)) {
  if (length(RMSE_and_bias_tex) > 0) RMSE_and_bias_tex <- c(RMSE_and_bias_tex, "", "")
  RMSE_and_bias_tex <- c(RMSE_and_bias_tex,
                         paste0("%%%% Simulation study: ", measures_of_the_paper_tables[[measure]]))
  for (dgm in names(DGM_titles_of_the_paper_tables)) {
    RMSE_and_bias_tex <- c(RMSE_and_bias_tex, "%%%%", "\\hline", "%%%%",
                           paste0("\\multicolumn{9}{l}{", DGM_titles_of_the_paper_tables[[dgm]], "} \\\\"))
    for (nn in c(500, 7500)) {
      for (vv in c("V10", "V50")) {
        for (pr in c("weak", "clin")) {
          cells <- c()
          for (model in main_models) {
            r <- paper_table_values[(paper_table_values$measure == measure) & (paper_table_values$DGM == dgm) &
                                      (paper_table_values$N == nn) & (paper_table_values$V == vv) &
                                      (paper_table_values$prior == pr) & (paper_table_values$model == model), ]
            if (nrow(r) != 1) stop(paste(measure, dgm, nn, vv, pr, model, "has not got exactly 1 row"))
            marks <- paste0(if (r$star) "*" else "", paste(rep("\\dagger", r$crosses), collapse = ""))
            cells <- c(cells, paste0(sprintf("%.2f", r$value),
                                     if (marks != "") paste0("$^{", marks, "}$") else "",
                                     " (", sprintf("%.2f", r$MCSE), ")"))
          }
          RMSE_and_bias_tex <- c(RMSE_and_bias_tex,
                                 paste0(nn, " & ", sub("^V", "", vv), "\\% & ",
                                        if (pr == "clin") "clinical" else "weak", " & ",
                                        paste(cells, collapse = " & "), " \\\\"))
        }
      }
    }
  }
}
RMSE_and_bias_tex_path <- file.path(out_dir, "table_of_the_RMSE_and_bias_of_the_sim_for_the_paper_in_LaTeX.txt")
writeLines(RMSE_and_bias_tex, con = RMSE_and_bias_tex_path, useBytes = TRUE)
message(sprintf("Wrote the rows of the 8 RMSE and bias tables to %s", RMSE_and_bias_tex_path))
##
## ---- the rows of the paper's 2 tables of DGM 1 against the models that take the reference tests as binary:
##      CLC-MVOP-BinRef (BRdep, imperfect references) and the 2 perfect-reference models (GSdep, GSCI). Each table is
##      on the estimands its first binary-reference model shares with the other models (its middle-band Se and Sp and
##      the 5 prevalences). Each model's values are from its metrics file (the file of the RDS above); the MCSE of each
##      mean RMSE is the jackknife over its kept fits (each seed once, pooled as in
##      sim_study_CLC_MVOP_locked_baseline/write_the_live_head_to_head_of_the_locked_baseline_sim.R, whose
##      fn_jackknife_MCSE_of_a_set and fn_in_the_middle_band are used here), and the MCSE of the mean absolute bias is
##      the mean of its estimands' MCSEs, as in the CSV above. The kept fits are not on GitHub, so the values go to a
##      CSV first (only where the kept fits are) and the rows are made from that CSV
sim_folder_of_the_kept_fits <- file.path(dirname(script_dir_use), "Autism_BPD_paper", "sim_study_CLC_MVOP_LKJ3_3_final")
file_of_the_live_writer <- file.path(dirname(script_dir_use), "Autism_BPD_paper", "sim_study_CLC_MVOP_locked_baseline",
                                     "write_the_live_head_to_head_of_the_locked_baseline_sim.R")
comparison_csv_path <- file.path(script_dir_use, "sim_study_CLC_MVOP_LKJ3_3_final",
                                 "value_and_MCSE_of_the_DGM_1_comparisons_with_binary_references_for_the_paper_tables.csv")
models_of_each_comparison <- list(BRdep = c(main_models[1:4], "BRdep", "2LCcorr", "2LCCI"),
                                  GSdep = c(main_models[1:4], "BRdep", "2LCcorr", "2LCCI", "GSdep", "GSCI"))
if (file.exists(file_of_the_live_writer)) {
  source(file.path(script_dir_use, "R_locked_APMS_middle_bands.R"))
  bands <- fn_get_locked_APMS_middle_bands()$by_index
  for (e in parse(file = file_of_the_live_writer)) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        (as.character(e[[2]]) %in% c("prev_names", "fn_in_the_middle_band", "fn_jackknife_MCSE_of_a_set"))) eval(e)
  }
  comparison_rows <- list()
  for (special in names(models_of_each_comparison)) {
    for (nn in c(500, 7500)) {
      for (vv in c("V10", "V50")) {
        for (pr in c("weak", "clin")) {
          sub_d <- d[(d$DGM == "DGM_1") & (d$N == nn) & (d$V == vv) & (d$prior == pr), ]
          m_s <- read.csv(file.path(sim_folder_of_the_kept_fits, basename(sub_d$file[sub_d$model == special])),
                          stringsAsFactors = FALSE)
          shared <- m_s$estimand[fn_in_the_middle_band(m_s$estimand) | (m_s$estimand %in% prev_names)]
          for (model in models_of_each_comparison[[special]]) {
            m <- read.csv(file.path(sim_folder_of_the_kept_fits, basename(sub_d$file[sub_d$model == model])),
                          stringsAsFactors = FALSE)
            if (!all(shared %in% m$estimand)) stop(paste(special, nn, vv, pr, model, "has not got every shared estimand"))
            m <- m[match(shared, m$estimand), ]
            ## (the kept fits of the cell, each seed once: its main fit before its pilot fit, then the most iterations,
            ##  then the newest file, as the live writer pools them)
            files_of_the_cell <- list.files(sim_folder_of_the_kept_fits,
                                            pattern = paste0("^seed_[0-9]+_(pilot_)?DGM_1_N", nn, "_", vv, "_", model, "_",
                                                             pr, "_it[0-9]+_.*_results_list[.]RDS$"), full.names = TRUE)
            is_pilot_file <- grepl("^seed_[0-9]+_pilot_", basename(files_of_the_cell))
            iterations_of_the_file <- as.integer(sub("^.*_it([0-9]+)_AD.*$", "\\1", basename(files_of_the_cell)))
            files_of_the_cell <- files_of_the_cell[order(is_pilot_file, -iterations_of_the_file,
                                                         -as.numeric(file.mtime(files_of_the_cell)))]
            seeds_included <- integer(0)
            est <- NULL
            for (f in files_of_the_cell) {
              seed_of_the_file <- as.integer(sub("^seed_([0-9]+)_.*$", "\\1", basename(f)))
              if (seed_of_the_file %in% seeds_included) next
              x <- readRDS(f)
              if (is.null(x$gate) || is.null(x$estimates)) next
              if (x$gate$kept[nrow(x$gate)]) {
                est <- rbind(est, x$estimates)
                seeds_included <- c(seeds_included, seed_of_the_file)
              }
            }
            if (length(seeds_included) != max(m$n)) stop(paste(special, nn, vv, pr, model,
                                                               "has not got the kept fits of its metrics file"))
            Se_m <- grepl("^Se_overall_ord", m$estimand)
            Sp_m <- grepl("^Sp_overall_ord", m$estimand)
            prev_m <- m$estimand %in% prev_names
            Se_est <- grepl("^Se_overall_ord", est$estimand) & (est$estimand %in% shared)
            Sp_est <- grepl("^Sp_overall_ord", est$estimand) & (est$estimand %in% shared)
            prev_est <- est$estimand %in% prev_names
            SCID_II_at_5 <- grepl("^Se_overall_ord\\[[0-9]+,2,5\\]$", m$estimand)
            comparison_rows[[length(comparison_rows) + 1]] <- data.frame(comparison = special,
                                                                         N = nn,
                                                                         V = vv,
                                                                         prior = pr,
                                                                         model = model,
                                                                         n = max(m$n),
                                                                         RMSE_overall = mean(c(mean(m$RMSE[Se_m]), mean(m$RMSE[Sp_m]), mean(m$RMSE[prev_m]))),
                                                                         MCSE_RMSE_overall = fn_jackknife_MCSE_of_a_set(est, list(Se_est, Sp_est, prev_est)),
                                                                         RMSE_Se = mean(m$RMSE[Se_m]),
                                                                         MCSE_RMSE_Se = fn_jackknife_MCSE_of_a_set(est, Se_est),
                                                                         RMSE_prev = mean(m$RMSE[prev_m]),
                                                                         MCSE_RMSE_prev = fn_jackknife_MCSE_of_a_set(est, prev_est),
                                                                         abs_bias_overall = mean(c(mean(abs(m$bias[Se_m])), mean(abs(m$bias[Sp_m])), mean(abs(m$bias[prev_m])))),
                                                                         MCSE_abs_bias_overall = mean(c(mean(m$MCSE_bias[Se_m]), mean(m$MCSE_bias[Sp_m]), mean(m$MCSE_bias[prev_m]))),
                                                                         coverage_overall = mean(c(mean(m$coverage[Se_m]), mean(m$coverage[Sp_m]), mean(m$coverage[prev_m]))),
                                                                         width_overall = mean(m$width),
                                                                         RMSE_Se_of_the_SCID_II_at_5 = if (any(SCID_II_at_5)) m$RMSE[SCID_II_at_5] else NA,
                                                                         stringsAsFactors = FALSE)
          }
        }
      }
    }
  }
  write.csv(do.call(rbind, comparison_rows), comparison_csv_path, row.names = FALSE)
}
comparison_values <- read.csv(comparison_csv_path, stringsAsFactors = FALSE)
panels_of_each_comparison <- list(BRdep = c(RMSE_overall = "Panel A: Mean RMSE (overall, mean of the three matched sets)",
                                            RMSE_Se = "Panel B: Mean RMSE of the sensitivities (19 shared cut-offs)",
                                            RMSE_prev = "Panel C: Mean RMSE of the prevalences (five estimands)",
                                            abs_bias_overall = "Panel D: Mean absolute bias (overall, mean of the three matched sets)",
                                            coverage_overall = "Panel E: Mean 95\\% credible-interval coverage (\\%, overall across the three matched sets)",
                                            width_overall = "Panel F: Mean width of the 95\\% credible intervals (overall)",
                                            RMSE_Se_of_the_SCID_II_at_5 = "Panel G: RMSE of the sensitivity of the SCID-II at $\\geq 5$"),
                                  GSdep = c(RMSE_overall = "Panel A: Mean RMSE (overall, mean of the three matched sets)",
                                            RMSE_Se = "Panel B: Mean RMSE of the index-test sensitivities (17 cut-offs)",
                                            RMSE_prev = "Panel C: Mean RMSE of the prevalences (five estimands)"))
comparison_tex <- c()
for (special in names(panels_of_each_comparison)) {
  if (length(comparison_tex) > 0) comparison_tex <- c(comparison_tex, "", "")
  comparison_tex <- c(comparison_tex, paste0("%%%% DGM 1 against the binary-reference models, columns: ",
                                             paste(models_of_each_comparison[[special]], collapse = ", ")))
  for (panel in names(panels_of_each_comparison[[special]])) {
    comparison_tex <- c(comparison_tex, "%%%%", "\\hline", "%%%%",
                        paste0("\\multicolumn{", 3 + length(models_of_each_comparison[[special]]), "}{l}{",
                               panels_of_each_comparison[[special]][[panel]], "} \\\\"))
    for (nn in c(500, 7500)) {
      for (vv in c("V10", "V50")) {
        for (pr in c("weak", "clin")) {
          r <- comparison_values[(comparison_values$comparison == special) & (comparison_values$N == nn) &
                                   (comparison_values$V == vv) & (comparison_values$prior == pr), ]
          r <- r[match(models_of_each_comparison[[special]], r$model), ]
          values <- r[[panel]]
          if (paste0("MCSE_", panel) %in% names(r)) {
            ## (the star and the crosses of the live writer: the best, and every model within noise of it by the
            ##  summed squared MCSEs; the crosses by the gap to the best)
            mcses <- r[[paste0("MCSE_", panel)]]
            i_best <- which.min(values)
            gap <- values - values[i_best]
            within <- (gap < 1.96 * sqrt(mcses^2 + mcses[i_best]^2)) | (seq_along(values) == i_best)
            marks <- paste0(ifelse(within, "*", ""), ifelse(gap <= 0.5, "\\dagger\\dagger", ifelse(gap <= 1, "\\dagger", "")))
            cells <- paste0(sprintf("%.2f", values), ifelse(marks != "", paste0("$^{", marks, "}$"), ""),
                            " (", sprintf("%.2f", mcses), ")")
          } else {
            cells <- sprintf(if (panel == "coverage_overall") "%.1f" else "%.2f", values)
          }
          comparison_tex <- c(comparison_tex, paste0(nn, " & ", sub("^V", "", vv), "\\% & ",
                                                     if (pr == "clin") "clinical" else "weak", " & ",
                                                     paste(cells, collapse = " & "), " \\\\"))
        }
      }
    }
  }
}
comparison_tex_path <- file.path(out_dir, "table_of_the_DGM_1_comparisons_with_binary_references_for_the_paper_in_LaTeX.txt")
writeLines(comparison_tex, con = comparison_tex_path, useBytes = TRUE)
message(sprintf("Wrote the rows of the 2 tables of DGM 1 against the binary-reference models to %s", comparison_tex_path))
