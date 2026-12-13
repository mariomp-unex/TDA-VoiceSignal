source("Initial.R")
source("Metrics.R") 

SCALE_MODE <- "train"

directions <- list(
  c(train = "PCG", test = "UEX"),
  c(train = "UEX", test = "PCG")
)

shift_diagnostic <- function(train_data, test_data, vars) {
  map_dfr(vars, function(v) {
    tr <- train_data[[v]]; te <- test_data[[v]]
    tibble(variable = v,
           smd = (mean(te, na.rm = TRUE) - mean(tr, na.rm = TRUE)) / sd(tr, na.rm = TRUE),
           pct_out_range = 100 * mean(te < min(tr, na.rm = TRUE) |
                                        te > max(tr, na.rm = TRUE), na.rm = TRUE))
  }) |> arrange(desc(abs(smd)))
}

run_external <- function(train_bd, test_bd, dd, model, force = FALSE) {
  
  out_dir <- file.path("Results", "External", paste0(train_bd, "_to_", test_bd))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f_pred <- file.path(out_dir, paste0(model, "_predictions_", dd, ".csv"))
  if (file.exists(f_pred) && !force) {
    message("  exits ", f_pred); return(invisible(NULL))
  }
  
  train <- load_data(train_bd, dd) |> left_join(get_folds(train_bd), by = "id_patient")
  test  <- load_data(test_bd,  dd)
  stopifnot(!anyNA(train$fold))
  
  predictors <- setdiff(intersect(names(train), names(test)),
                        c(response_var, id_vars, "fold"))
  
  set.seed(SEED)
  Xtr <- as.matrix(train[, predictors])
  Xte <- as.matrix(test[,  predictors])
  ytr <- as.numeric(as.character(train$group))
  pid <- train$id_patient
  fid <- match(train$fold, sort(unique(train$fold)))     
  
  ls   <- lasso_select(Xtr, ytr, fid, tag = paste(train_bd, "->", test_bd))
  sel  <- ls$selected
  Xs   <- Xtr[, sel, drop = FALSE]
  Xtes <- Xte[, sel, drop = FALSE]
  
  tm <- tune_model(model, Xs, ytr, pid, fid, seed = SEED)
  
  sc <- if (SCALE_MODE == "train") scale_by(Xs, Xtes)
        else list(fit = scale_by(Xs, Xs)$fit, apply = scale_by(Xtes, Xtes)$fit)
  prob <- fit_predict(model, sc$fit, ytr, sc$apply, tm$par, SEED)
  
  write_csv(tibble(id_patient = test$id_patient,
                   rep = test$rep,
                   group = as.numeric(as.character(test$group)),
                   prob = prob,
                   thr_youden = tm$thr),
            f_pred)
  
  write_csv(bind_cols(tibble(n_common = length(predictors), n_selected = length(sel),
                             lambda_min = ls$lambda_min, lasso_fallback = ls$fallback,
                             thr_youden = tm$thr, scale_mode = SCALE_MODE),
                      tm$par),
            file.path(out_dir, paste0(model, "_tuning_", dd, ".csv")))
  write_csv(tibble(variable = sel),
            file.path(out_dir, paste0(model, "_selected_variables_", dd, ".csv")))
  write_csv(shift_diagnostic(train, test, sel),
            file.path(out_dir, paste0(model, "_shift_", dd, ".csv")))
  
  invisible(NULL)
}


if (sys.nframe() == 0) {
  
  strategies <- c("soft_05", "soft_youden", "majority", "single")
  all_results <- setNames(vector("list", length(strategies)), strategies)
  
  for (dirn in directions) {
    
    tr_bd <- dirn[["train"]]; te_bd <- dirn[["test"]]
    
    for (dd in dd_sets) for (m in models) {
      
      message(sprintf("%s -> %s | %s | %s", tr_bd, te_bd, dd, m))
      
      ok <- tryCatch({ run_external(tr_bd, te_bd, dd, m); TRUE },
                     error = function(e) { message("  ERROR: ", conditionMessage(e)); FALSE })
      if (!ok) next
      
      pred <- read_csv(file.path("Results", "External", paste0(tr_bd, "_to_", te_bd),
                                 paste0(m, "_predictions_", dd, ".csv")),
                       show_col_types = FALSE)
      
      for (st in strategies) {
        d   <- patient_table(pred, st)
        res <- evaluate_patient_level(d)
        
        write_csv(res, file.path("Results", "External", paste0(tr_bd, "_to_", te_bd),
                                 paste0(m, "_metrics_", dd, "_", st, ".csv")))
        
        all_results[[st]] <- bind_rows(
          all_results[[st]],
          bind_cols(tibble(train = tr_bd, test = te_bd), make_row(res, dd, m)))
      }
    }
  }
  
  for (st in strategies) {
    write.table(all_results[[st]],
                file.path("Results", "External", paste0("results_external_", st, ".txt")),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
}
