source("Initial.R")

run_nested <- function(bd, dd, model, force = FALSE) {
  
  out_dir <- file.path("Results", "Models", bd)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f_pred <- file.path(out_dir, paste0(model, "_predictions_", dd, ".csv"))
  if (file.exists(f_pred) && !force) {
    message("  exits ", f_pred); return(invisible(NULL))
  }
  
  dat <- load_data(bd, dd) |> left_join(get_folds(bd), by = "id_patient")
  stopifnot(!anyNA(dat$fold))
  
  predictors <- setdiff(names(dat), c(response_var, id_vars, "fold"))
  y_all <- as.numeric(as.character(dat$group))
  
  preds <- list(); info <- list(); sel_vars <- list()
  
  for (i in sort(unique(dat$fold))) {
    
    set.seed(SEED + i)
    tr <- dat$fold != i
    te <- !tr
    
    Xtr <- as.matrix(dat[tr, predictors])
    Xte <- as.matrix(dat[te, predictors])
    ytr <- y_all[tr]
    pid <- dat$id_patient[tr]
    fid <- match(dat$fold[tr], sort(unique(dat$fold[tr])))
    
    ls  <- lasso_select(Xtr, ytr, fid, tag = paste("Fold", i))
    sel <- ls$selected
    Xs   <- Xtr[, sel, drop = FALSE]
    Xtes <- Xte[, sel, drop = FALSE]

    tm <- tune_model(model, Xs, ytr, pid, fid, seed = SEED + 100 * i)
    

    sc   <- scale_by(Xs, Xtes)
    prob <- fit_predict(model, sc$fit, ytr, sc$apply, tm$par, SEED + i)
    
    preds[[i]] <- tibble(fold = i,
                         id_patient = dat$id_patient[te],
                         rep = dat$rep[te],
                         group = y_all[te],
                         prob = prob,
                         thr_youden = tm$thr)
    
    info[[i]] <- bind_cols(tibble(fold = i, n_selected = length(sel),
                                  thr_youden = tm$thr),
                           tm$par)
    sel_vars[[i]] <- tibble(fold = i, variable = sel)
  }
  
  write_csv(bind_rows(preds), f_pred)
  write_csv(bind_rows(info),     file.path(out_dir, paste0(model, "_tuning_", dd, ".csv")))
  write_csv(bind_rows(sel_vars), file.path(out_dir, paste0(model, "_selected_variables_", dd, ".csv")))
  
  invisible(NULL)
}


if (sys.nframe() == 0) {
  for (bd in bds) for (dd in dd_sets) for (m in models) {
    message(sprintf("%s | %s | %s", bd, dd, m))
    run_nested(bd, dd, m)
  }
}
