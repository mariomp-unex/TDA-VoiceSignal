suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(ranger)
  library(e1071)
  library(pROC)
})

SEED         <- 2026
response_var <- "group"
id_vars      <- c("id_patient", "id_record", "patient", "rep")

dd_sets <- c("Ac", "Cl", "Sp", "AcCl", "AcSp", "ClSp", "AcClSp")
models  <- c("LR", "RF", "SVM")
bds     <- c("UEX", "PCG")

RF_TREES <- c(100,250, 500, 1000)
SVM_COST <- c(0.1, 1, 10, 100)

drop_constant <- function(df) {
  df |> select(where(~ !is.numeric(.x) || sd(.x, na.rm = TRUE) != 0))
}

load_data <- function(bd, dd) {
  
  Ac <- read_csv(paste0("Datos/dat", bd, "_Feat.csv"), show_col_types = FALSE)
  
  if (bd == "UEX") {
    Ac <- Ac |> select(-c(file, year, dur_used, short))
  } else {
    Ac <- Ac |> select(-c(file, dur_used, short))
  }
  
  Ac <- Ac |>
    mutate(id_patient = paste0(group, patient),
           id_record  = paste0(group, patient, "a", rep),
           .before = 1) |>
    drop_constant()
  
  Cl <- read_csv(paste0("Datos/", bd, "_FeatTDA_Cloud.csv"),
                 show_col_types = FALSE) |>
    select(-c(diam, time)) |>
    mutate(id_record = paste0(group, patient, "a", rep), .before = 2) |>
    drop_constant()
  
  Sp <- read_csv(paste0("Datos/", bd, "_FeatTDA_Spec.csv"),
                 show_col_types = FALSE) |>
    select(-c(time, min, max)) |>
    mutate(id_record = paste0(group, patient, "a", rep), .before = 2) |>
    drop_constant()
  
  keys <- c("id_patient", "id_record", "group", "patient", "rep")
  
  Cl <- Cl |> mutate(id_patient = paste0(group, patient), .before = 1)
  Sp <- Sp |> mutate(id_patient = paste0(group, patient), .before = 1)
  
  ClSp <- Cl |> left_join(Sp, by = keys, suffix = c("_Cl", "_Sp"))
  
  dat <- switch(dd,
                "Ac"     = Ac,
                "Cl"     = Cl,
                "Sp"     = Sp,
                "AcCl"   = Ac |> left_join(Cl, by = keys),
                "AcSp"   = Ac |> left_join(Sp, by = keys),
                "ClSp"   = ClSp,
                "AcClSp" = Ac |> left_join(ClSp, by = keys))
  
  levs <- if (bd == "UEX") c("APARC", "APAR") else c("AVPEPUDEAC", "AVPEPUDEA")
  
  dat <- dat |>
    mutate(group = factor(group, levels = levs, labels = c(0, 1)))
  
  names(dat) <- make.names(names(dat), unique = TRUE)
  
  dat
}

get_folds <- function(bd) {
  files <- sort(list.files("Datos/folds",
                           pattern = paste0("^", bd, "-test_fold\\d{2}.txt"),
                           full.names = TRUE))
  stopifnot(length(files) > 0)
  folds <- map_dfr(seq_along(files), function(i) {
    tibble(id_patient = read.table(files[i], header = TRUE)$id_patient,
           fold = i)
  })
  stopifnot(!anyDuplicated(folds$id_patient))
  folds
}

scale_by <- function(x_fit, x_apply) {
  m <- colMeans(x_fit)
  s <- apply(x_fit, 2, sd)
  s[is.na(s) | s == 0] <- 1
  list(fit   = sweep(sweep(x_fit,   2, m, "-"), 2, s, "/"),
       apply = sweep(sweep(x_apply, 2, m, "-"), 2, s, "/"))
}

auc_rank <- function(y, score) {
  y <- as.numeric(as.character(y))
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

to_patient <- function(id_patient, group, prob) {
  tibble(id_patient = id_patient, group = group, prob = prob) |>
    group_by(id_patient) |>
    summarise(group = first(group), prob = mean(prob), .groups = "drop")
}

auc_patient <- function(id_patient, group, prob) {
  p <- to_patient(id_patient, group, prob)
  auc_rank(p$group, p$prob)
}

youden_threshold <- function(id_patient, group, prob) {
  p <- to_patient(id_patient, group, prob)
  r <- roc(p$group, p$prob, levels = c(0, 1), direction = "<", quiet = TRUE)
  cc <- as.data.frame(coords(r, x = "best", best.method = "youden",
                             transpose = FALSE))
  cc$threshold[which.max(cc$sensitivity)]
}

# ============================================================
# MODELS
# ============================================================

make_grid <- function(model, p) {
  if (model == "LR") return(tibble(none = 1))
  if (model == "RF") {
    mtry <- c(floor(sqrt(p) / 2), floor(sqrt(p)), 2 * floor(sqrt(p)), floor(p / 2))
    mtry <- unique(pmin(pmax(mtry, 1), p))
    return(expand_grid(trees = RF_TREES, mtry = mtry))
  }
  if (model == "SVM") {
    return(expand_grid(cost = SVM_COST,
                       gamma = unique(c(1 / p, 0.001, 0.01, 0.1))))
  }
}

fit_predict <- function(model, x_tr, y_tr, x_te, par, seed) {
  
  dtr <- data.frame(y = factor(y_tr, levels = c(0, 1)), as.data.frame(x_tr))
  dte <- as.data.frame(x_te)
  
  if (model == "LR") {
    m <- suppressWarnings(glm(y ~ ., data = dtr, family = binomial()))
    return(as.numeric(suppressWarnings(predict(m, newdata = dte, type = "response"))))
  }
  
  if (model == "RF") {
    m <- ranger(y ~ ., data = dtr, probability = TRUE,
                num.trees = par$trees, mtry = par$mtry, seed = seed)
    return(as.numeric(predict(m, data = dte)$predictions[, "1"]))
  }
  
  if (model == "SVM") {
    set.seed(seed)
    m <- svm(y ~ ., data = dtr, kernel = "radial", scale = FALSE,
             cost = par$cost, gamma = par$gamma, probability = TRUE)
    pr <- predict(m, newdata = dte, probability = TRUE)
    return(as.numeric(attr(pr, "probabilities")[, "1"]))
  }
}

lasso_select <- function(Xtr, ytr, fid, tag = "") {
  cvfit <- cv.glmnet(Xtr, factor(ytr, levels = c(0, 1)),
                     family = "binomial", alpha = 1,
                     foldid = fid, standardize = TRUE)
  
  cf  <- as.matrix(coef(cvfit, s = "lambda.min"))
  sel <- setdiff(rownames(cf)[cf[, 1] != 0], "(Intercept)")
  fallback <- FALSE
  
  if (length(sel) == 0) {   
    warning(tag, ": lambda >= 1")
    k   <- which(cvfit$nzero >= 1)[1]
    cf  <- as.matrix(coef(cvfit$glmnet.fit, s = cvfit$lambda[k]))
    sel <- setdiff(rownames(cf)[cf[, 1] != 0], "(Intercept)")
    fallback <- TRUE
  }
  list(selected = sel, lambda_min = cvfit$lambda.min, fallback = fallback)
}

tune_model <- function(model, Xs, ytr, pid, fid, seed) {
  
  grid <- make_grid(model, ncol(Xs))
  oof  <- vector("list", nrow(grid))
  
  for (g in seq_len(nrow(grid))) {
    o <- rep(NA_real_, nrow(Xs))
    for (k in sort(unique(fid))) {
      itr <- fid != k; iva <- !itr
      sc <- scale_by(Xs[itr, , drop = FALSE], Xs[iva, , drop = FALSE])
      o[iva] <- fit_predict(model, sc$fit, ytr[itr], sc$apply, grid[g, ], seed + g)
    }
    oof[[g]] <- o
  }
  
  grid$auc_inner <- map_dbl(oof, ~ auc_patient(pid, ytr, .x))
  best <- which.max(grid$auc_inner)
  
  list(par  = grid[best, ],
       grid = grid,
       thr  = youden_threshold(pid, ytr, oof[[best]]))
}
