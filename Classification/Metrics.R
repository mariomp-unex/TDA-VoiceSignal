source("Initial.R")

N_BOOT <- 2000

# ------------------------------------------------------------
# Tabla por paciente según estrategia
# ------------------------------------------------------------
patient_table <- function(pred, strategy) {
  
  if (strategy %in% c("soft_05", "soft_youden")) {
    d <- pred |>
      group_by(id_patient) |>
      summarise(group = first(group), prob = mean(prob),
                thr = first(thr_youden), .groups = "drop")
    d$pred <- if (strategy == "soft_05") as.numeric(d$prob >= 0.5)
              else as.numeric(d$prob > d$thr)
  }
  
  if (strategy == "majority") {
    d <- pred |>
      group_by(id_patient) |>
      summarise(group = first(group), n = n(), votes = sum(prob >= 0.5),
                .groups = "drop")
    stopifnot(all(d$n == 3))            
    d <- d |> mutate(prob = votes / n, pred = as.numeric(votes >= 2))
  }
  
  if (strategy == "single") {
    d <- pred |> filter(rep == 1) |>
      transmute(id_patient, group, prob, pred = as.numeric(prob >= 0.5))
    stopifnot(!anyDuplicated(d$id_patient))
  }
  
  d
}

# ------------------------------------------------------------
# Metrics
# ------------------------------------------------------------
compute_metrics <- function(d) {
  tp <- sum(d$pred == 1 & d$group == 1); fp <- sum(d$pred == 1 & d$group == 0)
  tn <- sum(d$pred == 0 & d$group == 0); fn <- sum(d$pred == 0 & d$group == 1)
  c(Accuracy    = (tp + tn) / (tp + tn + fp + fn),
    Sensitivity = tp / (tp + fn),
    Specificity = tn / (tn + fp),
    Precision   = if (tp + fp > 0) tp / (tp + fp) else NA_real_,
    AUC         = auc_rank(d$group, d$prob))
}

evaluate_patient_level <- function(d, n_boot = N_BOOT, seed = SEED) {
  set.seed(seed)
  
  ctrl <- which(d$group == 0); pd <- which(d$group == 1)
  est  <- compute_metrics(d)
  
  boot <- t(replicate(n_boot, {
    idx <- c(sample(ctrl, replace = TRUE), sample(pd, replace = TRUE))
    compute_metrics(d[idx, ])
  }))
  ci <- t(apply(boot, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  
  tibble(Metric = names(est), Value = unname(est),
         CI_low = ci[, 1], CI_high = ci[, 2])
}

fmt <- function(m, name) {
  r <- m[m$Metric == name, ]
  sprintf("%.2f%% (%.2f%%-%.2f%%)", 100 * r$Value, 100 * r$CI_low, 100 * r$CI_high)
}

make_row <- function(m, di, model) {
  tibble(set = di, Model = model,
         AUC = fmt(m, "AUC"), Accuracy = fmt(m, "Accuracy"),
         Precision = fmt(m, "Precision"), Recall = fmt(m, "Sensitivity"),
         Specificity = fmt(m, "Specificity"))
}

# ------------------------------------------------------------
# EJECUCIÓN
# ------------------------------------------------------------
if (sys.nframe() == 0) {
  
  strategies <- c("soft_05", "soft_youden", "majority", "single")
  
  for (bd in bds) {
    
    dir.create(file.path("Results", "Metris", bd), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path("Results", "Predicts",  bd), recursive = TRUE, showWarnings = FALSE)
    
    for (st in strategies) {
      all_results <- tibble()
      
      for (di in dd_sets) for (m in models) {
        pred <- read_csv(file.path("Results", "Models", bd,
                                   paste0(m, "_predictions_", di, ".csv")),
                         show_col_types = FALSE)
        d <- patient_table(pred, st)
        res <- evaluate_patient_level(d)
        
        write_csv(res, file.path("Results", "Metrics", bd,
                                 paste0(m, "_metrics_", di, "_", st, ".csv")))
        
        if (st == "soft_05") {
          write_csv(d, file.path("Results", "Predicts", bd,
                                 paste0(m, "_patient_", di, "_soft.csv")))
        }
        all_results <- bind_rows(all_results, make_row(res, di, m))
      }
      
      write.table(all_results,
                  file.path("Results", "Metrics", paste0(bd, "_results_", st, ".txt")),
                  sep = "\t", row.names = FALSE, quote = FALSE)
    }
  }
}
