source("Initial.R")

ref_set <- "Ac"

read_patient <- function(bd, m, di) {
  read_csv(file.path("Results", "Predicts", bd, paste0(m, "_patient_", di, "_soft.csv")),
           show_col_types = FALSE)
}

join_pair <- function(a, b) {
  a |> select(id_patient, group, prob_1 = prob, pred_1 = pred) |>
    inner_join(b |> select(id_patient, prob_2 = prob, pred_2 = pred), by = "id_patient") |>
    arrange(id_patient)
}

compare_delong <- function(dat) {
  r1 <- roc(dat$group, dat$prob_1, levels = c(0, 1), direction = "<", quiet = TRUE)
  r2 <- roc(dat$group, dat$prob_2, levels = c(0, 1), direction = "<", quiet = TRUE)
  t  <- roc.test(r1, r2, method = "delong", paired = TRUE)
  tibble(n_patients = nrow(dat),
         auc_ref = as.numeric(auc(r1)), auc_cmp = as.numeric(auc(r2)),
         delta_auc = auc_cmp - auc_ref, p_value = t$p.value)
}

compare_mcnemar <- function(dat) {
  c1 <- factor(dat$pred_1 == dat$group, levels = c(FALSE, TRUE))
  c2 <- factor(dat$pred_2 == dat$group, levels = c(FALSE, TRUE))
  tab <- table(ref_correct = c1, cmp_correct = c2)
  b <- tab["FALSE", "TRUE"]; c_ <- tab["TRUE", "FALSE"] 
  p <- if (b + c_ == 0) NA_real_ else mcnemar.test(tab, correct = TRUE)$p.value
  tibble(n_patients = nrow(dat), only_cmp_correct = b, only_ref_correct = c_,
         p_value = p)
}

if (sys.nframe() == 0) {
  
  dir.create(file.path("Results", "Metrics"), recursive = TRUE, showWarnings = FALSE)
  
  for (bd in bds) {
    
    delong <- tibble(); mcn <- tibble()
    
    for (m in models) {
      a <- read_patient(bd, m, ref_set)
      for (di in setdiff(dd_sets, ref_set)) {
        dat <- join_pair(a, read_patient(bd, m, di))
        delong <- bind_rows(delong, bind_cols(tibble(Model = m, ref = ref_set, set = di),
                                              compare_delong(dat)))
        mcn    <- bind_rows(mcn,    bind_cols(tibble(Model = m, ref = ref_set, set = di),
                                              compare_mcnemar(dat)))
      }
    }
    
    delong <- delong |> mutate(p_holm = p.adjust(p_value, method = "holm"))
    mcn    <- mcn    |> mutate(p_holm = p.adjust(p_value, method = "holm"))
    
    write_csv(delong, file.path("Results", "Metrics", paste0(bd, "_DeLong_vs_Ac.csv")))
    write_csv(mcn,    file.path("Results", "Metrics", paste0(bd, "_McNemar_vs_Ac.csv")))
    
    print(delong); print(mcn)
  }
}


#############################
#
#         ICC
#
#############################
icc_vars <- NULL

icc_oneway <- function(M, conf = 0.95) {
  n <- nrow(M); k <- ncol(M)
  grand <- mean(M)
  msb <- k * sum((rowMeans(M) - grand)^2) / (n - 1)
  msw <- sum((M - rowMeans(M))^2) / (n * (k - 1))
  
  icc1  <- (msb - msw) / (msb + (k - 1) * msw)
  icck  <- (msb - msw) / msb
  
  F  <- msb / msw
  a  <- 1 - conf
  FL <- F / qf(1 - a / 2, n - 1, n * (k - 1))
  FU <- F * qf(1 - a / 2, n * (k - 1), n - 1)
  
  tibble(n_patients = n, k = k,
         ICC_1_1 = icc1,
         ICC_1_1_low  = (FL - 1) / (FL + k - 1),
         ICC_1_1_high = (FU - 1) / (FU + k - 1),
         ICC_1_k = icck,
         ICC_1_k_low  = 1 - 1 / FL,
         ICC_1_k_high = 1 - 1 / FU)
}

icc_table <- function(bd, vars = icc_vars) {
  
  dat <- load_data(bd, "AcClSp")
  if (is.null(vars)) {
    vars <- setdiff(
      names(dat),
      c("id_patient", "id_record", "group", "patient", "rep")
    )
  }
  
  map_dfr(vars, function(v) {
    w <- dat |>
      select(id_patient, rep, value = all_of(v)) |>
      pivot_wider(names_from = rep, values_from = value, names_prefix = "r")
    M <- as.matrix(w |> select(-id_patient))
    M <- M[complete.cases(M), , drop = FALSE]
    bind_cols(tibble(Dataset = bd, variable = v), icc_oneway(M))
  })
}

if (sys.nframe() == 0) {
  dir.create(file.path("Results", "ICC"), recursive = TRUE, showWarnings = FALSE)
  for (bd in bds) {
    res <- icc_table(bd)
    write_csv(res, file.path("Results", "ICC", paste0(bd, "_ICC.csv")))
    print(res, n = 20)
  }
}
