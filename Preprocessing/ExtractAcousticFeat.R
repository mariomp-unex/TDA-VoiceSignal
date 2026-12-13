library(tuneR)
library(seewave)
library(tidyverse)
library(reticulate)

if (!virtualenv_exists("r-audio")) {
  virtualenv_create("r-audio", python = NULL)
  virtualenv_install("r-audio", packages = "praat-parselmouth")
}
use_virtualenv("r-audio", required = TRUE)
parselmouth <- import("parselmouth")

bd <- "UEX"

MAX_SEC <- 1            
WIN_POS <- "first"      

if (bd == "UEX") {
  ppathP <- "Datos/UEX/Parkinson"; pfileP <- "^APAR\\d{4}-\\d{4}T1R\\d{1}.wav";  pgroupP <- "APAR"
  ppathS <- "Datos/UEX/Sanos";     pfileS <- "^APARC\\d{4}-\\d{4}T1R\\d{1}.wav"; pgroupS <- "APARC"
} else {
  ppathP <- "Datos/PCG/A/patologicas"; pfileP <- "^AVPEPUDEA\\d{4}a\\d{1}.wav";  pgroupP <- "AVPEPUDEA"
  ppathS <- "Datos/PCG/A/control";     pfileS <- "^AVPEPUDEAC\\d{4}a\\d{1}.wav"; pgroupS <- "AVPEPUDEAC"
}

process_function <- function(path, max_sec = MAX_SEC, win_pos = WIN_POS){
  
  wav <- readWave(path) |> mono(which = "left") |> normalize(unit = "16")
  sr  <- wav@samp.rate
  x   <- wav@left
  
  if (is.finite(max_sec)) {
    n <- floor(max_sec * sr)
    if (length(x) > n) {
      st <- if (win_pos == "first") 1 else floor((length(x) - n) / 2) + 1
      x  <- x[st:(st + n - 1)]
    }
  }
  signal <- x
  short  <- is.finite(max_sec) && length(signal) < floor(max_sec * sr)
  
  # ---- MFCC ----
  mfcc_mat <- signal |> Wave(samp.rate = sr, bit = 16) |>
    melfcc(numcep = 13, wintime = 0.025, hoptime = 0.01, nbands = 40,
           preemph = 0.97, lifterexp = 0.6, dcttype = "t2", fbtype = "mel")
  mfcc <- colMeans(mfcc_mat) |> t() |>
    as_tibble(.name_repair = ~paste0("MFCC_", 0:12))
  
  # ---- Spectrals ----
  spec <- meanspec(signal, f = sr, wl = 2048, ovlp = 75, plot = FALSE)  # freq in kHz
  sp   <- specprop(spec, f = sr, flim = c(0,8))
  
  f_hz <- spec[, 1] * 1000
  P    <- spec[, 2]^2
  dB   <- 10 * log10(P + 1e-12)
  band_E <- function(lo, hi) sum(P[f_hz >= lo & f_hz < hi])
  idx  <- f_hz <= 5000
  
  props <- tibble(
    SpCentroid = sp$cent * 1000,   # Hz
    SpSD       = sp$sd * 1000,     # Hz
    SpSkewness = sp$skewness,
    SpFlatness = sp$sfm,
    SpEntropy  = sp$sh,
    SpTilt     = unname(coef(lm(dB[idx] ~ f_hz[idx]))[2]),            # dB/Hz
    AlphaRatio = 10 * log10(band_E(1000, 5000) / band_E(50, 1000))    # dB
  )
  
  # ---- Praat (parselmouth) ----
  pc  <- function(obj, ...) parselmouth$praat$call(obj, ...)
  num <- function(expr) tryCatch(as.numeric(expr), error = function(e) NA_real_)
  
  snd <- parselmouth$Sound(np_array(signal / 32768, dtype = "float64"),
                           sampling_frequency = sr)
  pitch_floor <- 75; pitch_ceiling <- 500
  max_period  <- 1 / pitch_floor
  
  pitch <- tryCatch(snd$to_pitch(pitch_floor = pitch_floor, pitch_ceiling = pitch_ceiling),
                    error = function(e) NULL)
  
  f0 <- if (is.null(pitch)) {
    tibble(F0_mean = NA_real_, F0_sd_st = NA_real_, F0_voiced_frac = NA_real_)
  } else {
    tibble(
      F0_mean  = num(pc(pitch, "Get mean", 0, 0, "Hertz")),
      F0_sd_st = num(pc(pitch, "Get standard deviation", 0, 0, "semitones")),
      F0_voiced_frac = num(pc(pitch, "Count voiced frames")) /
        num(pc(pitch, "Get number of frames"))
    )
  }
  
  pert <- tryCatch({
    pp  <- pc(list(snd, pitch), "To PointProcess (cc)")
    jit <- function(cmd) num(pc(pp, cmd, 0, 0, 0.0001, max_period, 1.3))
    shi <- function(cmd) num(pc(list(snd, pp), cmd, 0, 0, 0.0001, max_period, 1.3, 1.6))
    tibble(
      Jitter_local  = jit("Get jitter (local)"),
      Jitter_ppq5   = jit("Get jitter (ppq5)"),
      Shimmer_local = shi("Get shimmer (local)"),
      Shimmer_apq11 = shi("Get shimmer (apq11)")
    )
  }, error = function(e){
    warning("Perturbación falló en ", basename(path), ": ", conditionMessage(e))
    tibble(Jitter_local = NA_real_, Jitter_ppq5 = NA_real_,
           Shimmer_local = NA_real_, Shimmer_apq11 = NA_real_)
  })
  
  hnr <- tryCatch({
    h <- pc(snd, "To Harmonicity (cc)", 0.01, pitch_floor, 0.1, 1.0)
    tibble(HNR_mean = num(pc(h, "Get mean", 0, 0)))
  }, error = function(e){
    warning("HNR falló en ", basename(path), ": ", conditionMessage(e))
    tibble(HNR_mean = NA_real_)
  })
  
  cpps <- tryCatch({
    cgram <- pc(snd, "To PowerCepstrogram", 60, 0.002, 5000, 50)
    tibble(CPPS = num(pc(cgram, "Get CPPS", FALSE, 0.02, 0.0005, 60, 330, 0.05,
                         "parabolic", 0.001, 0, "Straight", "Robust")))
  }, error = function(e){
    warning("CPPS falló en ", basename(path), ": ", conditionMessage(e))
    tibble(CPPS = NA_real_)
  })
  
  # ---- Shannon Entropy ----
  Sh <- function(x, nbins = 100){
    h <- hist(x, breaks = nbins, plot = FALSE)
    p <- h$counts / sum(h$counts); p <- p[p > 0]
    -sum(p * log2(p))
  }
  
  list(
    file = basename(path),
    features = cbind(mfcc, props, f0, pert, hnr, cpps, Shannon = Sh(signal),
                     dur_used = length(signal) / sr, short = short)
  )
}

parse_names <- function(df, basedata, patternGroup){
  if (basedata == "UEX") {
    df |> extract(file, into = c("group", "year", "patient", "t1", "rep", "type"),
                  regex = paste0("^(", patternGroup, ")(\\d{4})-(\\d{4})(T1R)(\\d{1})(.*)$"),
                  remove = FALSE) |>
      select(-c(t1, type))
  } else {
    df |> extract(file, into = c("group", "patient", "a", "rep", "type"),
                  regex = paste0("^(", patternGroup, ")(\\d{4})(a)(\\d{1})(.*)$"),
                  remove = FALSE) |>
      select(-c(a, type))
  }
}

process_files <- function(path, patternFile, patternGroup, basedata){
  
  paths <- list.files(path = path, pattern = patternFile, full.names = TRUE)
  out   <- paths |> set_names(basename) |> map(safely(process_function))
  
  ok  <- out |> keep(~ is.null(.x$error)) |> map("result")
  bad <- out |> keep(~ !is.null(.x$error))
  failed <- tibble(file = names(bad), error = map_chr(bad, ~ conditionMessage(.x$error)))
  message(patternGroup, ": ", length(ok), " OK, ", nrow(failed), " fallidos de ", length(paths))
  
  features <- imap_dfr(ok, \(r, nom) mutate(r$features, file = nom, .before = 1)) |>
    parse_names(basedata, patternGroup)
  
  list(features = features, failed = failed)
}

datosP <- process_files(ppathP, pfileP, pgroupP, bd)
datosS <- process_files(ppathS, pfileS, pgroupS, bd)

datosFeat <- bind_rows(datosP$features, datosS$features)
failed    <- bind_rows(datosP$failed, datosS$failed)

print(count(failed, error))
datosFeat |> summarise(across(where(is.numeric), ~ sum(is.na(.x)))) |>
  pivot_longer(everything(), names_to = "caracteristica", values_to = "n_NA") |>
  filter(n_NA > 0) |> print(n = Inf)

write_csv(datosFeat, paste0("Datos/dat", bd, "_Feat.csv"))
write_csv(failed,    paste0("Datos/dat", bd, "_Feat_failed.csv"))
