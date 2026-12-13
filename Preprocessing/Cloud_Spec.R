library(tuneR)
library(seewave)
library(tseriesChaos) 
library(tidyverse)

bd <- "PCG"

MAX_SEC <- 1            
MIN_SEC <- 0            
WIN_POS <- "first"      
WL     <- 2048   
HOP_MS <- 10     
STRIDE_TK <- 4; STRIDE_HP <- 9 
D <- 7; TAU <- 16; STRIDE <- STRIDE_TK*STRIDE_HP   


if (bd == "UEX") {
  ppathP <- "Datos/UEX/Parkinson"; pfileP <- "^APAR\\d{4}-\\d{4}T1R\\d{1}.wav";  pgroupP <- "APAR"
  ppathS <- "Datos/UEX/Sanos";     pfileS <- "^APARC\\d{4}-\\d{4}T1R\\d{1}.wav"; pgroupS <- "APARC"
} else {
  ppathP <- "Datos/PCG/A/patologicas"; pfileP <- "^AVPEPUDEA\\d{4}a\\d{1}.wav";  pgroupP <- "AVPEPUDEA"
  ppathS <- "Datos/PCG/A/control";     pfileS <- "^AVPEPUDEAC\\d{4}a\\d{1}.wav"; pgroupS <- "AVPEPUDEAC"
}


process_function <- function(path, d = D, tau = TAU, stride = STRIDE,
                             max_sec = MAX_SEC, min_sec = MIN_SEC, win_pos = WIN_POS){
  
  wav <- readWave(path) |> mono(which = "left") |> normalize(unit = "16")
  sr  <- wav@samp.rate
  x   <- as.numeric(wav@left)
  
  dur <- length(x) / sr
  if (dur < min_sec) stop(sprintf("duration %.2f s < min_sec (%.2f s)", dur, min_sec))
  
  n_max <- round(max_sec * sr)
  if (is.finite(n_max) && length(x) > n_max) {
    st <- if (win_pos == "first") 1 else floor((length(x) - n_max) / 2) + 1
    x  <- x[st:(st + n_max - 1)]
  }
  
  # Takens
  cloud <- embedd(x, m = d, d = tau)
  cloud_stride <- cloud[seq(1, nrow(cloud), by = stride), , drop = FALSE] |>
    as_tibble(.name_repair = ~ paste0("d", 1:d))
  
  # Spectrogram
  spec <- spectro(x, f = sr, wl = 2048, ovlp = 75, wn = "hanning",
                  flim = c(0, 8), plot = FALSE, dB = "max0")
  amp  <- spec$amp
  amp[is.infinite(amp)] <- min(amp[is.finite(amp)])
  
  list(
    file = basename(path), sr = sr, n_samples = length(x),
    cloud = cloud_stride,
    spec = list(amp = amp, time = spec$time, freq = spec$freq * 1000)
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
  out <- paths |> set_names(basename) |> map(safely(process_function))
  
  ok  <- out |> keep(~ is.null(.x$error)) |> map("result")
  bad <- out |> keep(~ !is.null(.x$error))
  failed <- tibble(file = names(bad), error = map_chr(bad, ~ conditionMessage(.x$error)))
  
  message(patternGroup, ": ", length(ok), " OK, ", nrow(failed), " errors ", length(paths))
  
  cloud <- imap_dfr(ok, \(r, nom) mutate(r$cloud, file = nom,
                                         dur_used = r$n_samples / r$sr,
                                         short = is.finite(MAX_SEC) && r$n_samples < round(MAX_SEC * r$sr),
                                         .before = 1)) |>
    parse_names(basedata, patternGroup)
  
  spec_to_tbl <- function(s, nom){
    m <- t(s$amp)                                  # time x freq
    colnames(m) <- paste0("f_", round(s$freq, 2))
    as_tibble(m) |>
      mutate(across(everything(), \(v) round(v, 3))) |>   
      mutate(file = nom, time = s$time, .before = 1)
  }
  
  spec <- imap_dfr(map(ok, "spec"), \(s, nom) spec_to_tbl(s, nom)) |>
    parse_names(basedata, patternGroup)
  
  list(cloud = cloud,
       spec  = spec,
       failed = failed)
  
}

datosP <- process_files(ppathP, pfileP, pgroupP, bd)
datosS <- process_files(ppathS, pfileS, pgroupS, bd)

datosCloud <- bind_rows(datosP$cloud, datosS$cloud)
datosSpec <- bind_rows(datosP$spec, datosS$spec)
failed     <- bind_rows(datosP$failed, datosS$failed)

print(failed |> count(error))

write_csv(datosCloud, paste0("Datos/dat", bd, "_Cloud.csv"))
write_csv(datosSpec, paste0("Datos/dat", bd, "_Spec.csv"))
write_csv(failed,     paste0("Datos/dat", bd, "_failed.csv"))

