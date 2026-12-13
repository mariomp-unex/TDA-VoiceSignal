library(tidyverse)
library(TDA)
library(TDAvec)
library(ripserr)
library(doParallel)
library(patchwork)


bd <- "UEX"
if(bd == "UEX"){
  cloud <- read_csv(paste0("Datos/dat",bd,"_Cloud.csv")) |> 
    select(-c(file,year,dur_used,short)) |> 
    mutate(id_patient = paste0(group,patient), 
           id_record = paste0(group,patient,"a",rep),
           .before = 1)
}else{
  cloud <- read_csv(paste0("Datos/dat",bd,"_Cloud.csv")) |> 
    select(-c(file,dur_used,short)) |> 
    mutate(id_patient = paste0(group,patient), 
           id_record = paste0(group,patient,"a",rep),
           .before = 1)
}


features_topological <- function(diagram,d,t_seq){
  
  name <- paste0("H",d)
  
  #persistent diagram
  D <- diagram |> as.data.frame()
  H <- D[(D$dimension == d)&(is.finite(D$death)), ]

  
  Labels <- paste0(name,"_",c("n","amplitude","entropy","max","mean",
                              "mean_Betti","AUC_Betti","max_Betti",
                              "mean_Lands","AUC_Lands","max_Lands","amp_Lands"))
  
  #persistences
  pers <- H$death - H$birth
  
  if(length(pers) == 0){
    out <- rep(0,length(Labels))
    names(out) <- Labels
    return(out)
  }
  
  #Feat1: number of persistences
  NumPers <- length(pers)
  
  #Feat2: amplitude
  AmpPers <- sqrt(sum(pers^2))
  
  #Feat3: entropy
  p <- pers/sum(pers)
  EntrPers <- -sum(p*log(p))
  
  #Feat4: max persistence
  MaxPers <- max(pers)
  
  #Feat5: mean persistence
  MeanPers <- mean(pers)
  
  
  Dm <- as.matrix(H[,c("dimension","birth","death")])
  #Feats Betti 
  Betti <- Dm |> 
    computeBettiCurve(homDim = d, scaleSeq = t_seq) |> as.vector()
  
  MeanBetti <- mean(Betti)
  AUCBetti <- sum(abs(Betti))
  MaxBetti <- max(abs(Betti))
  

  #Feats Landscape
  Lands <- Dm |> 
    computePersistenceLandscape(homDim = d, scaleSeq = t_seq, k = 1) |> as.vector()
  
  MeanLands <- mean(Lands)
  AUCLands <- sum(abs(Lands))
  MaxLands <- max(abs(Lands))
  AmpLands <- sqrt(sum(Lands^2))
  
  out <- c(NumPers, AmpPers, EntrPers, MaxPers, MeanPers,
           MeanBetti, AUCBetti, MaxBetti,
           MeanLands, AUCLands, MaxLands, AmpLands)
  
  names(out) <- Labels
  out
}

ncores <- detectCores() - 2
cl <- makeCluster(ncores)
registerDoParallel(cl)

comb <- cloud |> distinct(id_patient,id_record,group,patient,rep)
max_death <- 1
t_seq <- seq(0,max_death, length.out = 100)

features <- foreach(
  i = 1:nrow(comb),
  .combine = bind_rows,
  .packages = c("TDA","TDAvec","ripserr","dplyr","tidyr"),
  .export = c("cloud","comb","t_seq","max_death","features_topological")
)%dopar%{
  
  ip <- comb$id_patient[i]
  ire <- comb$id_record[i]
  ir <- comb$rep[i]
  ig <- comb$group[i]
  ipat <- comb$patient[i]
  
  
  data <- cloud |> filter(id_patient == ip, rep == ir) |> 
    select(starts_with("d")) |> as.matrix() 
  
  #normalisation 
  diam <- max(dist(data))
  data <- data/diam
  
  t0 <- Sys.time()
  diagrama <- data |> 
    vietoris_rips(max_dim = 2, threshold = max_death)
  time_sec <- as.numeric(difftime(Sys.time(),t0,units = "secs"))
  
  if(ir == 3) write(ip,file="log_progress.txt",append = TRUE)
  
  H0 <- diagrama |> features_topological(d = 0, t_seq)
  H1 <- diagrama |> features_topological(d = 1, t_seq)
  H2 <- diagrama |> features_topological(d = 2, t_seq)
  
  feat <- c(time = time_sec,diam = diam,H0,H1,H2)
  
  tibble(id_patient = ip, group = ig, patient = ipat, rep = ir) |> 
    bind_cols(as.data.frame(t(feat)))
  
}

stopCluster(cl)


write.csv(features,paste0("Datos/",bd,"_FeatTDA_Cloud.csv"),row.names = FALSE)

