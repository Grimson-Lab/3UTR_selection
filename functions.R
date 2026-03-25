

# inside function for SNP permutation, runs individual permutation
# input snps: SNP granges with metadata columns ref (SNP reference nucleotide), bp_3 (SNP reference nucleotide and flanking nucleotide), freqs_new_max (frequency category of SNP)
# input background: granges of each base in 3′UTRs being tested with metadata columns ref (position reference nucleotide), bp_3 (position reference nucleotide and flanking nucleotide)
# input reg_regions: list of GRanges objects separated by regulatory site types

snps_individual_test_bp_3_new_freq <- function(snps, background, reg_regions){
  
  region_table <- as.data.frame(snps) %>%
    group_by(bp_3, seqnames) %>%
    nest()
  random_table <- as.data.frame(background) %>%
    group_by(bp_3, seqnames) %>%
    nest(.key = "rand_data")
  
  rand_snps <- left_join(region_table,random_table)%>%
    mutate(n = unlist(map_dbl(data, nrow))) %>%
    rowwise() %>%
    mutate(random_reg = list(tibble(bind_cols(rand_data[sample(nrow(rand_data), size = n),], data.frame(freqs_new_max = data$freqs_new_max))))) %>%
    dplyr::select(-rand_data, -data) %>%
    unnest(cols = random_reg) %>%
    as_granges()
  
  
  
  hits <- GenomicRanges::findOverlaps(rand_snps, reg_regions)
  
  
  m_hits <- as.data.frame(hits) %>%
    mutate(region = names(reg_regions)[subjectHits],
           freqs = rand_snps$freqs_new_max[queryHits]) %>%
    group_by(region, freqs) %>%
    summarize(n_permut = dplyr::n())
  # return(m_hits)
  
  return(m_hits)
  
}

# wrapper function to get observed overlap, run permutations, and format output
# input snps: SNP granges with metadata columns ref (SNP reference nucleotide), bp_3 (SNP reference nucleotide and flanking nucleotide), freqs_new_max (frequency category of SNP)
# input background: granges of each base in 3′UTRs being tested with metadata columns ref (position reference nucleotide), bp_3 (position reference nucleotide and flanking nucleotide)
# input reg_regions: list of GRanges objects separated by regulatory site types

snp_permut_overlap_nonparallel_bp3_new_freq <- function(snps, reg_region, background, times = 1, mc.cores = 1){
  
  freqs_types <- unique(snps$freqs_new_max)
  
  obs_hits_bp_3 <- findOverlaps(snps,reg_region)
  
  m_obs_hits_bp_3 <- as.data.frame(obs_hits_bp_3) %>%
    mutate(region = names(reg_region)[subjectHits],
           freqs = snps$freqs_new_max[queryHits]) %>%
    group_by(region, freqs) %>%
    summarize(n_obs = dplyr::n())
  
  
  if(mc.cores == 1 | !is.numeric(mc.cores)){
    permut_nums_bp_3 <- sapply(1:times, function(qq) snps_individual_test_bp_3_new_freq(snps, 
                                                                                        background, 
                                                                                        reg_region), simplify = F)
  }else{
    permut_nums_bp_3 <- mclapply(1:times, function(qq) snps_individual_test_bp_3_new_freq(snps, 
                                                                                          background, 
                                                                                          reg_region), mc.cores = mc.cores)
  }
  
  
  
  names(permut_nums_bp_3) <- paste0("m_", 1:times)
  
  permut_nums_bp_3 <- permut_nums_bp_3 %>% 
    bind_rows(.id = "permut")
  
  start_df <- sapply(names(reg_region), function(x) data.frame(freqs = unlist(sapply(freqs_types, function(yy) rep(yy, times = times), simplify = F)), 
                                                               permut = rep(paste0("m_", 1:times), times = length(freqs_types)),
                                                               region = x), simplify = F) %>%
    bind_rows()
  
  overall_snp_permut_all_genes_overlap_bp_3 <- full_join(full_join(start_df,
                                                                   permut_nums_bp_3),
                                                         m_obs_hits_bp_3) %>%
    mutate(across(n_permut:n_obs, ~ if_else(is.na(.x), 0, .x)))
  
  return(overall_snp_permut_all_genes_overlap_bp_3)
}

insightGetPvals <- function(x=NULL){
  if(is.null(x)){
    stop("File prefix must be provided.")
  } else if(!file.exists(paste0(x, "_full.insres"))){
    stop("File does not exist.")
  }
  
  fullF <- read_table(paste0(x, "_full.insres"), skip = 1, n_max = 3)
  rhoF <- read_table(paste0(x, "_rho.insres"), skip = 1, n_max = 2)
  etaF <- read_table(paste0(x, "_eta.insres"), skip = 1, n_max = 2)
  gammaF <- read_table(paste0(x, "_gamma.insres"), skip = 1, n_max = 2)
  
  retT <- fullF[1:2,1:6] %>%
    dplyr::rename(stat = `ModelP:`) %>%
    dplyr::mutate(stat = str_split_i(stat, ":", 1),
                  Eta = as.numeric(Eta)) %>%
    pivot_longer(c("Rho", "Eta", "Gamma", "Dp", "Pw"), names_to = "var", values_to = "var_val") %>%
    pivot_wider(names_from = "stat", values_from = "var_val")
  
  pvalsRet <- data.frame(var = c("Rho", "Eta", "Gamma", "Dp", "Pw"),
                         ll_dif1 = -1*unlist(c(fullF[3,2]-rhoF[2,2],
                                               fullF[3,2]-etaF[2,2],
                                               fullF[3,2]-gammaF[2,2],
                                               fullF[3,2]-etaF[2,2],
                                               fullF[3,2]-gammaF[2,2])),
                         ll_dif2 = -1*unlist(c(fullF[3,3]-rhoF[2,3],
                                               fullF[3,3]-etaF[2,3],
                                               fullF[3,3]-gammaF[2,3],
                                               fullF[3,3]-etaF[2,3],
                                               fullF[3,3]-gammaF[2,3])))
  
  return(left_join(retT,
                   pvalsRet))
  
}


insightGetPvals2 <- function(x=NULL){
  if(is.null(x)){
    stop("File prefix must be provided.")
  } else if(!file.exists(paste0(x, "_full.insres"))){
    stop("File does not exist.")
  }
  
  fullF <- read_table(paste0(x, "_full.insres"), skip = 1, n_max = 3)
  rhoF <- read_table(paste0(x, "_rho.insres"), skip = 1, n_max = 2)
  etaF <- read_table(paste0(x, "_eta.insres"), skip = 1, n_max = 3)
  gammaF <- read_table(paste0(x, "_gamma.insres"), skip = 1, n_max = 2)
  
  retT <- fullF[1:2,1:6] %>%
    dplyr::rename(stat = `ModelP:`) %>%
    dplyr::mutate(stat = str_split_i(stat, ":", 1),
                  Eta = as.numeric(Eta)) %>%
    pivot_longer(c("Rho", "Eta", "Gamma", "Dp", "Pw"), names_to = "var", values_to = "var_val") %>%
    pivot_wider(names_from = "stat", values_from = "var_val")
  
  pvalsRet <- data.frame(var = c("Rho", "Eta", "Gamma", "Dp", "Pw"),
                         ll_dif1 = -1*unlist(c(fullF[3,2]-rhoF[2,2],
                                               fullF[3,2]-etaF[3,2],
                                               fullF[3,2]-gammaF[2,2],
                                               fullF[3,2]-etaF[3,2],
                                               fullF[3,2]-gammaF[2,2])),
                         ll_dif2 = -1*unlist(c(fullF[3,3]-rhoF[2,3],
                                               fullF[3,3]-etaF[3,3],
                                               fullF[3,3]-gammaF[2,3],
                                               fullF[3,3]-etaF[3,3],
                                               fullF[3,3]-gammaF[2,3])))
  
  return(left_join(retT,
                   pvalsRet))
  
}