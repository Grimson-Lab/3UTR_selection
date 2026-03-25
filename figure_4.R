##############################

# RBPs

# SNP category overlaps

find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
              c(fimo_results_cisbp3[overlapsAny(fimo_results_cisbp3, utrs_inf_filtered) & 
                                            fimo_results_cisbp3$score == fimo_results_cisbp3$score_max &
                                            fimo_results_cisbp3$motif_id %in% 
                                            (motif_info %>%
                                               filter(RBP_Status == "D" & 
                                                        RBP_Name %in% intersect(c(rbp_table_info %>%
                                                                                    filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                             !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", "PABPC3", 
                                                                                                           "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                                    select(...1) %>% unlist() %>% unique(),
                                                                                  "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                                  "CARHSP1", "FUBP3", "KHDRBS2",
                                                                                  "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                                  "RBFOX1", "DAZL", "CELF4",
                                                                                  "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                                  "RBM46", "RBMS1", "RBM45",
                                                                                  "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A"),
                                                                                gtex_v10_gene_tissue_TPM %>% 
                                                                                  filter(Testis>=10) %>% 
                                                                                  select(Description) %>% 
                                                                                  unlist(use.names = F))) %>%
                                               select(Motif_ID) %>% unlist(use.names = F))] %>%
                  mutate(region = consGroup), 
                (utrs_inf_filtered %>% 
                   mutate(region = "All SNPs")),
                (utrs_inf_filtered %>% 
                   mutate(region = "All SNPs2"))) %>%
                as_tibble() %>%
                select(seqnames, start, end, strand, width, region) %>%
                as_granges()) %>%
  as_tibble() %>%
  distinct() %>%
  group_by(freqs_new_max, region) %>%
  dplyr::summarise(n = dplyr::n()) %>%
  pivot_wider(names_from = "region", values_from = "n") %>%
  pivot_longer(cols = c("All SNPs", "cons", "noncons"), names_to = "region", values_to = "n") %>%
  group_by(region) %>%
  mutate(pval = fisher.test(matrix(c(n, `All SNPs2`), 
                                   ncol = 2, nrow = 4), simulate.p.value = T)$p.value*4,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         nsn = sum(n),
         percent = n/nsn*100) %>%
  select(-`All SNPs2`) %>%
  dplyr::rename(freqs = freqs_new_max) %>%
  mutate(freqs = factor(if_else(freqs == "singleton", "Singleton", if_else(freqs == "rare", "Rare", if_else(freqs == "common", "Common", "Low frequency"))), 
                        levels = c("Common", "Low frequency", "Rare", "Singleton"),
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(region, levels = c("All SNPs", "cons", "noncons"), 
                         labels = c("All SNPs", "Conserved", "Nonconserved"))) %>%
  ggplot(aes(x = region, y = percent)) +
  geom_col(position = "dodge", aes(fill = freqs)) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # scale_y_continuous(transform = "log2") + 
  # scale_y_continuous(transform = "sqrt") +
  # scale_y_continuous(transform = "log1p") + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        axis.ticks.length.x = unit(0, "cm"),
        axis.ticks.length.y = unit(0.125, "cm"),
        axis.line = element_line(colour = "black", linewidth = 0.25),
        legend.key.size = unit(0.25, "cm"),
        plot.background = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) + 
  ylab("Proportion of overlapping SNPs")  +
  scale_y_break(c(1.5, 40), scales = "free", space = 0.3, expand = expansion(mult = c(0,0.05))) +
  geom_text(aes(label = p.sig, y = 57), 
            data = . %>% select(p.sig, region) %>% distinct(), 
            color = "black", size = 7 / ggplot2::.pt)

# permutation test

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(6245); mc.reset.stream()

snp_overlap_permut_rbp_cons_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(fimo_results_cisbp3[overlapsAny(fimo_results_cisbp3, utrs_inf_filtered) & 
                                 fimo_results_cisbp3$score == fimo_results_cisbp3$score_max &
                                 fimo_results_cisbp3$motif_id %in% 
                                 (motif_info %>%
                                    filter(RBP_Status == "D" & 
                                             RBP_Name %in% intersect(c(rbp_table_info %>%
                                                                         filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                  !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", "PABPC3", 
                                                                                                "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                         select(...1) %>% unlist() %>% unique(),
                                                                       "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                       "CARHSP1", "FUBP3", "KHDRBS2",
                                                                       "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                       "RBFOX1", "DAZL", "CELF4",
                                                                       "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                       "RBM46", "RBMS1", "RBM45",
                                                                       "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A"),
                                                                     gtex_v10_gene_tissue_TPM %>% 
                                                                       filter(Testis>=10) %>% 
                                                                       select(Description) %>% 
                                                                       unlist(use.names = F))) %>%
                                    select(Motif_ID) %>% unlist(use.names = F))], 
          ~consGroup), 
    utrs_inf_filtered_per_base, times = 999, mc.cores = 12)

saveRDS(snp_overlap_permut_rbp_cons_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_rbp_cons_inf_gene.RDS")

snp_overlap_permut_rbp_cons_inf_gene %>%
mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                      labels = c("Common (MAF > 5%)", "Low frequency\n(1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
       cons = if_else(region == "cons", "Conserved", "Nonconserved")) %>%
  group_by(cons, freqs, permut) %>%
  summarise(ratio = (sum(n_obs) + 1)/(sum(n_permut) + 1)) %>%
  mutate(pval = min(mean(c(ratio>=1,1)), mean(c(ratio<=1,1))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(x = cons, y = log2(ratio), color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) + 
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.2) + 
  theme_pubclean(base_size = 7, base_family = "Arial") + 
  # facet_wrap(. ~ cons) +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        strip.background = element_blank(),
        panel.grid.major.y = element_blank(), 
        axis.ticks.length = unit(0, "cm"),
        plot.background = element_blank(),
        axis.line = element_line(linewidth = 0.25),
        axis.text = element_text(color = "black", size = 7)) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  ylab(expression("log"[2]*" odds ratio")) + 
  geom_text(data = . %>%
              group_by(cons, freqs, p.sig) %>%
              summarise(ym = max(log2(ratio))+0.2),
            aes(label = p.sig, group = freqs, y = ym, color = freqs), size = 7/ggplot2::.pt, 
            position = position_dodge(width = 0.9), angle = 90, show.legend = F, hjust = 1, vjust = 0.75)


# permutation individually

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(6245); mc.reset.stream()

snp_overlap_permut_rbp_cons_ind_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(fimo_results_cisbp3[overlapsAny(fimo_results_cisbp3, utrs_inf_filtered) & 
                                fimo_results_cisbp3$score == fimo_results_cisbp3$score_max &
                                fimo_results_cisbp3$motif_id %in% 
                                 (motif_info %>%
                                    filter(RBP_Status == "D" & 
                                             RBP_Name %in% intersect(c(rbp_table_info %>%
                                                                         filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                  !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", "PABPC3", 
                                                                                                "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                         select(...1) %>% unlist() %>% unique(),
                                                                       "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                       "CARHSP1", "FUBP3", "KHDRBS2",
                                                                       "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                       "RBFOX1", "DAZL", "CELF4",
                                                                       "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                       "RBM46", "RBMS1", "RBM45",
                                                                       "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A"),
                                                                     gtex_v10_gene_tissue_TPM %>% 
                                                                       filter(Testis>=10) %>% 
                                                                       select(Description) %>% 
                                                                       unlist(use.names = F))) %>%
                                    select(Motif_ID) %>% unlist(use.names = F))] %>%
            mutate(splitBy = paste0(rbpName, "_", consGroup)), 
          ~splitBy), 
    utrs_inf_filtered_per_base, times = 999, mc.cores = 5)

saveRDS(snp_overlap_permut_rbp_cons_ind_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_rbp_cons_ind_inf_gene.RDS")

# insight2


sapply(c("full", "eta", "rho", "gamma"), 
       function(x) 
         write.table(liftOver(
           GenomicRanges::reduce(
             fimo_results_cisbp3[overlapsAny(fimo_results_cisbp3, utrs_inf_filtered) & 
                                    fimo_results_cisbp3$score == fimo_results_cisbp3$score_max &
                                    fimo_results_cisbp3$motif_id %in% 
                                    (motif_info %>%
                                       filter(RBP_Status == "D" & 
                                                RBP_Name %in% intersect(c(rbp_table_info %>%
                                                                            filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                     !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", "PABPC3", 
                                                                                                   "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                            select(...1) %>% unlist() %>% unique(),
                                                                          "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                          "CARHSP1", "FUBP3", "KHDRBS2",
                                                                          "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                          "RBFOX1", "DAZL", "CELF4",
                                                                          "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                          "RBM46", "RBMS1", "RBM45",
                                                                          "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A"),
                                                                        gtex_v10_gene_tissue_TPM %>% 
                                                                          filter(Testis>=10) %>% 
                                                                          select(Description) %>% 
                                                                          unlist(use.names = F))) %>%
                                       select(Motif_ID) %>% unlist(use.names = F)) & 
                                   fimo_results_cisbp3$phast470 <=0.5]), 
           import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
             as_tibble() %>% 
             mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
             select(-group, -group_name) %>% 
             distinct() %>% 
             relocate(namess, .after = end), 
           paste0("insight2_tests/final/inf_3utr_rbp_noncons_", x, ".bed"),
           sep = "\t", quote = F, row.names = F, col.names = F))


sapply(c("full", "eta", "rho", "gamma"), 
       function(x) 
         write.table(liftOver(
           GenomicRanges::reduce(
             fimo_results_cisbp3[overlapsAny(fimo_results_cisbp3, utrs_all_filtered) & 
                                   fimo_results_cisbp3$score == fimo_results_cisbp3$score_max &
                                   fimo_results_cisbp3$motif_id %in% 
                                   (motif_info %>%
                                      filter(RBP_Status == "D" & 
                                               RBP_Name %in% 
                                               # intersect(
                                                 c(rbp_table_info %>%
                                                                           filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                    !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", "PABPC3", 
                                                                                                  "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                           select(...1) %>% unlist() %>% unique(),
                                                                         "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                         "CARHSP1", "FUBP3", "KHDRBS2",
                                                                         "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                         "RBFOX1", "DAZL", "CELF4",
                                                                         "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                         "RBM46", "RBMS1", "RBM45",
                                                                         "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A")
                                                                       # ,
                                                                       # gtex_v10_gene_tissue_TPM %>% 
                                                                       #   filter(Testis>=5) %>% 
                                                                       #   select(Description) %>% 
                                                                       #   unlist(use.names = F))
                                    ) %>%
                                      select(Motif_ID) %>% unlist(use.names = F)) & 
                                   fimo_results_cisbp3$phast470 <=0.5]), 
           import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
             as_tibble() %>% 
             mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
             select(-group, -group_name) %>% 
             distinct() %>% 
             relocate(namess, .after = end), 
           paste0("insight2_tests/final/all_3utr_rbp_noncons_", x, ".bed"),
           sep = "\t", quote = F, row.names = F, col.names = F))



sapply(c("full", "eta", "rho", "gamma"), 
       function(x) 
         write.table(liftOver(
           GenomicRanges::reduce(
             phastcons_phylop_470_utrs_all_gr[overlapsAny(phastcons_phylop_470_utrs_all_gr, utrs_inf_filtered) &
                                                phastcons_phylop_470_utrs_all_gr$phast470<=0.5]), 
           import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
             as_tibble() %>% 
             mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
             select(-group, -group_name) %>% 
             distinct() %>% 
             relocate(namess, .after = end), 
           paste0("insight2_tests/final/inf_3utr_noncons_bases_", x, ".bed"),
           sep = "\t", quote = F, row.names = F, col.names = F))


list(`All\nnonconserved` = insightGetPvals2("/workdir/infertility_variant_analysis/insight2_tests/final/inf_3utr_noncons_bases"),
     `Nonconserved\nRBP motifs` = insightGetPvals("/workdir/infertility_variant_analysis/insight2_tests/final/inf_3utr_rbp_noncons"),
     `Nonconserved\nall RBP motifs` = insightGetPvals("/workdir/infertility_variant_analysis/insight2_tests/final/all_3utr_rbp_noncons")) %>%
  bind_rows(.id = "reg_type") %>%
  mutate(pval1 = if_else(var=="Rho",
                         if_else(ll_dif1<3.91, "",
                                 if_else(ll_dif1<5.67, "*",
                                         if_else(ll_dif1<8.13, "**", "***"))),
                         if_else(ll_dif1<1.92, "",
                                 if_else(ll_dif1<3.32, "*",
                                         if_else(ll_dif1<5.41, "**", "***")))),
         pval2 = if_else(var=="Rho",
                         if_else(ll_dif2<3.91, "",
                                 if_else(ll_dif2<5.67, "*",
                                         if_else(ll_dif2<8.13, "**", "***"))),
                         if_else(ll_dif2<1.92, "",
                                 if_else(ll_dif2<3.32, "*",
                                         if_else(ll_dif2<5.41, "**", "***"))))) %>%
  filter(var %in% c("Rho", "Dp", "Pw")) %>%
  mutate(var = factor(var,
                      levels = c("Rho", "Dp", "Pw"),
                      labels = c("Rho\n(Frac sites\nunder selection)", "Dp\n(Positive\nselection)", "Pw\n(weak negative\nselection)"))) %>%
  ggplot(aes(x = reg_type, color = var, y = Model, ymin = Model-Errs, ymax = Model+Errs, label = pval1)) + 
  geom_pointrange(position = position_dodge(width = 0.9), linewidth = 0.3, size = 0.2) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.title = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank(),
        axis.text = element_text(color = "black"),
        axis.line = element_line(linewidth = 0.25)) + 
  geom_text(aes(y = Model+Errs+0.3), show.legend = F, position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt)





# overrepresentation test



rbp_inf_gene_gained <- 
  find_overlaps(utrs_all_filtered,
                find_overlaps(gnomad_3UTR_all_combined_ancestral_dr %>%
                                mutate(alleleCat = if_else(isA, "lost", "gained")),
                              fimo_results_strand2 %>%
                                as_tibble() %>%
                                filter(consGroup == "noncons" & score == score_max & 
                                         motif_id %in% motif_info$Motif_ID[motif_info$RBP_Name %in% (c(rbp_table_info %>%
                                                                                                         filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                                                  !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", "PABPC3", "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                                                         select(...1) %>% unlist() %>% unique(),
                                                                                                       "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                                                       "CARHSP1", "FUBP3", "KHDRBS2",
                                                                                                       "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                                                       "RBFOX1", "DAZL", "CELF4",
                                                                                                       "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                                                       "RBM46", "RBMS1", "RBM45",
                                                                                                       "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A"))]) %>%
                                as_granges()) %>%
                  filter(alleleCat == "gained", DAF>=0.01)) %>%
  as_tibble() %>%
  select(geneSymbol) %>%
  distinct() %>%
  unlist(use.names = F)






rbp_inf_gene_lost <- 
  find_overlaps(utrs_all_filtered,
                find_overlaps(gnomad_3UTR_all_combined_ancestral_dr %>%
                                mutate(alleleCat = if_else(isA, "lost", "gained")),
                              fimo_results_strand2 %>%
                                as_tibble() %>%
                                filter(consGroup == "noncons"& score == score_max & 
                                         motif_id %in% motif_info$Motif_ID[motif_info$RBP_Name %in% (c(rbp_table_info %>%
                                                                                                         filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                                                  !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", 
                                                                                                                                "PABPC3", "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                                                         select(...1) %>% unlist() %>% unique(),
                                                                                                       "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                                                       "CARHSP1", "FUBP3", "KHDRBS2",
                                                                                                       "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                                                       "RBFOX1", "DAZL", "CELF4",
                                                                                                       "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                                                       "RBM46", "RBMS1", "RBM45",
                                                                                                       "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A"))]) %>%
                                as_granges()) %>%
                  filter(alleleCat == "lost", DAF>=0.01)) %>%
  as_tibble() %>%
  select(geneSymbol) %>%
  distinct() %>%
  unlist(use.names = F)




all_rbp_gene <- 
  find_overlaps_directed(utrs_all_filtered,
                fimo_results_strand2 %>%
                  as_tibble() %>%
                  filter(consGroup == "noncons" & score == score_max & 
                           motif_id %in% motif_info$Motif_ID[motif_info$RBP_Name %in% (c(rbp_table_info %>%
                                                                                           filter((`RNA stability & decay`==1 | `Translation regulation` == 1) & 
                                                                                                    !(...1 %in% c("AGO1", "AGO2", "AGO3", "AGO4", "PABPC1", 
                                                                                                                  "PABPC3", "PABPC4", "PABPN1", "PABPN1L"))) %>% 
                                                                                           select(...1) %>% unlist() %>% unique(),
                                                                                         "YXB1", "YBX2", "RC3H2", "ZC3H14", "ZC3H12B", "ZC3H12C", "RBM4B", "CNBP", 
                                                                                         "CARHSP1", "FUBP3", "KHDRBS2",
                                                                                         "KHDRBS3", "MEX3C", "MEX3D", "MEX3B", "LARP6", "TRIM71", "ELAVL1", "RBMS2", 
                                                                                         "RBFOX1", "DAZL", "CELF4",
                                                                                         "RBM3", "ELAVL2", "DAZ3", "DAZ1", "DAZ4", "RBM42", "RBM38", "CPEB2", "CELF6", 
                                                                                         "RBM46", "RBMS1", "RBM45",
                                                                                         "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A"))]) %>%
                  as_granges()) %>%
  as_tibble() %>%
  select(geneSymbol) %>%
  distinct() %>%
  unlist(use.names = F)





enriched_rbp_bp_all_BP <- clusterProfiler::enrichGO(gene = union(rbp_inf_gene_gained,
                                                              rbp_inf_gene_lost),
                                                 ont = "BP",
                                                 OrgDb = org.Hs.eg.db,
                                                 minGSSize    = 50,
                                                 pvalueCutoff = 1,
                                                 qvalueCutoff = 1,
                                                 universe = all_rbp_gene,
                                                 keyType = "ALIAS")

enriched_rbp_bp_all_BP %>%
  as_tibble() %>%
  select(-geneID)
