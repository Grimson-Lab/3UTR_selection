##############################

# miRNA targeting


##############################
# SNP category overlaps
##############################

miRNA_overlap_counts <- find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
              c(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                               combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                               c(mirAtlas_med_fam %>%
                                                                                   filter(Tissue == "testis") %>%
                                                                                   arrange(desc(miRTPM)) %>%
                                                                                   ungroup() %>%
                                                                                   slice_head(n = 125) %>%
                                                                                   select(miR.family) %>%
                                                                                   unlist(use.names = F))
                                                                             # & 
                                                                             #   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                             #   miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)]
                                                                             ] %>%
                  mutate(region = paste0(cons, "_", fam_cons)), 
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
  pivot_wider(names_from = "region", values_from = "n")

miRNA_overlap_counts %>%
  pivot_longer(cols = c("All SNPs", "conserved_1", "conserved_2", "nonconserved_0", 
                        "nonconserved_1", "nonconserved_2", "conserved_0"), names_to = "region", values_to = "n") %>%
  mutate(n = if_else(is.na(n), 0, n)) %>%
  group_by(region) %>%
  mutate(pval = fisher.test(matrix(c(n, `All SNPs2`), 
                                   ncol = 2, nrow = 4), simulate.p.value = T)$p.value,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         nsn = sum(n),
         percent = n/nsn*100) %>%
  select(-`All SNPs2`) %>%
  dplyr::rename(freqs = freqs_new_max) %>%
  mutate(freqs = factor(if_else(freqs == "singleton", "Singleton", if_else(freqs == "rare", "Rare", if_else(freqs == "common", "Common", "Low frequency"))), 
                        levels = c("Common", "Low frequency", "Rare", "Singleton"))) %>%
  mutate(cons = factor(str_split_i(region,"_",1), levels = c("All SNPs","conserved", "nonconserved"), labels = c("All SNPs", "Conserved", "Nonconserved")),
         fam_cons = factor(if_else(is.na(str_split_i(region,"_",2)), "", str_split_i(region,"_",2)), 
                           levels = c("", 2,1,0), labels = c("", "Broadly conserved", "Conserved", "Poorly conserved"))) %>%
  filter(!(cons == "Conserved" & fam_cons == "Poorly conserved")) %>% 
  group_by(fam_cons, cons) %>%
  mutate(ym = max(percent)+1) %>%
  ungroup() %>%
  ggplot(aes(x = fam_cons, y = percent)) +
  geom_col(aes(fill = freqs), position = "dodge") + 
  facet_grid(.~cons, scales = "free_x", space = "free_x") +
  # scale_y_continuous(transform = "sqrt") +
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  scale_y_break(c(2.5, 38), scales = "free") +
  geom_text(data = miRNA_overlap_counts %>%
              ungroup() %>%
              pivot_longer(cols = c("conserved_1", "conserved_2", 
                                    "nonconserved_1", "nonconserved_2"), names_to = "region", values_to = "n") %>%
              mutate(fam_cons = str_split_i(region, "_", 2),
                     cons = str_split_i(region, "_", 1))  %>%
              ungroup() %>%
              select(-`All SNPs`, -`All SNPs2`, -conserved_0, -nonconserved_0, -region) %>%
              pivot_wider(names_from = "cons", values_from = "n") %>%
              group_by(fam_cons) %>%
              mutate(pval = fisher.test(matrix(c(conserved, nonconserved),
                                               ncol = 2, nrow = 4), simulate.p.value = F)$p.value,
                     p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
              ungroup() %>%
              select(fam_cons, p.sig) %>%
              distinct() %>%
              mutate(cons = "Conserved", 
                     fam_cons = factor(fam_cons,
                                       levels = c("", 2,1,0), 
                                       labels = c("", "Broadly conserved", "Conserved", "Poorly conserved"))),
            aes(label = p.sig, y = 62), color = "blue", size = 7/ggplot2::.pt) +
  geom_text(data = miRNA_overlap_counts %>%
              ungroup() %>%
              mutate(conserved_1 = fisher.test(matrix(c(conserved_1, conserved_2),
                                                      ncol = 2, nrow = 4), simulate.p.value = F)$p.value,
                     nonconserved_1 = fisher.test(matrix(c(nonconserved_1, nonconserved_2),
                                                      ncol = 2, nrow = 4), simulate.p.value = F)$p.value,
                     nonconserved_0 = fisher.test(matrix(c(nonconserved_0, nonconserved_2),
                                                         ncol = 2, nrow = 4), simulate.p.value = F)$p.value) %>%
              pivot_longer(cols = c("conserved_1", "nonconserved_1", "nonconserved_0"), 
                           names_to = "region", values_to = "pval") %>%
              mutate(fam_cons = str_split_i(region, "_", 2),
                     cons = str_split_i(region, "_", 1))  %>%
              ungroup() %>%
              select(-`All SNPs`, -`All SNPs2`, -conserved_0, -nonconserved_2, -conserved_2, -region) %>%
              mutate(p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
              select(fam_cons, cons, p.sig) %>%
              distinct() %>%
              mutate(cons = factor(cons, 
                                   levels = c("All SNPs","conserved", "nonconserved"), 
                                   labels = c("All SNPs", "Conserved", "Nonconserved")),
                     fam_cons = factor(fam_cons,
                                       levels = c("", 2,1,0), 
                                       labels = c("", "Broadly conserved", "Conserved", "Poorly conserved"))),
            aes(label = p.sig, y = 64), color = "red", size = 7/ggplot2::.pt) +
  geom_text(data = . %>%
              select(ym, cons, fam_cons, p.sig) %>%
              distinct(),
            aes(label = p.sig, y = ym), color = "black", size = 7/ggplot2::.pt) +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab("Proportion of overlapping SNPs")

##############################
# permutation test
##############################

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(298475); mc.reset.stream(); snp_overlap_permut_miRNA_cons_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                         combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                         c(mirAtlas_med_fam %>%
                                                                             filter(Tissue == "testis") %>%
                                                                             arrange(desc(miRTPM)) %>%
                                                                             ungroup() %>%
                                                                             slice_head(n = 125) %>%
                                                                             select(miR.family) %>%
                                                                             unlist(use.names = F))
                                                                       & 
                                                                         combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                         miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                         overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                     utrs_inf_filtered)] %>%
            mutate(splitBy = paste0(cons, "_", fam_cons)) %>%
            as_tibble() %>%
            dplyr::select(strand, seqnames, start, end, width, splitBy) %>%
            as_granges(), ~splitBy), 
    utrs_inf_filtered_per_base, times = 999, mc.cores = 18)

saveRDS(snp_overlap_permut_miRNA_cons_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_miRNA_cons_inf_gene.RDS")


snp_overlap_permut_miRNA_cons_inf_gene %>%
  mutate(cons = str_split_i(region, "_", 1),
         fam_cons = str_split_i(region, "_", 2),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         cons = if_else(cons == "conserved", "Conserved", "Nonconserved"),
         fam_cons = factor(fam_cons, levels = c(2,1,0), labels = c("Broadly conserved", "Conserved", "Poorly conserved"))) %>%
  filter(fam_cons!= "-1" & !(fam_cons=="Poorly conserved" & cons == "Conserved")) %>%
  group_by(freqs, cons, fam_cons, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = fam_cons, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0,
               position = position_dodge(width = 0.9)) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.15, "cm"),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  facet_grid(.~cons, scales = "free_x", space = "free_x") +
  geom_text(data = . %>%
              group_by(freqs, cons, fam_cons, p.sig) %>%
              summarise(ym = max(log2(ratio)) + 0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, vjust = 1, hjust = 0.75) +
  guides(fill=guide_legend(nrow=2,byrow=TRUE))



##############################
# permutation individually
##############################


RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(934821); mc.reset.stream(); snp_overlap_permut_miRNA_cons_ind_fam_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                         combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                         c(mirAtlas_med_fam %>%
                                                                             filter(Tissue == "testis") %>%
                                                                             arrange(desc(miRTPM)) %>%
                                                                             ungroup() %>%
                                                                             slice_head(n = 125) %>%
                                                                             select(miR.family) %>%
                                                                             unlist(use.names = F))
                                                                       & 
                                                                         # combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                         # miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                         overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                     utrs_inf_filtered)] %>%
            mutate(splitBy = paste0(cons, "_", miR.family)) %>%
            as_tibble() %>%
            dplyr::select(strand, seqnames, start, end, width, splitBy) %>%
            as_granges(), ~splitBy), 
    utrs_inf_filtered_per_base, times = 999, mc.cores = 10)

saveRDS(snp_overlap_permut_miRNA_cons_ind_fam_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_miRNA_cons_ind_fam_inf_gene.RDS")

snp_overlap_permut_miRNA_cons_ind_fam_inf_gene_info <- snp_overlap_permut_miRNA_cons_ind_fam_inf_gene %>%
  mutate(miR_family = str_split_i(region, "_", 2),
         cons = str_split_i(region, "_", 1),
         family_cons = miRNA_families_human_unique$Family.Conservation.[match(miR_family, miRNA_families_human_unique$miR.family)])

snp_overlap_permut_miRNA_cons_ind_fam_inf_gene_info %>%
  filter(grepl("miR-29-3p", region) | miR_family == "let-7-5p/98-5p") %>%
  filter(cons == "conserved") %>%
  group_by(freqs, cons, miR_family, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1),
            n_obs = sum(n_obs),
            n_permut = sum(n_permut)) %>%
  # filter(n_obs>0) %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         cons = if_else(cons == "conserved", "Conserved", "Nonconserved"),
         pval = min(mean(c(ratio>=1, 1)), mean(c(ratio<=1, 1))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = miR_family, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  # facet_wrap(.~miR_family) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.title.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        strip.background = element_blank(),
        legend.title = element_blank(),
        axis.line = element_line(linewidth = 0.25)) +
  geom_text(data = . %>%
              group_by(freqs, miR_family, p.sig) %>%
              summarise(ym = max(log2(ratio)) + 0.4),
            aes(label = p.sig, y = ym, color = freqs), size = 7/ggplot2::.pt, angle = 90, position = position_dodge(width = 0.9), vjust = 1, hjust = 0.75) +
  ylab(expression("log"[2]*" odds ratio"))

snp_overlap_permut_miRNA_cons_ind_fam_inf_gene_info %>%
  filter(family_cons!= "-1") %>%
  group_by(freqs, family_cons, cons, miR_family, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1),
            n_obs = sum(n_obs),
            n_permut = sum(n_permut)) %>%
  # filter(n_obs>0) %>%
  summarise(med_ratio = mean(log2(ratio)),
            pval = min(mean(c(ratio>=1,1)), mean(c(ratio<=1,1)))) %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         cons = if_else(cons == "conserved", "Conserved", "Nonconserved"),
         family_cons = factor(family_cons, levels = c(2,1,0), labels = c("Broadly conserved", "Conserved", "Poorly conserved"))) %>%
  ggplot(aes(y = freqs, x = miR_family, color = med_ratio, size = -log10(pval))) + 
  geom_point() + 
  facet_grid(cons~family_cons, space = "free_x", scales = "free_x") + 
  theme_pubclean(base_size = 7) + 
  scale_color_gradient2(high = "red", low = "blue") +
  # scale_color_gradientn(colors = c("darkblue", "blue", "white", "red", "darkred"), values = rescale(c(-2.2, -2.2/2, 0, 0.75, 1.5))) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        strip.background = element_blank(),
        legend.key.height = unit(0.25, "cm"),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text.y.right = element_text(angle = 0),
        legend.ticks.length = unit(0.125, "cm")) +
  labs(color = "median log2 odds ratio") + 
  scale_size_binned(breaks = c(1.3,2,3,4), range = c(0.1,2))


##############################
# permutation by seed type
##############################


RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(091831431); mc.reset.stream(); snp_overlap_permut_miRNA_cons_site_type_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                         combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                         c(mirAtlas_med_fam %>%
                                                                             filter(Tissue == "testis") %>%
                                                                             arrange(desc(miRTPM)) %>%
                                                                             ungroup() %>%
                                                                             slice_head(n = 125) %>%
                                                                             select(miR.family) %>%
                                                                             unlist(use.names = F))
                                                                       & 
                                                                         combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                         miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                         overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                     utrs_inf_filtered)] %>%
            mutate(splitBy = paste0(cons, "_", fam_cons, "_", Site.Type)) %>%
            as_tibble() %>%
            dplyr::select(strand, seqnames, start, end, width, splitBy) %>%
            as_granges(), ~splitBy), 
    utrs_inf_filtered_per_base, times = 999, mc.cores = 18)

saveRDS(snp_overlap_permut_miRNA_cons_site_type_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_miRNA_cons_site_type_inf_gene.RDS")


snp_overlap_permut_miRNA_cons_site_type_inf_gene %>%
  mutate(site_type = str_split_i(region, "_", 3),
         family_cons = str_split_i(region, "_", 2),
         cons = str_split_i(region, "_", 1)) %>%
  filter(site_type %in% c(1,2,3) & family_cons!="-1") %>%
  group_by(cons, site_type, freqs, family_cons, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1),
            n_obs = sum(n_obs),
            n_permut = sum(n_permut)) %>%
  # filter(n_obs>0) %>%
  filter(!(family_cons == 0 & cons == "conserved") & cons == "conserved") %>%
  # filter(family_cons == 2) %>%
  group_by(cons, site_type, freqs, family_cons) %>%
  mutate(pval = min(mean(c(ratio>1,1)), mean(c(ratio<1,1)))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  mutate(family_cons = factor(family_cons, levels = c(2,1,0), labels = c("Broadly conserved", "Conserved", "Poorly conserved")),
         cons = if_else(cons == "conserved", "Conserved", "Nonconserved"), 
         site_type = factor(site_type, levels = c(1,2,3), labels = c("7mer-a1", "7mer-m8", "8mer"))) %>%
  ggplot(aes(y = log2(ratio), x = site_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.2) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # facet_grid(.~site_type, scales = "free_x") + 
  facet_grid(.~family_cons) +
  theme(axis.title.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        strip.background = element_blank(),
        legend.title = element_blank(),
        axis.line = element_line(linewidth = 0.25),
        legend.position = "none") + 
  geom_text(data = . %>%
              group_by(freqs, site_type, family_cons, p.sig) %>%
              summarise(ym = max(log2(ratio)) + 0.4),
            aes(label = p.sig, group = freqs, y = ym, color = freqs), 
            size = 7/ggplot2::.pt, 
            position = position_dodge(width = 0.9), 
            angle = 90, vjust = 1, hjust = 0.75) +
  ylab(expression("log"[2]*" odds ratio"))
  