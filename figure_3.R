###########################

# polyA signals

# SNP category overlaps

find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
              find_overlaps_directed(c(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=1] %>%
                                         mutate(region = polyA_grouping)
              ),
              utrs_inf_filtered) %>%
                as_tibble() %>%
                select(seqnames, start, end, strand, width, region) %>%
                as_granges()) %>%
  as_tibble() %>%
  select(seqnames, start, region, max_AF) %>% 
  mutate(max_AF = if_else(max_AF>0.5, 1-max_AF, max_AF)) %>%
  distinct() %>%
  group_by(region) %>%
  summarise(mea = mean(max_AF))

find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
              find_overlaps_directed(c(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=1] %>%
                                         mutate(region = polyA_grouping)
              ),
              utrs_inf_filtered) %>%
                as_tibble() %>%
                select(seqnames, start, end, strand, width, region) %>%
                as_granges()) %>%
  as_tibble() %>%
  select(seqnames, start, region, max_AF) %>%
  distinct() %>%
  ggplot(aes(x = max_AF, color = region)) + 
  stat_ecdf()

find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
              find_overlaps_directed(c(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=1] %>%
                                         mutate(region = polyA_grouping)
              ),
              utrs_inf_filtered) %>%
                as_tibble() %>%
                select(seqnames, start, end, strand, width, region) %>%
                as_granges()) %>%
  as_tibble() %>%
  mutate(max_AF = if_else(max_AF>0.5, 1-max_AF, max_AF)) %>%
  # filter(max_AF>=0.01) %>%
  select(seqnames, start, region, max_AF) %>%
  distinct() %>%
  wilcox_test(formula = max_AF ~ region, alternative = "less")


find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
              find_overlaps_directed(c(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=1] %>%
                  mutate(region = polyA_grouping), 
                  polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=1 & 
                                               polyAsite_all_sites_gr_PAS$polyA_grouping == "Weak"] %>%
                  mutate(region = "Weak2"),
                  polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=1 & 
                                                      polyAsite_all_sites_gr_PAS$polyA_grouping == "Strong"] %>%
                  mutate(region = "Strong2")
                ),
                utrs_inf_filtered) %>%
                as_tibble() %>%
                select(seqnames, start, end, strand, width, region) %>%
                as_granges()) %>%
  as_tibble() %>%
  select(seqnames, start, region, freqs_new_max) %>%
  distinct() %>%
  group_by(freqs_new_max, region) %>%
  dplyr::summarise(n = dplyr::n()) %>%
  pivot_wider(names_from = "region", values_from = "n") %>%
  pivot_longer(cols = c("Strong", "Intermediate", "Weak"), names_to = "region", values_to = "n") %>%
  group_by(region) %>%
  mutate(pval = fisher.test(matrix(c(n, Strong2), 
                                   ncol = 2, nrow = 4), simulate.p.value = F)$p.value*3,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         pval2 = fisher.test(matrix(c(n, Weak2), 
                                   ncol = 2, nrow = 4), simulate.p.value = F)$p.value*3,
         nsn = sum(n),
         percent = n/nsn*100) %>%
  select(-Strong2, -Weak2) %>%
  mutate(p.sig2 = if_else(pval2<0.001, "***", if_else(pval2<0.01, "**", if_else(pval2<0.05, "*", "")))) %>%
  dplyr::rename(freqs = freqs_new_max) %>%
  mutate(freqs = factor(if_else(freqs == "singleton", "Singleton", if_else(freqs == "rare", "Rare", if_else(freqs == "common", "Common", "Low frequency"))), 
                        levels = c("Common", "Low frequency", "Rare", "Singleton"),
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(region, levels = c("Strong", "Intermediate", "Weak"))) %>%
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
            color = "black", size = 7 / ggplot2::.pt) +
  geom_text(aes(label = p.sig2, y = 59), 
            data = . %>% select(p.sig2, region) %>% distinct(), 
            color = "black", size = 7 / ggplot2::.pt)




# permutation based on strength


RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(2784); mc.reset.stream(); snp_overlap_permut_polyA_stren_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              split(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=0.5 & 
                                                                                          overlapsAny(polyAsite_all_sites_gr_PAS, utrs_inf_filtered)], 
                                                    ~polyA_grouping), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_polyA_stren_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_stren_inf_gene.RDS")

snp_overlap_permut_polyA_stren_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         PAS_type = factor(region, 
                           levels = c("Strong", "Intermediate", "Weak"))) %>%
  group_by(PAS_type, freqs, permut) %>%
  summarize(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = PAS_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  geom_text(data = . %>% group_by(freqs, PAS_type, p.sig) %>%
              summarise(ym = max(log2(ratio))+0.2) %>%
              ungroup(),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, vjust = 0.75) +
  theme(axis.title.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.title = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "none",
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio"))

# permutation based on # pA sites w/ strength


RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(987234); mc.reset.stream(); snp_overlap_permut_polyA_stren_num_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              split(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=0.5 & 
                                                                                        overlapsAny(polyAsite_all_sites_gr_PAS, utrs_inf_filtered)] %>%
                                                mutate(splitBy = paste0(polyA_grouping, "_", if_else(site_type == "single", "Single", "Multiple"))), 
                                              ~splitBy), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_polyA_stren_num_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_stren_num_inf_gene.RDS")


snp_overlap_permut_polyA_stren_num_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         PAS_type = factor(str_split_i(region, "_", 1), 
                           levels = c("Strong", "Intermediate", "Weak")),
         PAS_num = factor(str_split_i(region, "_", 2), 
                           levels = c("Single", "Multiple"))) %>%
  group_by(PAS_type, PAS_num, freqs, permut) %>%
  summarize(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = PAS_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  facet_grid(.~PAS_num) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  geom_text(data = . %>% group_by(freqs, PAS_type, p.sig, PAS_num) %>%
              summarise(ym = max(log2(ratio))+0.2) %>%
              ungroup(),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, vjust = 0.75) +
  theme(axis.title.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.title = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "none",
        axis.line = element_line(linewidth = 0.25),
        strip.text = element_text(size = 7),
        strip.background = element_blank()) + 
  ylab(expression("log"[2]*" odds ratio"))


# permutation based on usage w/ strength


RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(78943); mc.reset.stream(); snp_overlap_permut_polyA_stren_num_usage_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              split(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=0.5 & 
                                                                                          overlapsAny(polyAsite_all_sites_gr_PAS, utrs_inf_filtered)] %>%
                                                      mutate(splitBy = paste0(polyA_grouping, "_", if_else(site_type == "single", "Single", "Multiple"), "_", expr_all)), 
                                                    ~splitBy), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_polyA_stren_num_usage_inf_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_stren_num_usage_inf_gene.RDS")

snp_overlap_permut_polyA_stren_num_usage_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         PAS_type = factor(str_split_i(region, "_", 1), 
                           levels = c("Strong", "Intermediate", "Weak")),
         PAS_num = factor(str_split_i(region, "_", 2), 
                          levels = c("Single", "Multiple")),
         PAS_use = factor(str_split_i(region, "_", 3), 
                          levels = c("primary", "secondary"),
                          labels = c("Primary", "Secondary"))) %>%
  group_by(PAS_type, PAS_use, PAS_num, freqs, permut) %>%
  summarize(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  filter(PAS_num == "Multiple") %>%
  ggplot(aes(y = log2(ratio), x = PAS_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  facet_grid(.~PAS_use) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  geom_text(data = . %>% group_by(PAS_use, freqs, PAS_type, p.sig, PAS_num) %>%
              summarise(ym = max(log2(ratio))+0.2) %>%
              ungroup(),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, vjust = 0.75) +
  theme(axis.title.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.title = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "none",
        axis.line = element_line(linewidth = 0.25),
        strip.text = element_text(size = 7),
        strip.background = element_blank()) + 
  ylab(expression("log"[2]*" odds ratio"))


# permutation based on distance and usage w/ strength

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(03894); mc.reset.stream(); snp_overlap_permut_polyA_stren_num_usage_dist_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              split(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=0.5 & 
                                                                                          overlapsAny(polyAsite_all_sites_gr_PAS, utrs_inf_filtered)] %>%
                                                      mutate(splitBy = paste0(polyA_grouping, "_", site_type, "_", expr_all)), 
                                                    ~splitBy), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_polyA_stren_num_usage_dist_inf_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_stren_num_usage_dist_inf_gene.RDS")


snp_overlap_permut_polyA_stren_num_usage_dist_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         PAS_type = factor(str_split_i(region, "_", 1), 
                           levels = c("Strong", "Intermediate", "Weak")),
         PAS_num = factor(str_split_i(region, "_", 2), 
                          levels = c("single", "proximal", "middle", "distal"),
                          labels = c("Single", "Proximal", "Middle", "Distal")),
         PAS_use = factor(str_split_i(region, "_", 3), 
                          levels = c("primary", "secondary"),
                          labels = c("Primary", "Secondary"))) %>%
  group_by(PAS_use, PAS_num, freqs, permut) %>%
  summarize(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  filter(PAS_num != "Single" & PAS_use == "Secondary") %>%
  ggplot(aes(y = log2(ratio), x = PAS_num, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # facet_grid(.~PAS_use) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  geom_text(data = . %>% group_by(PAS_use, freqs, p.sig, PAS_num) %>%
              summarise(ym = max(log2(ratio))+0.2) %>%
              ungroup(),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, vjust = 0.75) +
  theme(axis.title.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.title = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "none",
        axis.line = element_line(linewidth = 0.25),
        strip.text = element_text(size = 7),
        strip.background = element_blank()) + 
  ylab(expression("log"[2]*" odds ratio"))



RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(0923481134); mc.reset.stream(); snp_overlap_permut_polyA_stren_num_usage_dist_together_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              split(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=0.5 & 
                                                                                 overlapsAny(polyAsite_all_sites_gr_PAS, utrs_inf_filtered)] %>%
                                                      mutate(splitBy = paste0("polyA_grouping", "_", site_type, "_", expr_all)), 
                                                    ~splitBy), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_polyA_stren_num_usage_dist_together_inf_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_stren_num_usage_dist_together_inf_gene.RDS")

snp_overlap_permut_polyA_stren_num_usage_dist_together_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         PAS_num = factor(str_split_i(region, "_", 3), 
                          levels = c("single", "proximal", "middle", "distal"),
                          labels = c("Single", "Proximal", "Middle", "Distal")),
         PAS_use = factor(str_split_i(region, "_", 4), 
                          levels = c("primary", "secondary"),
                          labels = c("Primary", "Secondary"))) %>%
  group_by(PAS_use, PAS_num, freqs, permut) %>%
  summarize(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  filter(PAS_num != "Single" & PAS_use == "Secondary") %>%
  ggplot(aes(y = log2(ratio), x = PAS_num, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # facet_grid(.~PAS_use) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  geom_text(data = . %>% group_by(PAS_use, freqs, p.sig, PAS_num) %>%
              summarise(ym = max(log2(ratio))+0.2) %>%
              ungroup(),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, vjust = 0.75) +
  theme(axis.title.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.title = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "none",
        axis.line = element_line(linewidth = 0.25),
        strip.text = element_text(size = 7),
        strip.background = element_blank()) + 
  ylab(expression("log"[2]*" odds ratio"))

# paQTL overlaps


finemapped_overlaps_pas <- 
  bind_rows(sapply(c(GenomicRanges::split(polyAsite_all_sites_gr_PAS[polyAsite_all_sites_gr_PAS$testisTPM>=0.5 & 
                                                                                overlapsAny(polyAsite_all_sites_gr_PAS, utrs_inf_filtered)],
                                          ~polyA_grouping), 
                                                   list(UTR = utrs_inf_filtered)), 
                                                 function(x) cbind(data.frame(Total = sum(countOverlaps(parquet_apaQTL_v10_gr %>%
                                                                                                          as_tibble() %>%
                                                                                                          group_by(seqnames, start, width, strand) %>%
                                                                                                          summarise(pip = max(pip)) %>%
                                                                                                          ungroup() %>%
                                                                                                          filter(pip>0.2) %>%
                                                                                                          as_granges(),x[overlapsAny(x,utrs_inf_filtered)])>0),
                                                                              Non = sum(countOverlaps(parquet_apaQTL_v10_gr %>%
                                                                                                        as_tibble() %>%
                                                                                                        group_by(seqnames, start, width, strand) %>%
                                                                                                        summarise(pip = max(pip)) %>%
                                                                                                        ungroup() %>%
                                                                                                        filter(pip<=0.2) %>%
                                                                                                        as_granges(),x[overlapsAny(x,utrs_inf_filtered)])>0)),
                                                                   mclapply(split(parquet_apaQTL_v10_gr[parquet_apaQTL_v10_gr$pip>0.2], ~sample_type), 
                                                                            function(y) {
                                                                              to_ret <- data.frame(col1 = sum(countOverlaps(y,x[overlapsAny(x,utrs_inf_filtered)])>0))
                                                                              colnames(to_ret) <- y$sample_type[1]
                                                                              return(to_ret)
                                                                            },
                                                                            mc.cores = 32) %>% bind_cols()), simplify = F), .id = "type")

bind_rows(list(finemapped_overlaps_pas[1:3,c(2:3)] %>%
                 mutate(total_utr = finemapped_overlaps_pas[4,2],
                        non_utr = finemapped_overlaps_pas[4,3],
                        regions = finemapped_overlaps_pas$type[1:3]) %>%
                 rowwise() %>%
                 mutate(pval = fisher.test(matrix(c(Total,total_utr-Total,Non,non_utr-Non), nrow = 2))$p.value) %>%
                 mutate(p.sig = ifelse(pval<0.05, ifelse(pval<0.01, ifelse(pval<0.001, "***", "**"), "*"), "NS")) %>%
                 mutate(Total = fisher.test(matrix(c(Total,total_utr,Non,non_utr), nrow = 2))$estimate,
                        type = "Total") %>%
                 dplyr::select(Total, pval, type, regions, p.sig) %>%
                 dplyr::rename(percent_eqtl = Total),
               finemapped_overlaps_pas[1:3,c(49,3)] %>%
                 mutate(testis_utr = finemapped_overlaps_pas[4,49],
                        non_utr = finemapped_overlaps_pas[4,3],
                        regions = finemapped_overlaps_pas$type[1:3]) %>%
                 rowwise() %>%
                 mutate(pval = fisher.test(matrix(c(Testis,testis_utr-Testis,Non,non_utr-Non), nrow = 2))$p.value) %>%
                 mutate(p.sig = ifelse(pval<0.05, ifelse(pval<0.01, ifelse(pval<0.001, "***", "**"), "*"), "NS")) %>%
                 mutate(Testis = fisher.test(matrix(c(Testis,testis_utr,Non,non_utr), nrow = 2))$estimate,
                        type = "Testis") %>%
                 dplyr::select(Testis, pval, type, regions, p.sig) %>%
                 dplyr::rename(percent_eqtl = Testis))) %>%
  ggplot(aes(x = regions, y = log2(percent_eqtl), fill = type)) + 
  geom_col(position = position_dodge(width = 0.9)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  theme_pubclean(base_family = "Arial", base_size = 7) + 
  scale_color_manual(values = c("#00A087", "#3C5488")) + 
  scale_fill_manual(values = c("#00A087", "#3C5488")) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        axis.text = element_text(color = "black"),
        panel.grid.major.y = element_blank(),
        legend.key.size = unit(0.25, "cm"),
        strip.background = element_blank()) + 
  geom_text(aes(label = p.sig, x = regions, y = -0.2, color = type), angle = 90,
            position = position_dodge(width = 0.9), size = 2) + 
  ylab("log2 odds ratio")

# other motifs


# identification of upstream and downstream sequence elements for each polyA site

# Taking criteria from PolyaID paper

# They said:
# We next analyzed cis-regulatory elements contributing to genome-wide polyA site identification, 
# including AAUAAA and PAS variants22, UGUA, U-rich, GU/CU-rich, and G-rich motifs. 
# U-rich elements were defined as those with 5 Us in a hexamer, with a U required in the first position. 
# G-rich elements were defined as those with 5 Gs in a hexamer, with a G required in the first position. 
# GU/CU-rich hexamers contained GUGU, UGUG, GUCU, UGUC, CUGU, or UCUG. We reasoned that the vast majority 
# of motifs located >40 nt upstream or downstream

# How I want the code to ID these elements to work:
#   * Testing from the polyA signal for the UGUA and the U rich upstream
#   * Testing from the polyA site for the GU/CU rich, G rich, and downstream U-rich
#   * Use the optimal positioning from polyaid as a guide for where to search
#   * Scan from sequence, get where overlapping and then collapse
#   * Need to check for the ones where it has no identified polyA motif, and in 
#     that case needs to do the ugua and u-rich by the cleavage site instead

# Take the pas > get ~15 upstream and downstream
#   up is ugua and down is u rich
# Take the cleavage site > take the 40 bases downstream, break up based on sliding windows and look for the motifs maybe?
#   Do this on polyAdb but also all of ones from the 



# Checking for the ugua first

# take polyA signal, get the 30 bp upstream, search for ugua, mark each of them
# use the thing for the taking different transcriptome thing

# gets the upstream sequence, finds the string, gives columns a name, unnests the list column, processes the end of it



# Finding each type of motif in the region surrounding the PA peak

polyAsite_filtered_all_sites_gr

polyAsite_all_sites_gr_uRich <- 
  polyAsite_all_sites_gr %>%
  as_tibble() %>%
  mutate(ugua_seq = as.character(getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                        polyAsite_all_sites_gr %>%
                                          as_tibble() %>%
                                          mutate(start = summit-100,
                                                 end = summit+100,
                                                 width = 201) %>%
                                          as_granges())),
         ugua_pl = str_locate_all(ugua_seq, 
                                  "TTTTT.|T.TTTT|TT.TTT|TTT.TT|TTTT.T"),
         ugua_pl = lapply(ugua_pl, function(x){
           x <- as.data.frame(x)
           colnames(x) <- c("st_u", "en_u")
           if(nrow(x)==2){
             if(x[1,2]>=x[2,1]){
               x <- data.frame(st_u = x[1,1],
                               en_u = x[2,2])
             }
           }else if(nrow(x)>2){
             start_un <- c(x[1,1])
             end_un <- c()
             for(i in 2:(nrow(x))){
               if(x[i-1,2]<x[i,1]){
                 end_un <-c(end_un, x[i-1,2])
                 start_un <-c(start_un, x[i,1])
               }
             }
             end_un <- c(end_un, x[nrow(x),2])
             x <- data.frame(st_u = start_un,
                             en_u = end_un)
           }
           return(x)
         }),
         nr_ug = sapply(ugua_pl, nrow)) %>%
  unnest(cols = "ugua_pl") %>%
  mutate(start = as.integer(if_else(strand == "+",
                                    summit-101+st_u,
                                    summit-100 + (201-en_u))),
         end = as.integer(start + (en_u-st_u)),
         width = (end-start+1)) %>%
  as_granges()



polyAsite_all_sites_gr_ugua <- 
  polyAsite_all_sites_gr %>%
  as_tibble() %>%
  mutate(ugua_seq = as.character(getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                        polyAsite_all_sites_gr %>%
                                          as_tibble() %>%
                                          mutate(start = summit-100,
                                                 end = summit+100,
                                                 width = 201) %>%
                                          as_granges())),
         ugua_pl = str_locate_all(ugua_seq, 
                                  "TGTA"),
         ugua_pl = lapply(ugua_pl, function(x){
           x <- as.data.frame(x)
           colnames(x) <- c("st_u", "en_u")
           if(nrow(x)==2){
             if(x[1,2]>=x[2,1]){
               x <- data.frame(st_u = x[1,1],
                               en_u = x[2,2])
             }
           }else if(nrow(x)>2){
             start_un <- c(x[1,1])
             end_un <- c()
             for(i in 2:(nrow(x))){
               if(x[i-1,2]<x[i,1]){
                 end_un <-c(end_un, x[i-1,2])
                 start_un <-c(start_un, x[i,1])
               }
             }
             end_un <- c(end_un, x[nrow(x),2])
             x <- data.frame(st_u = start_un,
                             en_u = end_un)
           }
           return(x)
         }),
         nr_ug = sapply(ugua_pl, nrow)) %>%
  unnest(cols = "ugua_pl") %>%
  mutate(start = as.integer(if_else(strand == "+",
                                    summit-101+st_u,
                                    summit-100 + (201-en_u))),
         end = as.integer(start + (en_u-st_u)),
         width = (end-start+1)) %>%
  as_granges()


polyAsite_all_sites_gr_gRich <- 
  polyAsite_all_sites_gr %>%
  as_tibble() %>%
  mutate(ugua_seq = as.character(getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                        polyAsite_all_sites_gr %>%
                                          as_tibble() %>%
                                          mutate(start = summit-100,
                                                 end = summit+100,
                                                 width = 201) %>%
                                          as_granges())),
         ugua_pl = str_locate_all(ugua_seq, 
                                  "GGGGG.|G.GGGG|GG.GGG|GGG.GG|GGGG.G"),
         ugua_pl = lapply(ugua_pl, function(x){
           x <- as.data.frame(x)
           colnames(x) <- c("st_u", "en_u")
           if(nrow(x)==2){
             if(x[1,2]>=x[2,1]){
               x <- data.frame(st_u = x[1,1],
                               en_u = x[2,2])
             }
           }else if(nrow(x)>2){
             start_un <- c(x[1,1])
             end_un <- c()
             for(i in 2:(nrow(x))){
               if(x[i-1,2]<x[i,1]){
                 end_un <-c(end_un, x[i-1,2])
                 start_un <-c(start_un, x[i,1])
               }
             }
             end_un <- c(end_un, x[nrow(x),2])
             x <- data.frame(st_u = start_un,
                             en_u = end_un)
           }
           return(x)
         }),
         nr_ug = sapply(ugua_pl, nrow)) %>%
  unnest(cols = "ugua_pl") %>%
  mutate(start = as.integer(if_else(strand == "+",
                                    summit-101+st_u,
                                    summit-100 + (201-en_u))),
         end = as.integer(start + (en_u-st_u)),
         width = (end-start+1)) %>%
  as_granges()






polyAsite_all_sites_gr_gcu <- 
  polyAsite_all_sites_gr %>%
  as_tibble() %>%
  mutate(ugua_seq = as.character(getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                        polyAsite_all_sites_gr %>%
                                          as_tibble() %>%
                                          mutate(start = summit-100,
                                                 end = summit+100,
                                                 width = 201) %>%
                                          as_granges())),
         ugua_pl = str_locate_all(ugua_seq, 
                                  "GTGT|TGTG|GTCT|TGTC|CTGT|TCTG"),
         ugua_pl = lapply(ugua_pl, function(x){
           x <- as.data.frame(x)
           colnames(x) <- c("st_u", "en_u")
           if(nrow(x)==2){
             if(x[1,2]>=x[2,1]){
               x <- data.frame(st_u = x[1,1],
                               en_u = x[2,2])
             }
           }else if(nrow(x)>2){
             start_un <- c(x[1,1])
             end_un <- c()
             for(i in 2:(nrow(x))){
               if(x[i-1,2]<x[i,1]){
                 end_un <-c(end_un, x[i-1,2])
                 start_un <-c(start_un, x[i,1])
               }
             }
             end_un <- c(end_un, x[nrow(x),2])
             x <- data.frame(st_u = start_un,
                             en_u = end_un)
           }
           return(x)
         }),
         nr_ug = sapply(ugua_pl, nrow)) %>%
  unnest(cols = "ugua_pl") %>%
  mutate(start = as.integer(if_else(strand == "+",
                                    summit-101+st_u,
                                    summit-100 + (201-en_u))),
         end = as.integer(start + (en_u-st_u)),
         width = (end-start+1)) %>%
  as_granges()


polyAsite_all_sites_gr_extra_motifs <- 
  c(polyAsite_all_sites_gr_gRich %>% mutate(site_type2 = "gRich"),
    polyAsite_all_sites_gr_uRich %>% mutate(site_type2 = "uRich"),
    polyAsite_all_sites_gr_gcu %>% mutate(site_type2 = "gcu"),
    polyAsite_all_sites_gr_ugua %>% mutate(site_type2 = "ugua"))

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(0912843); mc.reset.stream()

snp_overlap_permut_polyA_other_motif_all_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, 
                                                                                                utrs_inf_filtered)], 
                                              split(polyAsite_all_sites_gr_extra_motifs[overlapsAny(polyAsite_all_sites_gr_extra_motifs, 
                                                                                                    utrs_all_filtered)] %>%
                                                      mutate(splitBy = paste0(polyA_grouping, "_", site_type2)),
                                                    ~splitBy), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 2)

saveRDS(snp_overlap_permut_polyA_other_motif_all_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_other_motif_all_gene.RDS")


snp_overlap_permut_polyA_other_motif_all_gene <- 
  readRDS("/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_other_motif_all_gene.RDS")




overall_snp_permut_overlap_polyA_motifs_all_gene_bp_3_new_freq %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         polyA = factor(str_split_i(region, "_", 1),
                        levels = c("Strong", "Intermediate", "Weak", "None")),
         site_type = factor(str_split_i(region, "_", 2),
                            levels = c("ugua", "uRich", "gcu", "gRich"),
                            labels = c("UGUA", "U-rich", "GU/CU-rich", "G-rich"))) %>%
  group_by(freqs, site_type, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = site_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.2) +
  geom_boxplot(linewidth = 0.2, outlier.size = 0.2) +
  # geom_boxplot(position = position_dodge(width = 0.9)) + 
  theme_pubclean(base_size = 7) + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab("log2 odds ratio") + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  geom_text(aes(label = p.sig, y = 1.25, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 3, angle = 90, show.legend = F)


overall_snp_permut_overlap_polyA_motifs_all_gene_bp_3_new_freq %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         polyA = factor(str_split_i(region, "_", 1),
                        levels = c("Strong", "Intermediate", "Weak", "None")),
         site_type = factor(str_split_i(region, "_", 2),
                            levels = c("ugua", "uRich", "gcu", "gRich"),
                            labels = c("UGUA", "U-rich", "GU/CU-rich", "G-rich"))) %>%
  group_by(freqs, site_type, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = site_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.2) +
  geom_boxplot(linewidth = 0.2, outlier.size = 0.2) +
  # geom_boxplot(position = position_dodge(width = 0.9)) + 
  theme_pubclean(base_size = 7) + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab("log2 odds ratio") + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  geom_text(aes(label = p.sig, y = 1.25, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 3, angle = 90, show.legend = F)


overall_snp_permut_overlap_polyA_motifs_all_gene_bp_3_new_freq %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         polyA = factor(str_split_i(region, "_", 1),
                        levels = c("Strong", "Intermediate", "Weak", "None")),
         site_type = factor(str_split_i(region, "_", 2),
                            levels = c("ugua", "uRich", "gcu", "gRich"),
                            labels = c("UGUA", "U-rich", "GU/CU-rich", "G-rich"))) %>%
  group_by(freqs, site_type, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = site_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) +
  geom_boxplot(position = position_dodge(width = 0.9)) +
  theme_pubclean(base_size = 25) + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.5, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab("log2 odds ratio") + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  geom_text(aes(label = p.sig, y = 0.75, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 8, angle = 90, show.legend = F)


overall_snp_permut_overlap_polyA_motifs_all_gene_bp_3_new_freq %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         polyA = factor(str_split_i(region, "_", 1),
                        levels = c("Strong", "Intermediate", "Weak", "None")),
         site_type = str_split_i(region, "_", 2)) %>%
  group_by(freqs, site_type, polyA, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = polyA, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.2) +
  geom_boxplot(linewidth = 0.2, outlier.size = 0.2) +
  # geom_boxplot(position = position_dodge(width = 0.9)) + 
  facet_wrap("site_type") +
  theme_pubclean(base_size = 7) + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab("log2 odds ratio") + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  geom_text(aes(label = p.sig, y = 1.25, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 3, angle = 90, show.legend = F)





RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(0298134); mc.reset.stream()



snp_overlap_permut_polyA_other_motif_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, 
                                                                                                utrs_inf_filtered)], 
                                              split(polyAsite_all_sites_gr_extra_motifs[overlapsAny(polyAsite_all_sites_gr_extra_motifs, 
                                                                                                             utrs_inf_filtered) & 
                                                                                          polyAsite_all_sites_gr_extra_motifs$testisTPM>=0.5
                                                                                        # & 
                                                                                        #   polyAsite_all_sites_gr_extra_motifs$TPM>=0.5
                                                                                        ],
                                                    ~site_type2), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_polyA_other_motif_inf_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_polyA_other_motif_inf_gene.RDS")


snp_overlap_permut_polyA_other_motif_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         polyA = factor(str_split_i(region, "_", 1),
                        levels = c("Strong", "Intermediate", "Weak", "None")),
         site_type = factor(str_split_i(region, "_", 1),
                            levels = c("ugua", "uRich", "gcu", "gRich"),
                            labels = c("UGUA", "U-rich", "GU/CU-rich", "G-rich"))) %>%
  group_by(freqs, site_type, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = site_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.2) +
  geom_boxplot(linewidth = 0.2, outlier.size = 0.2) +
  # geom_boxplot(position = position_dodge(width = 0.9)) + 
  # facet_wrap("site_type") +
  theme_pubclean(base_size = 7) + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab("log2 odds ratio") + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  geom_text(aes(label = p.sig, y = 1.25, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 3, angle = 90, show.legend = F)
