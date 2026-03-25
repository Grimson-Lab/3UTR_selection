############################

# generally overview


# SNP category overlaps

find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
              c(unlist(as(sapply(reg_site_list_inf,
                                 function(x) x[overlapsAny(x, utrs_inf_filtered)], simplify = F), 
                          "GRangesList")), 
                   (utrs_inf_filtered %>% 
                     mutate(region = "All SNPs")),
                   (utrs_inf_filtered %>% 
                               mutate(region = "All SNPs2")),
                   (GenomicRanges::reduce(utrs_inf_filtered_per_base[!overlapsAny(utrs_inf_filtered_per_base, reg_site_list_inf)])) %>% 
                mutate(region = "Nonoverlapping")) %>%
                as_tibble() %>%
                select(seqnames, start, end, strand, width, region) %>%
                as_granges()) %>%
  as_tibble() %>%
  distinct() %>%
  group_by(freqs_new_max, region) %>%
  dplyr::summarise(n = dplyr::n()) %>%
  pivot_wider(names_from = "region", values_from = "n") %>%
  pivot_longer(cols = c("All SNPs", "Nonoverlapping", "miRNA", "polyAsite", "rbps"), names_to = "region", values_to = "n") %>%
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
         region = factor(region, levels = c("All SNPs", "Nonoverlapping", "rbps", "miRNA", "polyAsite"), labels = c("All SNPs", "Nonoverlapping", "RBP motif", "miRNA target site", "PolyA signal"))) %>%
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

# phyloP scores of sites

phylo_reg <- sapply(c(reg_site_list_inf, list(all = utrs_inf_filtered)), 
                    function(x) phastcons_phylop_470_utrs_all_gr_per_base %>%
                      as_tibble() %>%
                      filter(overlapsAny(phastcons_phylop_470_utrs_all_gr_per_base, 
                                         x[overlapsAny(x, utrs_inf_filtered)])), 
                    simplify = F) %>%
  bind_rows(.id = "region") %>%
  mutate(region = factor(if_else(region == "miRNA", "miRNA target sites", if_else(region=="rbps", "RBP motif", if_else(region == "polyAsite", "PolyA signal", "All bases"))),
                         levels = rev(c("PolyA signal", "miRNA target sites", "RBP motif", "All bases")))) %>%
  distinct()

phylo_reg_pval <- phylo_reg %>%
  wilcox_test(phylo470 ~ region, ref.group = "All bases")

phylo_reg %>%
  dplyr::select(region, phylo470) %>%
  ggplot(aes(x = phylo470, y = region)) + 
  geom_violin(aes(color = region), show.legend = F, #draw_quantiles = c(0.25, 0.5, 0.75),
              linewidth = 0.3) + 
  geom_boxplot(width = 0.1, outliers = F, linewidth = 0.3, aes(color = region), show.legend = F) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.line = element_line(linewidth = 0.25),
        axis.title.y = element_blank()) + 
  scale_color_manual(values = rev(c("#6D0016FF", "#DC4D01FF", "#FFBF00FF", "gray"))) +
  geom_text(data = phylo_reg_pval %>%
              as_tibble() %>%
              dplyr::rename(region = group2),
            aes(x = 13, label = p.adj.signif, vjust = 0.75))
  
  


gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)]

# checking phylop scores for SNPs vs entire motif

gen_snp_cons_reg <- sapply(reg_site_list_inf, 
                           function(x) findOverlaps(gnomad_3UTR_all_combined, x[overlapsAny(x, utrs_inf_filtered)]) %>%
                             as_tibble() %>%
                             mutate(freqs = gnomad_3UTR_all_combined$freqs_new_max[queryHits],
                                    phylo470_snp = gnomad_3UTR_all_combined$phylo470[queryHits],
                                    phylo470_reg = x[overlapsAny(x, utrs_inf_filtered)]$phylo470[subjectHits],
                                    phylo_diff = phylo470_snp-phylo470_reg), 
                           simplify = F) %>%
  bind_rows(.id = "region") %>%
  mutate(region = if_else(region == "miRNA", "miRNA target sites", if_else(region=="rbps", "RBP motif", if_else(region == "polyAsite", "PolyA signal", "All SNPs"))))




# function for permutation test


# premutation tests

# infertility associated genes and reg sites

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(14734); mc.reset.stream(); snp_overlap_permut_inf_reg_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              as(sapply(reg_site_list_inf,
                                                     function(x) x[overlapsAny(x, utrs_inf_filtered)],
                                                     simplify = F), "GRangesList"), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_inf_reg_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_inf_reg_inf_gene.RDS")

list(inf = snp_overlap_permut_inf_reg_inf_gene, all = snp_overlap_permut_all_reg_inf_gene) %>%
  bind_rows(.id = "types") %>%
  filter(region == "miRNA") %>%
  mutate(ratio = log2((n_obs+1)/(n_permut+1))) %>%
  group_by(freqs) %>%
  wilcox_test(ratio ~ types) %>%
  adjust_pvalue(method = "bonferroni")


list(inf = snp_overlap_permut_inf_reg_inf_gene, all = snp_overlap_permut_all_reg_inf_gene,
     inf_all = snp_overlap_permut_inf_reg_all_gene,
     all_inf = snp_overlap_permut_all_reg_inf_gene) %>%
  bind_rows(.id = "types") %>%
  filter(region == "miRNA") %>%
  mutate(ratio = log2((n_obs+1)/(n_permut+1))) %>%
  group_by(types, freqs) %>%
  summarise(mn = mean(ratio)) %>%
  pivot_wider(names_from = "types", values_from = "mn")


list(inf = snp_overlap_permut_inf_reg_inf_gene, all = snp_overlap_permut_all_reg_inf_gene,
     inf_all = snp_overlap_permut_inf_reg_all_gene,
     all_inf = snp_overlap_permut_all_reg_inf_gene) %>%
  bind_rows(.id = "types") %>%
  filter(region == "rbps") %>%
  mutate(ratio = log2((n_obs+1)/(n_permut+1))) %>%
  group_by(types, freqs) %>%
  summarise(mn = mean(ratio)) %>%
  pivot_wider(names_from = "types", values_from = "mn")


snp_overlap_permut_inf_reg_inf_gene %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region) %>%
  mutate(pval = min(c(mean(c(ratio>1,1)),mean(c(ratio<1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length.x = unit(0, "cm"),
        axis.ticks.length.y = unit(0.125, "cm"),
        legend.key.size = unit(0.25, "cm"),
        axis.line = element_line(colour = "black", linewidth = 0.25),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black")) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(aes(label = p.sig, y = ym, group = freqs, color = freqs),
            data = . %>%
              group_by(freqs, region) %>%
              mutate(ym = max(log2(ratio))+0.2) %>%
              select(freqs, region, p.sig, ym) %>%
              distinct(),
            position = position_dodge(width = 0.9),
            size = 10/ggplot2::.pt, angle = 90, show.legend = F)







# all genes inf factors

gc(); set.seed(13982); mc.reset.stream(); snp_overlap_permut_inf_reg_all_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_all_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              reg_site_list_inf, 
                                              utrs_all_filtered_per_base, times = 999, mc.cores = 4)

saveRDS(snp_overlap_permut_inf_reg_all_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_inf_reg_all_gene.RDS")

snp_overlap_permut_inf_reg_all_gene %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region) %>%
  mutate(pval = min(c(mean(c(ratio>1,1)),mean(c(ratio<1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(linewidth = 0.3, outlier.size = 0.2) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length.x = unit(0, "cm"),
        axis.ticks.length.y = unit(0.125, "cm"),
        legend.key.size = unit(0.25, "cm"),
        axis.line = element_line(colour = "black", linewidth = 0.25),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black")) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(aes(label = p.sig, y = ym, group = freqs, color = freqs),
            data = . %>%
              group_by(freqs, region) %>%
              mutate(ym = max(log2(ratio))+0.2) %>%
              select(freqs, region, p.sig, ym) %>%
              distinct(),
            position = position_dodge(width = 0.9),
            size = 10/ggplot2::.pt, angle = 90, show.legend = F)


# inf genes all factors

set.seed(29875)
mc.reset.stream()

snp_overlap_permut_all_reg_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              as(sapply(reg_site_list,
                                                        function(x) x[overlapsAny(x, utrs_inf_filtered)],
                                                        simplify = F), "GRangesList"), 
                                              utrs_inf_filtered_per_base, times = 999, mc.cores = 12)

saveRDS(snp_overlap_permut_all_reg_inf_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_all_reg_inf_gene.RDS")


snp_overlap_permut_all_reg_inf_gene %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region) %>%
  mutate(pval = min(c(mean(c(ratio>1,1)),mean(c(ratio<1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(linewidth = 0.3, outlier.size = 0.2) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length.x = unit(0, "cm"),
        axis.ticks.length.y = unit(0.125, "cm"),
        legend.key.size = unit(0.25, "cm"),
        axis.line = element_line(colour = "black", linewidth = 0.25),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black")) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(aes(label = p.sig, y = ym, group = freqs, color = freqs),
            data = . %>%
              group_by(freqs, region) %>%
              mutate(ym = max(log2(ratio))+0.2) %>%
              select(freqs, region, p.sig, ym) %>%
              distinct(),
            position = position_dodge(width = 0.9),
            size = 10/ggplot2::.pt, angle = 90, show.legend = F)

# all genes all factors
gc()
set.seed(876435)
mc.reset.stream()

snp_overlap_permut_all_reg_all_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_all_filtered)] %>%
                                                as_tibble() %>%
                                                select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
                                                as_granges(), 
                                              reg_site_list, 
                                              utrs_all_filtered_per_base, times = 999, mc.cores = 1)
gc()

saveRDS(snp_overlap_permut_all_reg_all_gene, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_all_reg_all_gene.RDS")


snp_overlap_permut_all_reg_all_gene %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region) %>%
  mutate(pval = min(c(mean(c(ratio>1,1)),mean(c(ratio<1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(linewidth = 0.3, outlier.size = 0.2) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length.x = unit(0, "cm"),
        axis.ticks.length.y = unit(0.125, "cm"),
        legend.key.size = unit(0.25, "cm"),
        axis.line = element_line(colour = "black", linewidth = 0.25),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black")) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(aes(label = p.sig, y = ym, group = freqs, color = freqs),
            data = . %>%
              group_by(freqs, region) %>%
              mutate(ym = max(log2(ratio))+0.2) %>%
              select(freqs, region, p.sig, ym) %>%
              distinct(),
            position = position_dodge(width = 0.9),
            size = 10/ggplot2::.pt, angle = 90, show.legend = F)



# haploinsufficient genes

set.seed(24023); mc.reset.stream(); snp_overlap_permut_inf_reg_inf_gene_hap <- 
  sapply(split(utrs_inf_filtered, ~haplo)[c("haplo", "nonhaplo")],
         function(x) snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined,x)], 
                                                                 reg_site_list_inf, 
                                                                 utrs_inf_filtered_per_base[overlapsAny(utrs_inf_filtered_per_base, x)], 
                                                                 times = 999, 
                                                                 mc.cores = 10), simplify = F) %>%
  bind_rows(.id = "haplo")


saveRDS(snp_overlap_permut_inf_reg_inf_gene_hap, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_inf_reg_inf_gene_hap.RDS")

snp_overlap_permut_inf_reg_inf_gene_hap %>%
  mutate(haplo = if_else(haplo == "haplo", "Haploinsufficient", "Not haploinsufficient")) %>%
  group_by(freqs, permut, region, haplo) %>%
  summarise(n_obs = sum(n_obs),
            n_permut = sum(n_permut)) %>%
  ungroup() %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region, haplo) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(show.legend = F, position = position_dodge(width = 0.9),
               linewidth = 0.3, outlier.size = 0.2) + 
  facet_wrap("haplo") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.15, "cm"),
        axis.line = element_line(linewidth = 0.25),
        panel.grid.major.y = element_blank(), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # guides(fill=guide_legend(nrow=2,byrow=TRUE)) +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(freqs, region, p.sig, haplo) %>%
              summarise(ym = max(log2(ratio))+0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, show.legend = F, hjust = 1, vjust = 0.75)


# all genes haplo

set.seed(24023); mc.reset.stream(); snp_overlap_permut_inf_reg_all_gene_hap <- 
  sapply(split(utrs_all_filtered, ~haplo)[c("haplo", "nonhaplo")],
         function(x) snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined,x)], 
                                                                 reg_site_list_inf, 
                                                                 utrs_all_filtered_per_base[overlapsAny(utrs_all_filtered_per_base, x)], 
                                                                 times = 999, 
                                                                 mc.cores = 2), simplify = F) %>%
  bind_rows(.id = "haplo")


saveRDS(snp_overlap_permut_inf_reg_all_gene_hap, "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_inf_reg_all_gene_hap.RDS")

snp_overlap_permut_inf_reg_all_gene_hap %>%
  mutate(haplo = if_else(haplo == "haplo", "Haploinsufficient", "Not haploinsufficient")) %>%
  group_by(freqs, permut, region, haplo) %>%
  summarise(n_obs = sum(n_obs),
            n_permut = sum(n_permut)) %>%
  ungroup() %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region, haplo) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(show.legend = F, position = position_dodge(width = 0.9),
               linewidth = 0.3, outlier.size = 0.2) + 
  facet_wrap("haplo") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.15, "cm"),
        axis.line = element_line(linewidth = 0.25),
        panel.grid.major.y = element_blank(), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # guides(fill=guide_legend(nrow=2,byrow=TRUE)) +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(freqs, region, p.sig, haplo) %>%
              summarise(ym = max(log2(ratio))+0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, show.legend = F, hjust = 1, vjust = 0.75)



set.seed(19877)
mc.reset.stream()

snp_overlap_permut_all_reg_all_gene_hap <- 
  sapply(split(utrs_all_filtered, ~haplo)[c("haplo", "nonhaplo")],
         function(x) snp_permut_overlap_nonparallel_bp3_new_freq(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined,x)], 
                                                                 reg_site_list, 
                                                                 utrs_all_filtered_per_base[overlapsAny(utrs_all_filtered_per_base, x)], 
                                                                 times = 999, 
                                                                 mc.cores = 2), simplify = F) %>%
  bind_rows(.id = "haplo")

saveRDS(snp_overlap_permut_all_reg_all_gene_hap, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_all_reg_all_gene_hap.RDS")

snp_overlap_permut_all_reg_all_gene_hap %>%
  mutate(haplo = if_else(haplo == "haplo", "Haploinsufficient", "Not haploinsufficient")) %>%
  group_by(freqs, permut, region, haplo) %>%
  summarise(n_obs = sum(n_obs),
            n_permut = sum(n_permut)) %>%
  ungroup() %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region, haplo) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(show.legend = F, position = position_dodge(width = 0.9),
               linewidth = 0.3, outlier.size = 0.2) + 
  facet_wrap("haplo") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.15, "cm"),
        axis.line = element_line(linewidth = 0.25),
        panel.grid.major.y = element_blank(), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # guides(fill=guide_legend(nrow=2,byrow=TRUE)) +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(freqs, region, p.sig, haplo) %>%
              summarise(ym = max(log2(ratio))+0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, show.legend = F, hjust = 1, vjust = 0.75)



# dbSNP

set.seed(0129851234); mc.reset.stream(); snp_overlap_permut_inf_reg_inf_gene_dbsnp <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(dbSNP_utr_gr[overlapsAny(dbSNP_utr_gr, utrs_inf_filtered)] %>% mutate(freqs_new_max = freqs), 
                                              unlist(as(sapply(reg_site_list_inf, 
                                                               function(x) x[overlapsAny(x, utrs_inf_filtered)],
                                                               simplify = F), "GRangesList")), utrs_inf_filtered_per_base, times = 999, mc.cores = 5)

saveRDS(snp_overlap_permut_inf_reg_inf_gene_dbsnp, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_inf_reg_inf_gene_dbsnp.RDS")

# eqtl overlaps

inf_sets_finemapped_overlaps <- 
  bind_rows(sapply(c(sapply(reg_site_list_inf,
                            function(utrr) utrr %>%
                              # as_tibble() %>%
                              # mutate(start = start-10,
                              #        end = end+10,
                              #        width = width+20) %>%
                              as_granges(), simplify = F), 
                     list(UTR = utrs_inf_filtered)), 
                   function(x) cbind(data.frame(Total = sum(countOverlaps(parquet_eQTL_v10_gr[parquet_eQTL_v10_gr$pip>=0.2] %>%
                                                                            as_tibble() %>%
                                                                            select(-sample_type) %>%
                                                                            distinct() %>%
                                                                            as_granges(),
                                                                          x[overlapsAny(x,utrs_inf_filtered)])>0),
                                                Non = sum(countOverlaps(parquet_eQTL_v10_gr[parquet_eQTL_v10_gr$pip<0.2] %>%
                                                                          as_tibble() %>%
                                                                          select(-sample_type) %>%
                                                                          distinct() %>%
                                                                          as_granges(),
                                                                        x[overlapsAny(x,utrs_inf_filtered)])>0)),
                                     mclapply(split(parquet_eQTL_v10_gr[parquet_eQTL_v10_gr$pip>=0.1], ~sample_type), 
                                              function(y) {
                                                to_ret <- data.frame(col1 = sum(countOverlaps(y,x[overlapsAny(x,utrs_inf_filtered)])>0))
                                                colnames(to_ret) <- y$sample_type[1]
                                                return(to_ret)
                                              },
                                              mc.cores = 32) %>% bind_cols()), simplify = F), .id = "type")

inf_sets_finemapped_overlaps %>%
  # filter(type %in% c("UTR", "2_Human only")) %>%
  # mutate(type = if_else(type == "UTR", "UTR", "regs")) %>%
  pivot_longer(cols = c(colnames(inf_sets_finemapped_overlaps)[c(2,4:ncol(inf_sets_finemapped_overlaps))]), names_to = "tissue", values_to = "snps") %>%
  pivot_wider(names_from = "type", values_from = c("snps", "Non")) %>%
  pivot_longer(cols = c("snps_miRNA","snps_polyAsite","snps_rbps", "Non_miRNA","Non_polyAsite","Non_rbps"),
               names_to = c(".value", "types"), names_sep = "_") %>%
  rowwise() %>%
  filter(tissue!="Total" & !grepl("Cells", tissue)) %>%
  mutate(pval = fisher.test(matrix(c(snps,snps_UTR-snps,Non,Non_UTR-Non), nrow = 2))$p.value,
         percent_eqtl = fisher.test(matrix(c(snps,snps_UTR-snps,Non,Non_UTR-Non), nrow = 2))$estimate,
         p.sig = ifelse(pval<0.05, ifelse(pval<0.01, ifelse(pval<0.001, "***", "**"), "*"), ""),
         yl = if_else(log2(percent_eqtl)>0, log2(percent_eqtl)+0.5, 0.5),
         types = factor(types,
                        levels = c("polyAsite", "miRNA", "rbps"),
                        labels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  ggplot(aes(x = types, y = log2(percent_eqtl), fill = types)) + 
  geom_col(position = position_dodge(width = 0.9)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  theme_pubr(base_family = "Arial", base_size = 7) + 
  facet_wrap("tissue", ncol = 5)+
  # facet_grid(.~cons, scales = "free_x", space = "free_x") +
  # scale_fill_paletteer_d("ggsci::nrc_npg") +
  # scale_color_paletteer_d("ggsci::nrc_npg") +
  # scale_color_manual(values = c("#00A087", "#3C5488")) + 
  # scale_fill_manual(values = c("#00A087", "#3C5488")) + 
  scale_fill_paletteer_d("MoMAColors::Andri") +
  scale_color_paletteer_d("MoMAColors::Andri") +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        # aspect.ratio = 1,
        axis.ticks.length = unit(0, "cm"),
        axis.text = element_text(color = "black"),
        panel.grid.major.y = element_blank(),
        legend.key.size = unit(0.35, "cm"),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  geom_text(aes(label = p.sig, color = types, y = yl), angle = 90, vjust = 0.75, hjust = 1,
            position = position_dodge(width = 0.9), size = 3, show.legend = F) + 
  ylab(expression("log"[2]*" odds ratio"))
