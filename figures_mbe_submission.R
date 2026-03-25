# Making the finalized figures for first submission of the paper to MBE


#######################################################################
# Figure 1

# A is the flowchart, so don't include that for the pdf version I don't think
# B is the bar chart of the SNP frequencies
# C is the phyloP violin plot for the different groups showing 
# D is the DNP enrichment and depletion for grouped sites

library(tidyverse)
library(ggplot2)
library(ggpubr)
library(rsvg)
library(magick)
library(DiagrammeR)
library(DiagrammeRsvg)


n_snps_pa_3.1.2 <- format(round(sum(overlapsAny(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)],
                                          reg_site_list_inf$polyAsite[overlapsAny(reg_site_list_inf$polyAsite, utrs_inf_filtered)])), -3), 
                    nsmall=0, big.mark=",")
n_snps_mi_3.1.2 <- format(round(sum(overlapsAny(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)],
                                          reg_site_list_inf$miRNA[overlapsAny(reg_site_list_inf$miRNA, utrs_inf_filtered)])), -3), 
                    nsmall=0, big.mark=",")
n_snps_rb_3.1.2 <- format(round(sum(overlapsAny(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)],
                                          reg_site_list_inf$rbps[overlapsAny(reg_site_list_inf$rbps, utrs_inf_filtered)])), -3), 
                    nsmall=0, big.mark=",")


orig_snps <-  paste('gnomAD', paste0("~", format(round(528464763, -7), nsmall=0, big.mark=","), ' SNPs'), sep = '\n')


snp_diagram_1a <- DiagrammeR::grViz("digraph {
compound=true;
graph [layout = dot, rankdir = LR]

edge [arrowsize = '0.5', penwidth=0.5]

# define the global styles of the nodes. We can override these in box if we wish
node [shape = rectangle, style = filled, fillcolor = Linen, fontname=Arial, fontsize = '7', penwidth=0.5]

subgraph startReg {
        rankdir = TB
        data1 [label = '@@1', shape = cylinder, fillcolor = aliceblue]
        utr [label =  '3′UTR overlap']
        mgi [label = 'Genes with\nmouse knockout\nmale fertility\nphenotype']
        {rank=same; data1; utr; mgi;}
        edge [minlen = 1];
        data1  -> utr;
        utr -> mgi;
    }
results_pa [label= '@@2', fillcolor = 'aliceblue']
results_mi [label= '@@3', fillcolor = 'aliceblue']
results_rb [label= '@@4', fillcolor = 'aliceblue']
subgraph clusterReg {
        label='Regulatory regions\nin testis'
        fontname=Arial
        fontsize = '7'
        penwidth=0.5
        poly[label = 'PolyA\nsignals', shape = cylinder, width = 0.75, height = 0.5, penwidth=0.5]
        miR[label = 'miRNA\ntarget sites', shape = cylinder, width = 0.75, height = 0.5, penwidth=0.5]
        rbp[label = 'RBP motifs', shape = cylinder, width = 0.75, height = 0.5, penwidth=0.5]
    }

# edge definitions with the node IDs



mgi -> rbp [lhead ='clusterReg'];
poly -> results_pa [ltail ='clusterReg']
miR -> results_mi [ltail ='clusterReg']
rbp -> results_rb [ltail ='clusterReg']
}
[1]:  orig_snps2
[2]:  paste0('~', n_snps_pa_3.1.2, ' SNPs')
[3]:  paste0('~', n_snps_mi_3.1.2, ' SNPs')
[4]:  paste0('~', n_snps_rb_3.1.2, ' SNPs')

")


figure_1b <- find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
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




figure_1c <- phylo_reg %>%
  dplyr::select(region, phylo470) %>%
  ggplot(aes(x = phylo470, y = region)) + 
  geom_violin(aes(color = region), show.legend = F, draw_quantiles = c(0.25, 0.5, 0.75),
              linewidth = 0.3) + 
  geom_boxplot(aes(color = region), width = 0.1, outliers = F, linewidth = 0.3, show.legend = F) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.line = element_line(linewidth = 0.25),
        axis.title.y = element_blank()) + 
  scale_color_manual(values = rev(c("#6D0016FF", "#DC4D01FF", "#FFBF00FF", "gray"))) +
  geom_text(data = phylo_reg_pval %>%
              as_tibble() %>%
              dplyr::rename(region = group2),
            aes(x = 13.5, label = p.adj.signif, vjust = 0.75))






figure_1d <- snp_overlap_permut_inf_reg_inf_gene %>%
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
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) + 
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
            size = 7 / ggplot2::.pt, angle = 90, show.legend = F)


area_layout_figure1 <- c(area(t = 1, l = 1, b = 2, r = 3),
                         area(t = 1, l = 4, b = 3, r = 7),
                         area(t = 3, l = 1, b = 3, r = 3),
                         area(t = 4, l = 1, b = 6, r = 3),
                         area(t = 4, l = 4, b = 6, r = 7))

plot(area_layout_figure1)





patch_plot_figure1 <- free(image_ggplot(image_read(rsvg::rsvg(charToRaw(DiagrammeRsvg::export_svg(grViz(snp_diagram2$x$diagram))), width = 2000))) + 
                             labs(tag = "A") + theme(text = element_text(size = 7)), side = "btlr") +
  free(figure_1b + labs(tag = "B") + theme(legend.position = "none",
                                           axis.line.x = element_line(colour = "black", linewidth = 0.25),
                                           axis.line.y = element_line(colour = "black", linewidth = 0.25)), side = "t") + 
  cowplot::ggdraw(cowplot::get_plot_component(figure_1b + theme(legend.position = "top"), 
                                              'guide-box-top', return_all = TRUE)) + 
  free(figure_1c + theme(legend.position = "none",
                         axis.text = element_text(size = 7)) + labs(tag = "C"), side = "l") + 
  figure_1d + labs(tag = "D") + theme(legend.position = "none",
                                      axis.line.x.bottom = element_line(colour = "black", linewidth = 0.25),
                                      axis.line.y = element_line(colour = "black", linewidth = 0.25)) +
  plot_layout(design = area_layout_figure1, guides = "collect") # & theme(axis.text = element_text(color = "black"), strip.text = element_text(color = "black")) 




ggsave("output/plots_MBE_submission_final/fig1.png", 
       patch_plot_figure1,
       width = 7, height = 6)

ggsave("output/plots_MBE_submission_final/fig1.pdf", 
       patch_plot_figure1,
       width = 7, height = 6)

grViz(snp_diagram_1a$x$diagram, width = 90) %>%
  export_svg %>%
  xml2::read_xml() %>%
  xml2::write_xml("output/plots_MBE_submission_final/fig_1a.svg")



cowplot::ggdraw(cowplot::get_plot_component(figure_1b + theme(legend.position = "top"), 
                                            'guide-box-top', return_all = TRUE))


patch_plot_figure1_2 <- free(image_ggplot(image_read(rsvg::rsvg(charToRaw(DiagrammeRsvg::export_svg(grViz(snp_diagram2$x$diagram))), width = 2000))), side = "l") +
  free(figure_1b + theme(legend.position = "none"), side = "t") + 
  free(figure_1c + theme(legend.position = "none")) + 
  free(figure_1d + theme(legend.position = "none")) +
  cowplot::ggdraw(cowplot::get_plot_component(figure_1b + theme(legend.position = "top"), 
                                              'guide-box-top', return_all = TRUE)) + 
  plot_annotation(tag_levels = "A") + plot_layout(design = area_layout_figure1) # & theme(axis.text = element_text(color = "black"), strip.text = element_text(color = "black")) 



ggsave("output/plots_MBE_submission_final/fig1_2.png", 
       patch_plot_figure1_2,
       width = 7, height = 8)


ggsave("output/plots_MBE_submission_final/fig_1d.pdf",
       figure_1d,
       width = 3, height = 1.6)


ggsave("output/plots_MBE_submission_final/fig_1c.pdf",
       figure_1c,
       width = 3, height = 2)


####

# Supplemental figures for figure 1


figure_s1a <- left_join(gen_snp_cons_reg %>%
                          group_by(region, freqs) %>%
                          summarise(pval = wilcox.test(phylo_diff)$p.value,
                                    p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
                                    mean_diff = wilcox.test(phylo_diff, conf.int = T)$estimate, 
                                    CIl = wilcox.test(phylo_diff, conf.int = T)$conf.int[1],
                                    CIh = wilcox.test(phylo_diff, conf.int = T)$conf.int[2]) %>%
                          ungroup(),
                        gen_snp_cons_reg %>%
                          group_by(region) %>%
                          wilcox_test(phylo_diff~freqs, exact = F, p.adjust.method = "none", ref.group = "singleton") %>%
                          mutate(p.adj.signif = if_else(p.adj.signif == "ns", "", p.adj.signif)) %>%
                          dplyr::rename(freqs = group2)) %>%
  mutate(region = factor(region, levels = rev(c("RBP motif", "miRNA target sites", "PolyA signal"))),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton"))) %>%
  ggplot(aes(x = freqs, y = mean_diff, color = freqs)) + 
  geom_hline(yintercept = 0, linewidth = 0.2, color = "gray", linetype = "dashed") +
  # geom_violin(linewidth = 0.2) +
  facet_grid(region~., switch = "y", scales = "free_y", space = "free_y") +
  geom_pointrange(aes(ymin = CIl, ymax = CIh), position = position_dodge(width = 0.9), fatten = 0.5, linewidth = 0.2, size = 0.1) +
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  theme_pubr(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(color = "black"),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        # aspect.ratio = 1/2,
        axis.ticks.length=unit(0, "cm"),
        panel.grid.major.x = element_blank(),
        legend.title = element_blank(),
        legend.key.size = unit(0.25, "cm"),
        # strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0),
        strip.placement = "outside",
        strip.background.y = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab("SNP - regulatory region phyloP 470-way") + coord_flip() + 
  scale_x_discrete(limits = rev(c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton"))) +
  geom_text(aes(group = freqs, label = p.sig, y = 0.65),
            data = . %>%
              select(freqs, region, p.sig) %>%
              distinct(), 
            size = 7/ggplot2::.pt, position = position_dodge(width = 0.9), color = "black") +
  geom_text(aes(group = freqs, label = p.adj.signif, y = 0.5),
            data = . %>%
              select(freqs, region, p.adj.signif) %>%
              distinct(), 
            size = 7/ggplot2::.pt, position = position_dodge(width = 0.9), show.legend = F)




ggsave("output/plots_MBE_submission_final/figS1.pdf",
       figure_s1a,
       width = 4, height = 3)

# Figure S2

figure_s2a <- snp_overlap_permut_all_reg_inf_gene %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) + 
  geom_boxplot(linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        axis.line = element_line(linewidth = 0.25),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(freqs, region, p.sig) %>%
              summarise(ym = max(log2(ratio))+0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, show.legend = F) +
  guides(fill=guide_legend(nrow=2,byrow=TRUE))




figure_s2b <- snp_overlap_permut_all_reg_all_gene %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) + 
  geom_boxplot(linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        axis.line = element_line(linewidth = 0.25),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(freqs, region, p.sig) %>%
              summarise(ym = max(log2(ratio))+0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, show.legend = F) +
  guides(fill=guide_legend(nrow=2,byrow=TRUE))

figure_s2c <- snp_overlap_permut_inf_reg_all_gene %>%
  mutate(ratio = (n_obs+1)/(n_permut+1),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(freqs, region) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = region, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) + 
  geom_boxplot(linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        axis.line = element_line(linewidth = 0.25),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank()) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(freqs, region, p.sig) %>%
              summarise(ym = max(log2(ratio))+0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, show.legend = F) +
  guides(fill=guide_legend(nrow=2,byrow=TRUE))

figure_s2d <- snp_overlap_permut_all_reg_all_gene_hap %>%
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
               linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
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




figure_s2e <- snp_overlap_permut_inf_reg_inf_gene_dbsnp %>%
  # filter(freqs %in% c("rare", "singleton")) %>%
  mutate(freqs  = factor(freqs,
                         levels = c("commonAll", "commonSome", "rareAll"),
                         labels = c("Common in\nall datasets", "Common in\nsome datasets", "Rare in all\ndatasets")),
         region = factor(if_else(region == "miRNA", "miRNA target site", if_else(region=="rbps", "RBP motif", "PolyA signal")),
                         levels = c("PolyA signal", "miRNA target site", "RBP motif"))) %>%
  group_by(region, freqs, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>1,1)),mean(c(ratio<1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), color = freqs, x = region)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  geom_boxplot(linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0, 
               position = position_dodge(width = 0.9),) + 
  scale_color_paletteer_d("nationalparkcolors::Acadia") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.75),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.15, "cm"),
        axis.line = element_line(linewidth = 0.25),
        panel.grid.major.y = element_blank(),
        axis.text = element_text(color = "black"), 
        strip.text = element_text(color = "black")) + 
  ylab(expression("log"[2]*" odds ratio")) +
  # facet_grid(.~region) +
  geom_text(data = . %>%
              group_by(freqs, region, p.sig) %>%
              summarise(ym = max(log2(ratio))+0.4),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 3, angle = 90, show.legend = F) +
  guides(fill=guide_legend(nrow=2,byrow=TRUE))



area_layout_figures2 <- c(area(t = 1, l = 1, b = 3, r = 3),
                          area(t = 1, l = 4, b = 3, r = 6),
                          area(t = 4, l = 1, b = 6, r = 3),
                          area(t = 4, l = 4, b = 6, r = 6),
                          area(t = 7, l = 1, b = 9, r = 3),
                          area(t = 7, l = 4, b = 9, r = 6))

plot(area_layout_figures2)

library(tidyverse)
library(ggplot2)
library(ggpubr)

patch_plot_figures2 <- figure_s2a + labs(tag = "A") + 
  figure_s2b + labs(tag = "B") + 
  figure_s2c + labs(tag = "C") +
  figure_s2d + labs(tag = "D") +
  figure_s2e + labs(tag = "E") + 
  guide_area() + 
  plot_layout(design = area_layout_figures2, guides = "collect")


ggsave("output/plots_MBE_submission_final/figS2.png", 
       patch_plot_figures2,
       width = 7, height = 9)

ggsave("output/plots_MBE_submission_final/figS2.pdf", 
       patch_plot_figures2,
       width = 7, height = 9)





# Figure S3

figure_S3 <- inf_sets_finemapped_overlaps %>%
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


ggsave("output/plots_MBE_submission_final/figS3.pdf", 
       figure_S3,
       width = 7, height = 9)



#######################################################################

# Figure 3

# A is the schematic for the polyA, made previously so leave room
# B is the bar plot with the different SNP frequencies
# C is the depletion by type
# D is the depletion for other things
# E is the single and multiple
# F is the paQTL overlap

figure_3b <- find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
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






figure_3c <- snp_overlap_permut_polyA_stren_inf_gene %>%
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


figure_3d <- snp_overlap_permut_polyA_other_motif_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         site_type = factor(region,
                            levels = c("ugua", "uRich", "gcu", "gRich"),
                            labels = c("UGUA", "U-rich", "GU/CU-rich", "G-rich"))) %>%
  group_by(freqs, site_type, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = site_type, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.5, "cm"),
        panel.grid.major.y = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio")) +
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  geom_text(data = . %>% group_by(freqs, site_type, p.sig) %>%
              summarise(ym = max(log2(ratio))+0.2) %>%
              ungroup(),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, show.legend = F, hjust = 1, vjust = 0.75)





figure_3e <- snp_overlap_permut_polyA_stren_num_usage_dist_together_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), 
                        labels = c("Common (MAF > 5%)", "Low frequency (1% < MAF < 5%)", "Rare (MAF < 1%)", "Singleton")),
         PAS_type = factor(str_split_i(region, "_", 1), 
                           levels = c("Strong", "Intermediate", "Weak")),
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






area_layout_figure3 <- c(area(t = 1, l = 1, b = 3, r = 3),
                         area(t = 1, l = 4, b = 3, r = 5),
                         area(t = 1, l = 6, b = 3, r = 7),
                         area(t = 4, l = 1, b = 6, r = 4),
                         area(t = 4, l = 5, b = 6, r = 7))

plot(area_layout_figure3)

patch_plot_figure3 <- free(plot_spacer(), side = "t") +
  free(figure_3b + labs(tag = "B") + theme(legend.position = "none"), side = "rtlb") + 
  free(figure_3c + labs(tag = "C") + theme(legend.position = "none"), side = "t") +
  free((figure_3d + labs(tag = "D") + theme(legend.position = "none")), side = "l") +
  figure_3e + labs(tag = "E") + theme(legend.position = "none") +
  plot_layout(design = area_layout_figure3) # & theme(axis.text = element_text(color = "black"), strip.text = element_text(color = "black")) 


ggsave("output/plots_MBE_submission_final/fig3.png", 
       patch_plot_figure3,
       width = 7, height = 6)

ggsave("output/plots_MBE_submission_final/fig3.pdf", 
       patch_plot_figure3,
       width = 7, height = 6)

ggsave("output/plots_MBE_submission_final/fig_3c.pdf",
       figure_3c,
       width = 3, height = 1.6)
ggsave("output/plots_MBE_submission_final/fig_3d.pdf",
       figure_3d,
       width = 4, height = 1.6)
ggsave("output/plots_MBE_submission_final/fig_3e.pdf",
       figure_3e,
       width = 3, height = 1.6)


## 

# Figure S6


figure_S6a <- bind_rows(list(finemapped_overlaps_pas[1:3,c(2:3)] %>%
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
  mutate(percent_eqtl = if_else(is.infinite(percent_eqtl), 2^3.5, percent_eqtl),
         regions = factor(regions,
                          levels = c("Strong", "Intermediate", "Weak"),
                          labels = c("Strong", "Intermediate", "Weak"))) %>%
  ggplot(aes(x = regions, y = log2(percent_eqtl), fill = type)) + 
  geom_col(position = position_dodge(width = 0.9)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  theme_pubr(base_family = "Arial", base_size = 7) + 
  # facet_grid(.~cons) +
  # scale_fill_paletteer_d("ggsci::nrc_npg") +
  # scale_color_paletteer_d("ggsci::nrc_npg") +
  scale_color_manual(values = c("#00A087", "#3C5488")) + 
  scale_fill_manual(values = c("#00A087", "#3C5488")) + 
  geom_line(aes(x = xx, y = yy, color = type), 
            data = data.frame(type = c("Testis", "Testis", "Total", "Total"),
                              xx = "Intermediate", 
                              yy = c(3.5, 3.7, 3.5, 3.7)), 
            arrow = arrow(length = unit(0.15, "cm"),
                          type = "closed"),
            position = position_dodge(width = 0.9),
            lineend = "butt",
            linewidth = 1,
            show.legend = F) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        # aspect.ratio = 1,
        axis.ticks.length = unit(0, "cm"),
        axis.text = element_text(color = "black"),
        panel.grid.major.y = element_blank(),
        legend.key.size = unit(0.25, "cm"),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  geom_text(aes(label = p.sig, x = regions, y = 3.9, color = type), angle = 90,
            position = position_dodge(width = 0.9), size = 7/ggplot2::.pt) + 
  ylab(expression("log"[2]*" odds ratio"))



figure_S6b <- snp_overlap_permut_polyA_stren_num_inf_gene %>%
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


figure_S6c <- snp_overlap_permut_polyA_stren_num_usage_inf_gene %>%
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



area_layout_figures6 <- c(area(t = 1, l = 1, b = 3, r = 2),
                          area(t = 1, l = 3, b = 3, r = 6),
                          area(t = 4, l = 1, b = 6, r = 4))

plot(area_layout_figures6)

patch_plot_figures6 <- figure_S6a + labs(tag = "A") + 
  figure_S6b + labs(tag = "B") +
  figure_S6c + labs(tag = "C") +
  plot_layout(design = area_layout_figures6) # & theme(axis.text = element_text(color = "black"), strip.text = element_text(color = "black")) 


ggsave("output/plots_MBE_submission_final/figS6.png", 
       patch_plot_figures6,
       width = 7, height = 6)

ggsave("output/plots_MBE_submission_final/figS6.pdf", 
       patch_plot_figures6,
       width = 7, height = 6)




#######################################################################

# Figure 4

figure_4a <- find_overlaps(gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)], 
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

figure_4b <- snp_overlap_permut_rbp_cons_inf_gene %>%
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


figure_4c <- list(`All\nnonconserved` = insightGetPvals2("/workdir/infertility_variant_analysis/insight2_tests/final/inf_3utr_noncons_bases"),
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
                                         if_else(ll_dif2<5.41, "**", "***")))),
         reg_type = factor(reg_type,
                           levels = c("All\nnonconserved", "Nonconserved\nRBP motifs", "Nonconserved\nall RBP motifs"))) %>%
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






figure_4f <- mutate(enriched_rbp_bp_all %>%
                      filter(p.adjust<0.05), qscore = -log(p.adjust, base=10)) |> 
  barplot(x="Count") + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.key.width = unit(0.75, "cm"),
        legend.key.height = unit(0.25, "cm"),
        axis.line = element_line(linewidth = 0.25))



area_layout_figure4 <- c(area(t = 1, l = 1, b = 3, r = 3),
                         area(t = 1, l = 1, b = 1, r = 3),
                         area(t = 1, l = 4, b = 3, r = 6),
                         area(t = 4, l = 1, b = 6, r = 3),
                         area(t = 4, l = 4, b = 6, r = 6))

plot(area_layout_figure4)

patch_plot_figure4 <- figure_4a + labs(tag = "A") + theme(legend.position = "none") + 
  cowplot::ggdraw(cowplot::get_plot_component(figure_4a + theme(legend.position = "top"), 
                                              'guide-box-top', return_all = TRUE)) +
  free(figure_4b + labs(tag = "B") + theme(legend.position = "none"), side = "t") + 
  free(figure_4c + labs(tag = "C") + theme(panel.grid.major.y = element_blank(), axis.ticks.length = unit(0, "cm")), side = "t") +
  free(figure_4f + labs(tag = "D"), side = "l") + 
  # figure_4d + labs(tag = "E") + 
  plot_layout(design = area_layout_figure4)

ggsave("output/plots_MBE_submission_final/fig4.png", 
       patch_plot_figure4,
       width = 7, height = 6,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/fig4.pdf", 
       patch_plot_figure4,
       width = 7, height = 6)


ggsave("output/plots_MBE_submission_final/fig_4b.pdf",
       figure_4b,
       width = 2.2, height = 2.2)



# Figure S7

figure_S7 <- snp_overlap_permut_rbp_cons_ind_inf_gene %>%
  mutate(consGroup = str_split_i(region, "_", 2),
         rbp_name = str_split_i(region, "_", 1)) %>%
  as_tibble() %>%
  group_by(freqs, consGroup, rbp_name, permut) %>%
  dplyr::summarise(n_permut = sum(n_permut, na.rm = T),
                   n_obs = sum(n_obs, na.rm = T)) %>%
  mutate(ratio = (n_obs+1)/(n_permut+1)) %>%
  summarise(pval = min(mean(ratio<=1), mean(ratio>=1)),
            p.sig = if_else(pval<0.05, 
                            if_else(pval<0.01, 
                                    if_else(pval<0.001,
                                            "***",
                                            "**"),
                                    "*"),
                            "NS"),
            mean_rat = mean(ratio)) %>%
  ungroup() %>% 
  group_by(rbp_name)%>%
  mutate(has_cons = "cons" %in% consGroup) %>%
  filter(has_cons == TRUE) %>%
  mutate(rbp_val = unique(mean_rat[freqs == "common" & consGroup == "noncons"])) %>%
  ungroup() %>%
  mutate(rbp_name = fct_reorder(rbp_name, rbp_val),
         freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         consGroup = factor(consGroup,
                            levels = rev(c("noncons", "cons")),
                            labels = rev(c("Nonconserved", "Conserved")))) %>%
  ggplot(aes(x = rbp_name, y = freqs, color = log2(mean_rat))) + 
  facet_grid(consGroup~.) + 
  scale_color_gradient2(high = "red", low = "blue") +
  geom_point(aes(size = p.sig)) + 
  scale_size_discrete(range = c(0.25,2)) +
  theme_pubclean(flip = T, base_size = 7, base_family = "Arial") + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  labs(color = "Median log2 odds ratio") + 
  theme(panel.grid.major.x = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        strip.background = element_blank(),
        strip.text.y.right = element_text(angle = 0))

ggsave("output/plots_MBE_submission_final/figS7.png", 
       figure_S7,
       width = 7, height = 4,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/figS7.pdf", 
       figure_S7,
       width = 7, height = 4)


#######################################################################

# Figure 5

figure_5a <- miRNA_overlap_counts %>%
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






figure_5b <- snp_overlap_permut_miRNA_cons_inf_gene %>%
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


figure_5c <- snp_overlap_permut_miRNA_cons_ind_fam_inf_gene_info %>%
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





figure_5d <- snp_overlap_permut_miRNA_cons_site_type_inf_gene %>%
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




area_layout_figure5 <- c(area(t = 1, l = 1, b = 3, r = 2),
                         area(t = 1, l = 3, b = 3, r = 6),
                         area(t = 4, l = 1, b = 6, r = 2),
                         area(t = 4, l = 3, b = 6, r = 6),
                         area(t = 7, l = 1, b = 7, r = 6))


patch_plot_figure5 <- free(figure_5a + labs(tag = "A") + theme(legend.position = "none", plot.margin = margin(l = -15, unit='cm')), side = "bt") +
  free(figure_5b + labs(tag = "B") + theme(legend.position = "none"), side = "t") + 
  free(figure_5c + labs(tag = "C") + theme(legend.position = "none", panel.grid.major.y = element_blank(), axis.ticks.length = unit(0, "cm")), side = "l") +
  figure_5d + labs(tag = "D") + theme(legend.position = "none", panel.grid.major.y = element_blank(), axis.ticks.length = unit(0, "cm")) +
  cowplot::ggdraw(cowplot::get_plot_component(figure_1b + theme(legend.position = "top"), 
                                              'guide-box-top', return_all = TRUE)) +
  plot_layout(design = area_layout_figure5, guides = "collect")

ggsave("output/plots_MBE_submission_final/fig5.png", 
       patch_plot_figure5,
       width = 7, height = 7,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/fig5.pdf", 
       patch_plot_figure5,
       width = 7, height = 7)




ggsave("output/plots_MBE_submission_final/fig_5b.pdf",
       figure_5b + theme(legend.position = "none"),
       width = 5, height = 2)


ggsave("output/plots_MBE_submission_final/fig_5c.pdf",
       figure_5c + theme(legend.position = "none"),
       width = 2.2, height = 2)

ggsave("output/plots_MBE_submission_final/fig_5d.pdf",
       figure_5d + theme(legend.position = "none"),
       width = 6, height = 2)






#################################################################################################################################################


figure_s8 <- snp_overlap_permut_miRNA_cons_ind_fam_inf_gene_info %>%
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


ggsave("output/plots_MBE_submission_final/figure_s8.png", 
       figure_s8,
       width = 7, height = 3,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/figure_s8.pdf", 
       figure_s8,
       width = 7, height = 3)





#######################################################################

# Figure 6

figure_6a <- snp_overlap_permut_miRNA_consTarg_inf_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         famCons = factor(str_split_i(region, "_", 1),
                          levels = c(2,1,0, -1),
                          labels = c("Broadly\nconserved", "Conserved", "Poorly\nconserved", "Unconfidently annotated")),
         targCons = str_split_i(region, "_", 2),
         targCons = factor(targCons,
                           levels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Species specific", "Nontarget"),
                           labels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Human only", "Nontarget")),
         isHuman = str_split_i(region, "_", 3)) %>%
  filter(targCons!= "Nontarget" & targCons != "Ambiguous" & !(famCons == "Poorly\nconserved" & targCons == "Widely conserved")  & 
           !(famCons == "Poorly\nconserved" & targCons == "Mammalian conserved") & isHuman == "TRUE") %>%
  group_by(freqs, famCons, targCons, isHuman, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), x = famCons, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.3, outlier.size = 0.2) + 
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.2) + 
  facet_wrap("targCons") +
  # facet_grid(isHuman~targCons) +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.15, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(targCons, freqs, famCons, p.sig) %>%
              summarise(ym = max(log2(ratio)) + 0.5),
            aes(label = p.sig, y = ym, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 270, hjust = 1, vjust = 0.75, show.legend = F) 

figure_6b <- list(`Broadly conserved\nmiRNA` = insightGetPvals("/workdir/infertility_variant_analysis/insight2_tests/final/all_3utr_all_miRNA_deeply_human_only"),
                  `Broadly conserved\nmiRNA±50bp` = insightGetPvals("/workdir/infertility_variant_analysis/insight2_tests/final/all_3utr_all_miRNA_deeply_human_only_100bp"),
                  # `Conserved\nmiRNA` = insightGetPvals2("/workdir/infertility_variant_analysis/insight2_tests/final/all_3utr_all_miRNA_cons_human_only"),
                  `Poorly conserved\nmiRNA` = insightGetPvals("/workdir/infertility_variant_analysis/insight2_tests/final/all_3utr_all_miRNA_poorly_human_only"),
                  `Human-only\n3′UTRs` = insightGetPvals("/workdir/infertility_variant_analysis/insight2_tests/final/deeply_human_only_utrs_all")) %>%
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
                      levels = c("Rho", "Dp", "Pw"))) %>%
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
        axis.text.x = element_text(angle = 90),
        axis.line = element_line(linewidth = 0.25)) + 
  geom_text(aes(y = Model+Errs+0.3), show.legend = F, position = position_dodge(width = 0.9), size = 7/ggplot2::.pt)

figure_6c <- snp_ancest_overlap_permut_miRNA_consTarg_all_gene %>%
  mutate(ancest = if_else(freqs %in% c("derived_singleton", "derived_rare", "derived_low-frequency", "derived_common"), "Ancestral is minor", "Derived is minor"),
         # freqs = if_else(freqs == "derived_low-frequency", "derived_rare",
         #                 if_else(freqs == "low-freq", "rare", freqs)),
         freqs = factor(freqs, levels = c("derived_singleton", "derived_rare", "derived_low-frequency", "derived_common", "common", "low-freq", "rare", "singleton"), 
                        labels = c("Singleton", "Rare", "Low frequency", "Common", "Common", "Low frequency", "Rare", "Singleton")),
         famCons = str_split_i(region, "_", 1),
         targCons = str_split_i(region, "_", 2),
         targCons = factor(targCons,
                           levels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Species specific", "Nontarget"),
                           labels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Human only", "Nontarget")),
         isHuman = str_split_i(region, "_", 3)) %>%
  filter(famCons!="-1" & targCons== "Human only" & famCons == 2 & isHuman == "TRUE") %>%
  group_by(freqs, famCons, ancest, targCons, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1)))),
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         ymax = 1 + max(log2(ratio))) %>%
  ungroup() %>%
  ggplot(aes(y = log2(ratio), x = ancest, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.2) + 
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.2) + 
  # facet_wrap("targCons") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.5, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              select(p.sig, ymax, ancest, freqs) %>%
              distinct(),
            aes(label = p.sig, y = ymax, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, vjust = 0.75, show.legend = F) 


figure_6d <- enriched_coexpr %>%
  barplot(x = "Count", showCategory = 10) +
  theme_pubr(base_size = 6, base_family = "Arial") + 
  theme(legend.key.size = unit(0.25, "cm"))


figure_6e <- bind_rows(list(snp_eqtl_overlaps_miRNA_cons_finemapped[1:30,c(2:3)] %>%
                              mutate(total_utr = snp_eqtl_overlaps_miRNA_cons_finemapped[31,2],
                                     non_utr = snp_eqtl_overlaps_miRNA_cons_finemapped[31,3],
                                     regions = snp_eqtl_overlaps_miRNA_cons_finemapped$type[1:30]) %>%
                              rowwise() %>%
                              mutate(pval = fisher.test(matrix(c(Total,total_utr-Total,Non,non_utr-Non), nrow = 2))$p.value) %>%
                              mutate(p.sig = ifelse(pval<0.05, ifelse(pval<0.01, ifelse(pval<0.001, "***", "**"), "*"), "")) %>%
                              mutate(Total = fisher.test(matrix(c(Total,total_utr,Non,non_utr), nrow = 2))$estimate,
                                     type = "Total") %>%
                              dplyr::select(Total, pval, type, regions, p.sig) %>%
                              dplyr::rename(percent_eqtl = Total),
                            snp_eqtl_overlaps_miRNA_cons_finemapped[1:30,c(49,3)] %>%
                              mutate(testis_utr = snp_eqtl_overlaps_miRNA_cons_finemapped[31,49],
                                     non_utr = snp_eqtl_overlaps_miRNA_cons_finemapped[31,3],
                                     regions = snp_eqtl_overlaps_miRNA_cons_finemapped$type[1:30]) %>%
                              rowwise() %>%
                              mutate(pval = fisher.test(matrix(c(Testis,testis_utr-Testis,Non,non_utr-Non), nrow = 2))$p.value) %>%
                              mutate(p.sig = ifelse(pval<0.05, ifelse(pval<0.01, ifelse(pval<0.001, "***", "**"), "*"), "")) %>%
                              mutate(Testis = fisher.test(matrix(c(Testis,testis_utr,Non,non_utr), nrow = 2))$estimate,
                                     type = "Testis") %>%
                              dplyr::select(Testis, pval, type, regions, p.sig) %>%
                              dplyr::rename(percent_eqtl = Testis))) %>%
  # mutate(regions = if_else(regions == "conserved", "miRNA, conserved", if_else(regions == "nonconserved", "miRNA, nonconserved", if_else(regions=="miRNAs", "RNA binding protein", "PolyA signal")))) %>%
  mutate(cons = str_split_i(regions,"_",2),
         fam_cons = factor(str_split_i(regions,"_",1),
                           levels = 2:0,
                           labels = c("Broadly conserved", "Conserved", "Poorly conserved")),
         isHum = str_split_i(regions,"_",3)) %>%
  filter(fam_cons != "-1" & !(fam_cons=="Poorly conserved" & cons == "Widely conserved") & !(fam_cons=="Poorly conserved" & cons == "Mammalian conserved") & 
           type != "Testis" & !(cons %in% c("Ambiguous", "Nontarget")) & isHum == "TRUE") %>%
  mutate(cons = factor(cons,
                       levels = c("Species specific", "Primate conserved", "Mammalian conserved", "Widely conserved"))) %>%
  ggplot(aes(fill = fam_cons, y = log2(percent_eqtl), x = cons)) + 
  geom_col(position = position_dodge(width = 0.9)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  theme_pubr(base_family = "Arial", base_size = 7) + 
  # facet_grid(.~cons, scales = "free_x", space = "free_x") +
  # scale_fill_paletteer_d("ggsci::nrc_npg") +
  # scale_color_paletteer_d("ggsci::nrc_npg") +
  # scale_color_manual(values = c("#00A087", "#3C5488")) + 
  # scale_fill_manual(values = c("#00A087", "#3C5488")) + 
  scale_fill_paletteer_d("MoMAColors::Andri") +
  scale_color_paletteer_d("MoMAColors::Andri") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        # aspect.ratio = 1,
        axis.ticks.length = unit(0, "cm"),
        axis.text = element_text(color = "black"),
        panel.grid.major.y = element_blank(),
        legend.key.size = unit(0.25, "cm"),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  geom_text(aes(label = p.sig, color = fam_cons, y = log2(percent_eqtl) + 0.4), angle = 90,
            position = position_dodge(width = 0.9), size = 7/ggplot2::.pt) + 
  ylab(expression("log"[2]*" odds ratio"))







area_layout_figure6 <- c(area(t = 1, l = 1, b = 3, r = 4),
                         area(t = 1, l = 5, b = 3, r = 6),
                         area(t = 4, l = 1, b = 5, r = 2),
                         area(t = 4, l = 3, b = 5, r = 4),
                         area(t = 4, l = 5, b = 5, r = 6),
                         area(t = 6, l = 1, b = 6, r = 6),
                         area(t = 7, l = 1, b = 7, r = 6))


patch_plot_figure6 <- free(figure_6a + labs(tag = "A") + theme(legend.position = "none", plot.margin = margin(l = -15, unit='cm')), side = "bt") +
  free(figure_6b + labs(tag = "B"), side = "t") + 
  free(figure_6c + labs(tag = "C") + theme(legend.position = "none", panel.grid.major.y = element_blank(), axis.ticks.length = unit(0, "cm")), side = "l") +
  free(figure_6d + labs(tag = "D") + theme(panel.grid.major.y = element_blank(), axis.ticks.length = unit(0, "cm")), side = "b") +
  figure_6e + labs(tag = "D") + theme(panel.grid.major.y = element_blank(), axis.ticks.length = unit(0, "cm")) +
  cowplot::ggdraw(cowplot::get_plot_component(figure_1b + theme(legend.position = "top"), 
                                              'guide-box-top', return_all = TRUE)) +
  guide_area() +
  plot_layout(design = area_layout_figure6, guides = "collect")

ggsave("output/plots_MBE_submission_final/fig6.png", 
       patch_plot_figure6,
       width = 7, height = 7,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/fig6.pdf", 
       patch_plot_figure6,
       width = 7, height = 7)

ggsave("output/plots_MBE_submission_final/fig_6a.pdf",
       figure_6a + theme(legend.position = "none",
                         strip.text = element_text(size = 7)),
       width = 5.5, height = 3.2)



######

# Supplemental for figure 

# Figure S9

figure_s9a <- snp_overlap_permut_all_miRNA_consTarg_all_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         famCons = factor(str_split_i(region, "_", 1),
                          levels = c(2,1,0, -1),
                          labels = c("Broadly\nconserved", "Conserved", "Poorly\nconserved", "Unconfidently annotated")),
         targCons = str_split_i(region, "_", 2),
         targCons = factor(targCons,
                           levels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Species specific", "Nontarget"),
                           labels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Human only", "Nontarget")),
         isHuman = str_split_i(region, "_", 3)) %>%
  filter(famCons!="-1" & targCons== "Human only" & isHuman == "TRUE") %>%
  group_by(freqs, famCons, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         ymax = 0.2 + max(log2(ratio))) %>%
  ggplot(aes(y = log2(ratio), x = famCons, color = freqs)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) + 
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0, show.legend = F) + 
  # facet_wrap("targCons") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.5, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(aes(label = p.sig, y = ymax, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, show.legend = F) 


figure_s9a2 <- snp_overlap_permut_all_miRNA_consTarg_all_gene %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton")),
         famCons = factor(str_split_i(region, "_", 1),
                          levels = c(2,1,0, -1),
                          labels = c("Broadly\nconserved", "Conserved", "Poorly\nconserved", "Unconfidently annotated")),
         targCons = str_split_i(region, "_", 2),
         targCons = factor(targCons,
                           levels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Species specific", "Nontarget"),
                           labels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Human only", "Nontarget")),
         isHuman = str_split_i(region, "_", 3)) %>%
  filter(famCons!="-1" & targCons== "Primate conserved" & isHuman == "TRUE") %>%
  group_by(freqs, famCons, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         ymax = 0.2 + max(log2(ratio))) %>%
  ggplot(aes(y = log2(ratio), x = famCons, color = freqs), show.legend = F) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) + 
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  # facet_wrap("targCons") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.5, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(aes(label = p.sig, y = ymax, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, show.legend = F) 


figure_s9b <- overall_snp_permut_overlap_miRNA_grouped_cons_targ_mouse_dbSNP_common_bp_3_new_freq %>%
  mutate(famCons = factor(str_split_i(region, "_", 1),
                          levels = 2:-1,
                          labels = c("Broadly conserved", "Conserved", "Poorly conserved", "Other")),
         targCons = factor(str_split_i(region, "_", 2),
                           levels = c("Widely conserved", "Mammalian conserved", "Rodent conserved", "Mouse only", "Ambiguous", "Not mouse"),
                           labels = c("Widely\nconserved", "Mammalian\nconserved", "Rodent\nconserved", "Mouse\nonly", "Ambiguous", "Not mouse"))) %>%
  filter(famCons!="Other" & targCons!="Ambiguous" & targCons!= "Not mouse" & !(famCons == "Poorly conserved" & targCons == "Widely\nconserved")) %>%
  group_by(famCons, targCons, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", "")))) %>%
  ggplot(aes(y = log2(ratio), color = famCons, x = targCons)) + 
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) + 
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) + 
  theme_pubr(base_size = 7, base_family = "Arial") + 
  # coord_flip() + 
  # facet_grid(freqs~.) +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        # axis.text.x = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.key.size = unit(0.15, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  ylab(expression("log"[2]*" odds ratio")) + 
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("MoMAColors::Andri") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              group_by(famCons, targCons, p.sig) %>%
              summarise(ym = max(log2(ratio))+1),
            aes(label = p.sig, y = 2, group = famCons),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, show.legend = F) 

figure_s9c <- snp_overlap_permut_all_miRNA_per_consTarg_all_gene_info %>%
  filter(famCons== "2" & targCons %in% c("Human only") & isHuman == "TRUE") %>%
  group_by(freqs, targCons, miR_family, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1),
            n_obs = sum(n_obs),
            n_permut = sum(n_permut)) %>%
  # filter(n_obs>0) %>%
  summarise(med_ratio = mean(log2(ratio)),
            pval = min(mean(c(ratio>=1,1)), mean(c(ratio<=1,1)))) %>%
  ungroup() %>%
  group_by(miR_family) %>%
  mutate(med_rat_com = med_ratio[freqs == "common" & targCons == "Human only"]) %>%
  ungroup() %>%
  mutate(miR_family = fct_reorder(miR_family, med_rat_com, .desc = T)) %>%
  mutate(freqs = factor(freqs, levels = c("common", "low-freq", "rare", "singleton"), labels = c("Common", "Low frequency", "Rare", "Singleton"))) %>%
  ggplot(aes(y = freqs, x = miR_family, color = med_ratio, size = -log10(pval))) + 
  geom_point() + 
  # facet_grid(.~consLev2, space = "free_y", scales = "free_y") + 
  theme_pubclean(base_size = 7, base_family = "Arial") + 
  scale_color_gradient2(high = "red", low = "blue") +
  # scale_color_gradientn(colors = c("darkblue", "blue", "white", "red", "darkred"), values = rescale(c(-2.2, -2.2/2, 0, 0.75, 1.5))) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        strip.background = element_blank(),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text.y.right = element_text(angle = 0),
        legend.ticks.length = unit(0.125, "cm")) +
  labs(color = "median log2 odds ratio") + 
  scale_size_binned(breaks = c(1.3,2,3,4), range = c(0.1,2))


area_layout_figures9 <- c(area(t = 1, l = 1, b = 3, r = 2),
                          area(t = 1, l = 3, b = 3, r = 4),
                          area(t = 1, l = 5, b = 3, r = 6),
                          area(t = 4, l = 1, b = 7, r = 6))


patch_plot_figures9 <- figure_s9a + labs(tag = "A") +
  figure_s9a2 + labs(tag = "B") +
  figure_s9b + labs(tag = "C") + 
  free(figure_s9c + labs(tag = "D"), side = "l") +
  plot_layout(design = area_layout_figures9)

ggsave("output/plots_MBE_submission_final/figS9.png", 
       patch_plot_figures9,
       width = 7, height = 7,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/figS9.pdf", 
       patch_plot_figures9,
       width = 8.5, height = 7)





# Figure S10

figure_s10a <- snp_ancest_overlap_permut_miRNA_consTarg_all_gene_mismatch_seed %>%
  mutate(#freqs = if_else(freqs == "derived_low-frequency", "derived_rare",
    # if_else(freqs == "low-freq", "rare", freqs)),
    freqs = factor(freqs, levels = c("derived_singleton", "derived_rare", "derived_low-frequency", "derived_common", "common", "low-freq", "rare", "singleton"),
                   labels = c("Derived singleton", "Derived rare", "Derived low-frequency", "Derived common", "Common", "Low frequency", "Rare", "Singleton")),
    humTarg = if_else(str_split_i(region, "_", 2)=="TRUE", TRUE, FALSE),
    targCons = str_split_i(region, "_", 1)) %>%
  # filter(targCons== "Human only") %>%
  # filter(targCons!="Ambiguous") %>%
  group_by(freqs, targCons, humTarg, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         ymax = 0.2 + max(log2(ratio))) %>%
  filter(humTarg == T & targCons == "Species specific") %>%
  ggplot(aes(y = log2(ratio), x = humTarg, color = freqs)) +
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) +
  # facet_wrap("targCons", scales = "free_y") +
  # facet_grid(seedMatch ~ targCons) +
  theme_pubr(base_size = 7, base_family = "Arial") +
  # coord_flip() +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.text.x = element_blank(),
        axis.line = element_line(linewidth = 0.25)) +
  ylab(expression("log"[2]*" odds ratio")) +
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              select(p.sig, ymax, humTarg, freqs) %>%
              distinct(),
            aes(label = p.sig, y = ymax, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, show.legend = F)


figure_s10b <- snp_ancest_overlap_permut_miRNA_consTarg_all_gene_coexpr_mismatch_seed %>%
  mutate(#freqs = if_else(freqs == "derived_low-frequency", "derived_rare",
    # if_else(freqs == "low-freq", "rare", freqs)),
    freqs = factor(freqs, levels = c("derived_singleton", "derived_rare", "derived_low-frequency", "derived_common", "common", "low-freq", "rare", "singleton"),
                   labels = c("Derived singleton", "Derived rare", "Derived low-frequency", "Derived common", "Common", "Low frequency", "Rare", "Singleton")),
    humTarg = if_else(str_split_i(region, "_", 2)=="TRUE", TRUE, FALSE),
    targCons = str_split_i(region, "_", 1)) %>%
  # filter(targCons== "Human only") %>%
  # filter(targCons!="Ambiguous") %>%
  group_by(freqs, targCons, humTarg, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         ymax = 0.2 + max(log2(ratio))) %>%
  filter(humTarg == T & targCons == "Species specific") %>%
  ggplot(aes(y = log2(ratio), x = humTarg, color = freqs)) +
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) +
  # facet_grid(seedMatch ~ targCons) +
  theme_pubr(base_size = 7, base_family = "Arial") +
  # coord_flip() +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.text.x = element_blank(),
        axis.line = element_line(linewidth = 0.25)) +
  ylab(expression("log"[2]*" odds ratio")) +
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              select(p.sig, ymax, humTarg, freqs) %>%
              distinct(),
            aes(label = p.sig, y = ymax, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, vjust = 0.75, angle = 90, hjust = 1, show.legend = F)

figure_s10c <- snp_ancest_overlap_permut_miRNA_consTarg_all_gene_coexpr_mismatch_seed %>%
  mutate(#freqs = if_else(freqs == "derived_low-frequency", "derived_rare",
    # if_else(freqs == "low-freq", "rare", freqs)),
    freqs = factor(freqs, levels = c("derived_singleton", "derived_rare", "derived_low-frequency", "derived_common", "common", "low-freq", "rare", "singleton"),
                   labels = c("Derived singleton", "Derived rare", "Derived low-frequency", "Derived common", "Common", "Low frequency", "Rare", "Singleton")),
    humTarg = if_else(str_split_i(region, "_", 2)=="TRUE", TRUE, FALSE),
    targCons = str_split_i(region, "_", 1)) %>%
  # filter(targCons== "Human only") %>%
  # filter(targCons!="Ambiguous") %>%
  group_by(freqs, targCons, humTarg, permut) %>%
  summarise(ratio = (sum(n_obs)+1)/(sum(n_permut)+1)) %>%
  mutate(pval = min(c(mean(c(ratio>=1,1)),mean(c(ratio<=1,1))))*2,
         p.sig = if_else(pval<0.001, "***", if_else(pval<0.01, "**", if_else(pval<0.05, "*", ""))),
         ymax = 0.5 + max(log2(ratio))) %>%
  filter(humTarg == F & targCons == "Primate conserved") %>%
  ggplot(aes(y = log2(ratio), x = humTarg, color = freqs)) +
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  # geom_boxplot(linewidth = 0.2, outlier.size = 0.5, outlier.stroke = 0) +
  geom_boxplot(position = position_dodge(width = 0.9), linewidth = 0.3, outlier.size = 0.5, outlier.stroke = 0) +
  # facet_grid(seedMatch ~ targCons) +
  theme_pubr(base_size = 7, base_family = "Arial") +
  # coord_flip() +
  theme(axis.title.x = element_blank(),
        legend.title = element_blank(),
        # axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.length = unit(0, "cm"),
        panel.grid.major.y = element_blank(),
        strip.background = element_blank(),
        axis.text.x = element_blank(),
        axis.line = element_line(linewidth = 0.25)) +
  ylab(expression("log"[2]*" odds ratio")) +
  scale_fill_paletteer_d("ggsci::nrc_npg") +
  scale_color_paletteer_d("ggsci::nrc_npg") +
  # geom_text(aes(label = p.sig, y = 1, group = freqs, color = freqs),
  #           position = position_dodge(width = 0.9),
  #           size = 3, angle = 90) +
  geom_text(data = . %>%
              select(p.sig, ymax, humTarg, freqs) %>%
              distinct(),
            aes(label = p.sig, y = ymax, group = freqs, color = freqs),
            position = position_dodge(width = 0.9),
            size = 7/ggplot2::.pt, angle = 90, hjust = 1, vjust = 0.75, show.legend = F)



area_layout_figures10 <- c(area(t = 1, l = 1, b = 3, r = 3),
                           area(t = 1, l = 4, b = 3, r = 6),
                           area(t = 4, l = 1, b = 6, r = 3),
                           area(t = 4, l = 4, b = 6, r = 6))


patch_plot_figures10 <- figure_s10a + labs(tag = "A") +
  figure_s10b + labs(tag = "B") + 
  figure_s10c + labs(tag = "C") +
  guide_area() +
  plot_layout(design = area_layout_figures10, guides = "collect")

ggsave("output/plots_MBE_submission_final/figS10.png", 
       patch_plot_figures10,
       width = 7, height = 6,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/figS10.pdf", 
       patch_plot_figures10,
       width = 7, height = 6)






# Figure S11

figure_s11 <- inner_join(c(find_overlaps(gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_all_filtered)] %>%
                                           mutate(alleleCat = if_else(isA, "Loss", "Gain")),
                                         left_join(exact_matches_miRNA_deeply_transcript_seed[overlapsAny(exact_matches_miRNA_deeply_transcript_seed, utrs_all_filtered)] %>%
                                                     as_tibble(),
                                                   all_predictions_combined_shared_full_cons %>%
                                                     ungroup() %>%
                                                     dplyr::select(-data, -n) %>%
                                                     dplyr::rename(cons_lev_interaction = cons_lev)) %>%
                                           # filter(familyCons == 2) %>%
                                           mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                                                  miR_cat = "miRNA") %>%
                                           # filter(cons_lev_interaction == "Human only") %>%
                                           as_granges()),
                           find_overlaps(gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_all_filtered)] %>%
                                           mutate(alleleCat = if_else(isA, "Loss", "Gain")),
                                         left_join(exact_matches_miRNA_deeply_seed_transcript_rev_comp[overlapsAny(exact_matches_miRNA_deeply_seed_transcript_rev_comp, utrs_all_filtered)] %>%
                                                     as_tibble(),
                                                   all_predictions_combined_shared_full_cons %>%
                                                     ungroup() %>%
                                                     dplyr::select(-data, -n) %>%
                                                     dplyr::rename(cons_lev_interaction = cons_lev)) %>%
                                           # filter(familyCons == 2) %>%
                                           mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                                                  miR_cat = "Background") %>%
                                           # filter(cons_lev_interaction == "Human only") %>%
                                           as_granges()),
                           left_join(inner_join(mismatch_miRNA_deeply_seed_transcript_position[overlapsAny(mismatch_miRNA_deeply_seed_transcript_position, utrs_all_filtered)] %>%
                                                  as_tibble() %>%
                                                  select(-utr),
                                                gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_all_filtered)] %>%
                                                  as_tibble() %>%
                                                  mutate(snpBase = start) %>%
                                                  dplyr::rename(alt = alts) %>%
                                                  select(-start, -end, -strand, -width)),
                                     all_predictions_combined_shared_full_cons %>%
                                       ungroup() %>%
                                       dplyr::select(-data, -n) %>%
                                       dplyr::rename(cons_lev_interaction = cons_lev)) %>%
                             # filter(baseMismatch %in% 2:7) %>%
                             mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                                    miR_cat = "miRNA",
                                    alleleCat = if_else(isA, "Gain", "Loss")) %>%
                             # filter(cons_lev_interaction == "Human only") %>%
                             as_granges(),
                           left_join(inner_join(mismatch_miRNA_deeply_seed_transcript_rev_comp_position[overlapsAny(mismatch_miRNA_deeply_seed_transcript_rev_comp_position, utrs_all_filtered)] %>%
                                                  as_tibble() %>%
                                                  select(-utr),
                                                gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_all_filtered)] %>%
                                                  as_tibble() %>%
                                                  mutate(snpBase = start) %>%
                                                  dplyr::rename(alt = alts) %>%
                                                  select(-start, -end, -strand, -width)),
                                     all_predictions_combined_shared_full_cons %>%
                                       ungroup() %>%
                                       dplyr::select(-data, -n) %>%
                                       dplyr::rename(cons_lev_interaction = cons_lev)) %>%
                             # filter(baseMismatch %in% 2:7) %>%
                             mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                                    miR_cat = "Background",
                                    alleleCat = if_else(isA, "Gain", "Loss")) %>%
                             # filter(cons_lev_interaction == "Human only") %>%
                             as_granges()) %>%
                           as_tibble() %>%
                           mutate(DAFCat = cut(DAF, breaks = seq(0,1,0.05), right = F),
                                  lev2 = if_else(lev,
                                                 if_else(cons_lev_interaction == "Species specific", "Human-specific", "Shared target"),
                                                 "Not human target", missing = "Not human target"),
                                  # lev2 = if_else(lev, lev2, "Not human target", missing = "Not human target")
                           ) %>%
                           filter(DAF>=0.01 & DAF<=0.99)
                         ,
                         miRNA_coexpression_atlas2_new %>%
                           filter(expr_lev=="Expressed" & expr_lev_gene == "Expressed") %>%
                           select(Seed.m8, Description) %>%
                           distinct() %>%
                           collect() %>%
                           dplyr::rename(Gene.Symbol = Description,
                                         miRNA.family = Seed.m8)) %>%
  mutate(alleleCat = factor(alleleCat,
                            levels = c("Gain", "Loss")),
         lev2 = factor(lev2,
                       levels = c("Human-specific", "Shared target", "Not human target"))) %>%
  ggplot() + 
  stat_ecdf(aes(x = DAF, color = miR_cat)) +
  theme_pubr(base_family = "Arial", base_size = 7) + 
  scale_color_paletteer_d("nbapalettes::sixers_retro") +
  facet_grid(alleleCat~lev2) +
  theme(strip.background = element_blank(),
        axis.ticks = element_blank(),
        legend.title = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  geom_text(data = . %>%
              group_by(alleleCat, lev2) %>%
              wilcox_test(DAF~miR_cat), mapping = aes(x = 0.3, y = 0.3, label = p),
            size = 7/ggplot2::.pt) + 
  geom_point(aes(y = 0, x = mn, color = miR_cat),
             data = . %>%
               dplyr::group_by(alleleCat, miR_cat, lev2) %>%
               summarise(mn = mean(DAF)),
             alpha = 0.5,shape = 18, size = 2) +
  ylab("CDF")


ggsave("output/plots_MBE_submission_final/figS11.png", 
       figure_s11,
       width = 7, height = 3,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/figS11.pdf", 
       figure_s11,
       width = 7, height = 3)




###

# Figure S12

figure_s12 <- enriched_coexpr_CC %>%
  barplot(x = "Count") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.line = element_line(linewidth = 0.25),
        legend.key.width = unit(1, "cm")) +
  
  enriched_coexpr_124$c_124 %>%
  barplot(x = "Count") +
  theme_pubr(base_size = 7, base_family = "Arial") + 
  theme(axis.line = element_line(linewidth = 0.25),
        legend.key.width = unit(1, "cm")) + 
  plot_annotation(tag_levels = "A") + plot_layout(ncol = 2)


ggsave("output/plots_MBE_submission_final/figS12.png", 
       figure_s12,
       width = 7, height = 3,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/figS12.pdf", 
       figure_s12,
       width = 7, height = 3)



## 

# Figure S13

figure_s13 <- snp_eqtl_overlaps_miRNA_cons_finemapped %>%
  filter(type %in% c("UTR", "2_Species specific_TRUE")) %>%
  mutate(type = if_else(type == "UTR", "UTR", "regs")) %>%
  pivot_longer(cols = c(colnames(snp_eqtl_overlaps_miRNA_cons_finemapped)[c(2, 4:ncol(snp_eqtl_overlaps_miRNA_cons_finemapped))]), names_to = "tissue", values_to = "snps") %>%
  pivot_wider(names_from = "type", values_from = c("snps", "Non")) %>%
  rowwise() %>%
  mutate(pval = fisher.test(matrix(c(snps_regs,snps_UTR-snps_regs,Non_regs,Non_UTR-Non_regs), nrow = 2))$p.value,
         percent_eqtl = fisher.test(matrix(c(snps_regs,snps_UTR-snps_regs,Non_regs,Non_UTR-Non_regs), nrow = 2))$estimate,
         p.sig = ifelse(pval<0.05, ifelse(pval<0.01, ifelse(pval<0.001, "***", "**"), "*"), ""),
         yl = if_else(log2(percent_eqtl)>0, log2(percent_eqtl)+0.05, 0.05)) %>%
  ggplot(aes(x = tissue, y = log2(percent_eqtl), fill = tissue)) + 
  geom_col(position = position_dodge(width = 0.9),
           show.legend = F) + 
  # geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  theme_pubr(base_family = "Arial", base_size = 7) + 
  # facet_wrap("tissue")+
  # facet_grid(.~cons, scales = "free_x", space = "free_x") +
  # scale_fill_paletteer_d("ggsci::nrc_npg") +
  # scale_color_paletteer_d("ggsci::nrc_npg") +
  # scale_color_manual(values = c("#00A087", "#3C5488")) + 
  # scale_fill_manual(values = c("#00A087", "#3C5488")) + 
  # scale_fill_paletteer_d("MoMAColors::Andri") +
  # scale_color_paletteer_d("MoMAColors::Andri") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        # aspect.ratio = 1,
        axis.ticks.length = unit(0, "cm"),
        axis.text = element_text(color = "black"),
        panel.grid.major.y = element_blank(),
        legend.key.size = unit(0.35, "cm"),
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.25)) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  geom_text(aes(label = p.sig, color = tissue, y = yl), angle = 270, vjust = 0.75, hjust = 1,
            position = position_dodge(width = 0.9), size = 7/ggplot2::.pt, show.legend = F) + 
  ylab(expression("log"[2]*" odds ratio"))


ggsave("output/plots_MBE_submission_final/figS13.png", 
       figure_s13,
       width = 7, height = 3,
       dpi = 600)

ggsave("output/plots_MBE_submission_final/figS13.pdf", 
       figure_s13,
       width = 7, height = 3)


