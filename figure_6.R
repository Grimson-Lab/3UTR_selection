##############################

# miRNA species targeting

# predicting species targeting

species_id <- read_csv("/workdir/annotations/TargetScan/species_IDs.csv") %>%
  rename(common_name = `Common name`,
         species_taxid = `Species ID`)

head(species_id)


all_predictions <- read.table("/workdir/annotations/TargetScan/human_8.0/Summary_Counts.all_predictions.txt.gz", sep = "\t", stringsAsFactors = F, header = T) %>%
  as_tibble() %>%
  mutate(Aggregate.PCT = as.numeric(Aggregate.PCT))


all_predictions_combined_shared <- all_predictions %>%
  mutate(Total.context...score = as.numeric(Total.context...score)) %>%
  filter(Total.context...score<(-0.2)) %>%
  select(miRNA.family, Gene.Symbol, Species.ID) %>%
  distinct() %>%
  group_by(miRNA.family, Gene.Symbol) %>%
  mutate(n = dplyr::n(),
         lev = rep(9606 %in% Species.ID, times = dplyr::n()))

all_predictions_combined_shared_full_cons2 <- all_predictions_combined_shared %>%
  mutate(familyCons = miRNA_families$Family.Conservation.[match(miRNA.family, miRNA_families$Seed.m8)]) %>%
  select(miRNA.family, Gene.Symbol, Species.ID, n, familyCons, lev) %>%
  ungroup() %>%
  group_by(miRNA.family, Gene.Symbol, n, familyCons, lev) %>%
  nest() %>% 
  mutate(cons_lev = if_else(n==10 | n==9, 
                            "Widely conserved", 
                            if_else(n==1, 
                                    "Species specific",
                                    if_else(sapply(data, 
                                                   function(x) (8364 %in% unlist(x) | 9031 %in% unlist(x)) & sum(c(9598,9544,10090,10116,9913,9615,13616, 9606) %in% unlist(x))>5),
                                            "Widely conserved",
                                            
                                            if_else(sapply(data,
                                                           function(x) sum(c(9598,9544,10090,10116,9913,9615,13616,9606) %in% unlist(x))>5),
                                                    "Mammalian conserved",
                                                    
                                                    
                                                    if_else(sapply(data, 
                                                                   function(x) mean(c(9598,9544, 9606) %in% unlist(x))>0.5),
                                                            "Primate conserved",
                                                            "Ambiguous"
                                                    )
                                            )
                                    )
                            )
  )
  )


# miRNA mRNA coexpression


arrow::write_parquet(
  full_join(left_join(
    data.frame(Organ_system = c('adipose','adipose','adrenal_gland','artery','artery','artery','bladder','blood','bowel','bowel','bowel','bowel','brain','brain',
                                'brain','brain','brain','brain','brain',
                                'brain','brain','brain','brain','brain','brain','brain','cervix','cervix','esophagus','esophagus','esophagus','glandular_breast_tissue',
                                'heart','heart','kidney','kidney',
                                'limb_muscle','liver','lung','nerve','ovary','pancreas','prostate','salivary_glands','skin','skin','spinal_cord','spleen','stomach',
                                'stomach','stomach','stomach','testis',
                                'thyroid','uterus','vaginal_tissue'),
               Tissue = c('adipose','adipose','adrenal_gland','artery','artery','artery','bladder','blood','colon','colon','ileum','small_intestine','brain','brain',
                          'brain','brain','brain','cortex',
                          'cerebellum','cerebellum','cortex','hippocampus','hypothalamus','nucleus_caudatus','pituitary_gland','substantia_nigra','cervix','cervix',
                          'esophagus','esophagus','esophagus',
                          'glandular_breast_tissue','atrial_appendage','ventricle','cortex','kidney','limb_muscle','liver','lung','nerve','ovary','pancreas','prostate',
                          'salivary_glands','skin','skin',
                          'spinal_cord','spleen','stomach','stomach','stomach','stomach','testis','thyroid','uterus','vaginal_tissue'),
               tissue_new = c('Adipose_Subcutaneous','Adipose_Visceral_Omentum','Adrenal_Gland','Artery_Aorta','Artery_Coronary','Artery_Tibial','Bladder','Whole_Blood',
                              'Colon_Sigmoid','Colon_Transverse',
                              'Small_Intestine_Terminal_Ileum','Small_Intestine_Terminal_Ileum','Brain_Amygdala','Brain_Anterior_cingulate_cortex_BA24',
                              'Brain_Caudate_basal_ganglia',
                              'Brain_Nucleus_accumbens_basal_ganglia','Brain_Putamen_basal_ganglia','Brain_Frontal_Cortex_BA9','Brain_Cerebellar_Hemisphere',
                              'Brain_Cerebellum','Brain_Cortex',
                              'Brain_Hippocampus','Brain_Hypothalamus','Brain_Caudate_basal_ganglia','Pituitary','Brain_Substantia_nigra','Cervix_Ectocervix',
                              'Cervix_Endocervix',
                              'Esophagus_Gastroesophageal_Junction','Esophagus_Mucosa','Esophagus_Muscularis','Breast_Mammary_Tissue','Heart_Atrial_Appendage',
                              'Heart_Left_Ventricle','Kidney_Cortex',
                              'Kidney_Medulla','Muscle_Skeletal','Liver','Lung','Nerve_Tibial','Ovary','Pancreas','Prostate','Minor_Salivary_Gland',
                              'Skin_Not_Sun_Exposed_Suprapubic','Skin_Sun_Exposed_Lower_leg',
                              'Brain_Spinal_cord_cervical_c1','Spleen','Stomach','Stomach_Mixed_Cell','Stomach_Mucosa','Stomach_Muscularis','Testis',
                              'Thyroid','Uterus','Vagina')),
    left_join(mirAtlas_med %>%
                filter(Metric=="mean" & Biotype == "tissue") %>%
                pivot_longer(cols = colnames(mirAtlas_med)[5:ncol(mirAtlas_med)], names_to = "mirbase_name", values_to = "miRTPM") %>%
                select(-Biotype, -Metric),
              miRNA_families_human %>%
                dplyr::rename(MIMAT = MiRBase.Accession) %>%
                mutate(mirbase_name = str_split_i(MiRBase.ID, "\\.", 1))) %>%
      select(-Species.ID, -Mature.sequence) %>%
      filter(!is.na(miR.family)) %>%
      distinct() %>%
      filter(Family.Conservation. != -1)) %>%
      group_by(Organ_system, Tissue, tissue_new, miR.family, Seed.m8, Family.Conservation.) %>%
      summarise(miRTPM = sum(miRTPM)) %>%
      ungroup() %>%
      group_by(Organ_system, Tissue, tissue_new) %>%
      mutate(tiss_med = median(miRTPM[miRTPM>0]),
             upper_quantile = quantile(miRTPM[miRTPM>0], probs = 0.75)) %>%
      ungroup() %>%
      mutate(expr_lev = if_else(miRTPM<tiss_med, "Not expressed", "Expressed")) %>%
      ungroup() %>%
      select(-miRTPM, -miR.family, -Family.Conservation., -tiss_med, -upper_quantile),
    gtex_v10_gene_tissue_TPM %>%
      filter(Description %in% utrs_no_filter_gr_reduced_transcript_support$geneSymbol) %>%
      pivot_longer(colnames(gtex_v10_gene_tissue_TPM)[3:ncol(gtex_v10_gene_tissue_TPM)], names_to = "tissue_new", values_to = "geneTPM") %>%
      group_by(Description, tissue_new) %>%
      summarise(geneTPM = max(geneTPM)) %>%
      filter(sum(geneTPM>0)!=0) %>%
      mutate(expr_lev_gene = if_else(geneTPM<10, "Not expressed", "Expressed")) %>%
      select(-geneTPM),
    relationship = "many-to-many"),
  sink = "/workdir/infertility_variant_analysis/output/coexpression_mirAtlas_GTEx2_new.parquet")


miRNA_coexpression_atlas2_new <- open_dataset("/workdir/infertility_variant_analysis/output/coexpression_mirAtlas_GTEx2_new.parquet")



# permutation by targeting with targetscan sites

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(1209847); mc.reset.stream(); snp_overlap_permut_miRNA_consTarg_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_inf_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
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
                      as_tibble(),
                    all_predictions_combined_shared_full_cons2 %>%
                      ungroup() %>%
                      select(-data, -n) %>%
                      dplyr::rename(cons_lev_interaction = cons_lev) %>%
                      mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
            as_granges() %>%
            mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontarget", cons_lev_interaction),
                   splitBy = paste0(fam_cons, "_", cons_lev_interaction, "_", lev)), 
          ~splitBy), 
    utrs_inf_filtered_per_base, 
    times = 999, mc.cores = 15)

saveRDS(snp_overlap_permut_miRNA_consTarg_inf_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_miRNA_consTarg_inf_gene.RDS")

snp_overlap_permut_miRNA_consTarg_inf_gene %>%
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
            size = 5, angle = 270, hjust = 1, vjust = 0.75, show.legend = F) 



# permutation by targeting with targetscan sites all genes and miRNA

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(29841230); mc.reset.stream()


snp_overlap_permut_all_miRNA_consTarg_all_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_all_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                   miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                                   overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                               utrs_all_filtered)] %>%
                      as_tibble(),
                    all_predictions_combined_shared_full_cons2 %>%
                      ungroup() %>%
                      select(-data, -n) %>%
                      dplyr::rename(cons_lev_interaction = cons_lev) %>%
                      mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
            as_granges() %>%
            mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontarget", cons_lev_interaction),
                   splitBy = paste0(fam_cons, "_", cons_lev_interaction, "_", lev)), 
          ~splitBy), 
    utrs_all_filtered_per_base, 
    times = 999, mc.cores = 2)

saveRDS(snp_overlap_permut_all_miRNA_consTarg_all_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_all_miRNA_consTarg_all_gene.RDS")

snp_overlap_permut_all_miRNA_consTarg_all_gene %>%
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
            size = 5, angle = 270, hjust = 1, vjust = 0.75, show.legend = F) 

# per miRNA

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(29841230); mc.reset.stream()


snp_overlap_permut_all_miRNA_per_consTarg_all_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined[overlapsAny(gnomad_3UTR_all_combined, utrs_all_filtered)] %>%
      as_tibble() %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                   miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                                   overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                               utrs_all_filtered)] %>%
                      as_tibble(),
                    all_predictions_combined_shared_full_cons2 %>%
                      ungroup() %>%
                      select(-data, -n) %>%
                      dplyr::rename(cons_lev_interaction = cons_lev) %>%
                      mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
            as_granges() %>%
            mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontarget", cons_lev_interaction),
                   splitBy = paste0(miR.family, "_", cons_lev_interaction, "_", lev)), 
          ~splitBy), 
    utrs_all_filtered_per_base, 
    times = 999, mc.cores = 1)

saveRDS(snp_overlap_permut_all_miRNA_per_consTarg_all_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_final/snp_overlap_permut_all_miRNA_per_consTarg_all_gene.RDS")

snp_overlap_permut_all_miRNA_per_consTarg_all_gene_info <- snp_overlap_permut_all_miRNA_per_consTarg_all_gene %>%
  mutate(miR_family = str_split_i(region, "_", 1), 
         targCons = str_split_i(region, "_", 2),
         targCons = factor(targCons,
                           levels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Species specific", "Nontarget"),
                           labels = c("Widely conserved", "Mammalian conserved", "Primate conserved", "Ambiguous", "Human only", "Nontarget")),
         isHuman = str_split_i(region, "_", 3),
         famCons = miRNA_families_human_unique$Family.Conservation.[match(miR_family, miRNA_families_human_unique$miR.family)])

#########################################################
# insight2
#########################################################


sapply(c("full", "eta", "rho", "gamma"), 
       function(x) 
         write.table(liftOver(
           GenomicRanges::reduce(mutate(anchor_center(
             left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                      combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                      miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation. == 2] &
                                                                                      overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                                  utrs_all_filtered)] %>%
                         as_tibble(),
                       all_predictions_combined_shared_full_cons2 %>%
                         ungroup() %>%
                         select(-data, -n) %>%
                         dplyr::rename(cons_lev_interaction = cons_lev) %>%
                         mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
               filter(cons_lev_interaction == "Species specific" & lev) %>%
               as_granges()), width = 100)), 
           import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
             as_tibble() %>% 
             mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
             select(-group, -group_name) %>% 
             distinct() %>% 
             relocate(namess, .after = end), 
           paste0("insight2_tests/final/all_3utr_all_miRNA_deeply_human_only_100bp_", x, ".bed"),
           sep = "\t", quote = F, row.names = F, col.names = F))

sapply(c("full", "eta", "rho", "gamma"), 
       function(x) 
         write.table(liftOver(
           GenomicRanges::reduce(
             left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                      combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                      miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation. == 2] &
                                                                                      overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                                  utrs_all_filtered)] %>%
                         as_tibble(),
                       all_predictions_combined_shared_full_cons2 %>%
                         ungroup() %>%
                         select(-data, -n) %>%
                         dplyr::rename(cons_lev_interaction = cons_lev) %>%
                         mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
               filter(cons_lev_interaction == "Species specific" & lev) %>%
               as_granges()), 
           import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
             as_tibble() %>% 
             mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
             select(-group, -group_name) %>% 
             distinct() %>% 
             relocate(namess, .after = end), 
           paste0("insight2_tests/final/all_3utr_all_miRNA_deeply_human_only_", x, ".bed"),
           sep = "\t", quote = F, row.names = F, col.names = F))

sapply(c("full", "eta", "rho", "gamma"), 
       function(x) 
         write.table(liftOver(
           GenomicRanges::reduce(
             left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                      combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                      miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation. == 1] &
                                                                                      overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                                  utrs_all_filtered)] %>%
                         as_tibble(),
                       all_predictions_combined_shared_full_cons2 %>%
                         ungroup() %>%
                         select(-data, -n) %>%
                         dplyr::rename(cons_lev_interaction = cons_lev) %>%
                         mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
               filter(cons_lev_interaction == "Species specific" & lev) %>%
               as_granges()), 
           import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
             as_tibble() %>% 
             mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
             select(-group, -group_name) %>% 
             distinct() %>% 
             relocate(namess, .after = end), 
           paste0("insight2_tests/final/all_3utr_all_miRNA_cons_human_only_", x, ".bed"),
           sep = "\t", quote = F, row.names = F, col.names = F))

sapply(c("full", "eta", "rho", "gamma"), 
       function(x) 
         write.table(liftOver(
           GenomicRanges::reduce(
             left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                      combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                      miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation. == 0] &
                                                                                      overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                                  utrs_all_filtered)] %>%
                         as_tibble(),
                       all_predictions_combined_shared_full_cons2 %>%
                         ungroup() %>%
                         select(-data, -n) %>%
                         dplyr::rename(cons_lev_interaction = cons_lev) %>%
                         mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
               filter(cons_lev_interaction == "Species specific" & lev) %>%
               as_granges()), 
           import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
             as_tibble() %>% 
             mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
             select(-group, -group_name) %>% 
             distinct() %>% 
             relocate(namess, .after = end), 
           paste0("insight2_tests/final/all_3utr_all_miRNA_poorly_human_only_", x, ".bed"),
           sep = "\t", quote = F, row.names = F, col.names = F))

sapply(c("full", "eta", "rho", "gamma"), 
       function(x) write.table(liftOver(
         GenomicRanges::reduce(utrs_all_filtered)[
           overlapsAny(GenomicRanges::reduce(utrs_all_filtered), 
                       GenomicRanges::reduce(
                         left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[
                           combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                             combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                             miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation. == 2] &
                             overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                         utrs_all_filtered)] %>%
                             as_tibble(),
                           all_predictions_combined_shared_full_cons2 %>%
                             ungroup() %>%
                             select(-data, -n) %>%
                             dplyr::rename(cons_lev_interaction = cons_lev) %>%
                             mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
                           filter(cons_lev_interaction == "Species specific" & lev) %>%
                           as_granges()))], 
         import.chain("/workdir/annotations/chain/hg38ToHg19.over.chain")) %>% 
           as_tibble() %>% 
           mutate(start = start-1, namess = paste0(seqnames, ":", start)) %>% 
           select(-group, -group_name) %>% 
           distinct() %>% 
           relocate(namess, .after = end), 
         paste0("insight2_tests/final/deeply_human_only_utrs_all_", x, ".bed"),
         sep = "\t", quote = F, row.names = F, col.names = F))



list(`Broadly conserved\nmiRNA` = insightGetPvals("/workdir/infertility_variant_analysis/insight2_tests/final/all_3utr_all_miRNA_deeply_human_only"),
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
  geom_text(aes(y = Model+Errs+0.3), show.legend = F, position = position_dodge(width = 0.9))

#########################################################
# derived and ancestral allele permutation
#########################################################

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(01902513); mc.reset.stream()


snp_ancest_overlap_permut_miRNA_consTarg_inf_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_inf_filtered)] %>%
      as_tibble() %>%
      mutate(freqs_new_max = freqs_derived) %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(),
    split(left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                   c(mirAtlas_med_fam %>%
                                                                                       filter(Tissue == "testis") %>%
                                                                                       arrange(desc(miRTPM)) %>%
                                                                                       ungroup() %>%
                                                                                       slice_head(n = 120) %>%
                                                                                       select(miR.family) %>%
                                                                                       unlist(use.names = F))
                                                                                 & 
                                                                                   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                   miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                                   overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                               utrs_inf_filtered)] %>%
                      as_tibble(),
                    all_predictions_combined_shared_full_cons2 %>%
                      ungroup() %>%
                      select(-data, -n) %>%
                      dplyr::rename(cons_lev_interaction = cons_lev) %>%
                      mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
            as_granges() %>%
            mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontarget", cons_lev_interaction),
                   splitBy = paste0(fam_cons, "_", cons_lev_interaction, "_", lev)), 
          ~splitBy), 
    utrs_inf_filtered_per_base, 
    times = 999, mc.cores = 12)

saveRDS(snp_ancest_overlap_permut_miRNA_consTarg_inf_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_new_freq/snp_ancest_overlap_permut_miRNA_consTarg_inf_gene.RDS")

snp_ancest_overlap_permut_miRNA_consTarg_inf_gene %>%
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
            size = 5, angle = 90, hjust = 1, vjust = 0.75, show.legend = F) 

#########################################################
# derived and ancestral allele permutation all gene
#########################################################

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(1238); mc.reset.stream()


snp_ancest_overlap_permut_miRNA_consTarg_all_gene <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_all_filtered)] %>%
      as_tibble() %>%
      mutate(freqs_new_max = freqs_derived) %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(),
    split(left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                 #   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                 #   c(mirAtlas_med_fam %>%
                                                                                 #       filter(Tissue == "testis") %>%
                                                                                 #       arrange(desc(miRTPM)) %>%
                                                                                 #       ungroup() %>%
                                                                                 #       slice_head(n = 120) %>%
                                                                                 #       select(miR.family) %>%
                                                                                 #       unlist(use.names = F))
                                                                                 # & 
                                                                                   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                   miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                                   overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                               utrs_all_filtered)] %>%
                      as_tibble(),
                    all_predictions_combined_shared_full_cons2 %>%
                      ungroup() %>%
                      select(-data, -n) %>%
                      dplyr::rename(cons_lev_interaction = cons_lev) %>%
                      mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
            as_granges() %>%
            mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontarget", cons_lev_interaction),
                   splitBy = paste0(fam_cons, "_", cons_lev_interaction, "_", lev)), 
          ~splitBy), 
    utrs_all_filtered_per_base, 
    times = 999, mc.cores = 4)

saveRDS(snp_ancest_overlap_permut_miRNA_consTarg_all_gene, 
        "/workdir/infertility_variant_analysis/output/snp_permut_new_freq/snp_ancest_overlap_permut_miRNA_consTarg_all_gene.RDS")




# with the seed region and mismatch derived and ancestral

# all derived and ancestral permutation

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(10439823); mc.reset.stream()

snp_ancest_overlap_permut_miRNA_consTarg_all_gene_mismatch_seed <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_all_filtered)] %>%
      as_tibble() %>%
      mutate(freqs_new_max = freqs_derived) %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(c(left_join(exact_matches_miRNA_deeply_transcript_seed[overlapsAny(exact_matches_miRNA_deeply_transcript_seed, utrs_all_filtered)] %>%
                        as_tibble(),
                      all_predictions_combined_shared_full_cons2 %>%
                        ungroup() %>%
                        dplyr::select(-data, -n) %>%
                        dplyr::rename(cons_lev_interaction = cons_lev)) %>%
              # filter(familyCons == 2) %>%
              mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                     miR_cat = "miRNA") %>%
              # filter(cons_lev_interaction == "Human only") %>%
              as_granges(),
            left_join(mismatch_miRNA_deeply_seed_transcript_position[overlapsAny(mismatch_miRNA_deeply_seed_transcript_position, utrs_all_filtered)] %>%
                        as_tibble() %>%
                        select(-utr),
                      all_predictions_combined_shared_full_cons2 %>%
                        ungroup() %>%
                        dplyr::select(-data, -n) %>%
                        dplyr::rename(cons_lev_interaction = cons_lev)) %>%
              mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                     miR_cat = "miRNA") %>%
              # filter(cons_lev_interaction == "Human only") %>%
              as_granges()) %>%
            as_tibble() %>%
            mutate(splitBy = paste0(cons_lev_interaction, "_", lev)) %>%
            select(seqnames, start, end, width, strand, splitBy) %>%
            as_granges()
          , 
          ~splitBy), 
    utrs_all_filtered_per_base, 
    times = 999, mc.cores = 2)

saveRDS(snp_ancest_overlap_permut_miRNA_consTarg_all_gene_mismatch_seed, 
        "/workdir/infertility_variant_analysis/output/snp_permut_new_freq/snp_ancest_overlap_permut_miRNA_consTarg_all_gene_mismatch_seed.RDS")




# all coexpressed derived and ancestral with mismatch

RNGkind(kind = "L'Ecuyer-CMRG"); set.seed(92384); mc.reset.stream()

snp_ancest_overlap_permut_miRNA_consTarg_all_gene_coexpr_mismatch_seed <- 
  snp_permut_overlap_nonparallel_bp3_new_freq(
    gnomad_3UTR_all_combined_ancestral_dr[overlapsAny(gnomad_3UTR_all_combined_ancestral_dr, utrs_all_filtered)] %>%
      as_tibble() %>%
      mutate(freqs_new_max = freqs_derived) %>%
      select(start, end, strand, width, seqnames, ref, bp_3, freqs_new_max) %>%
      as_granges(), 
    split(inner_join(c(left_join(exact_matches_miRNA_deeply_transcript_seed[overlapsAny(exact_matches_miRNA_deeply_transcript_seed, utrs_all_filtered)] %>%
                                   as_tibble(),
                                 all_predictions_combined_shared_full_cons2 %>%
                                   ungroup() %>%
                                   dplyr::select(-data, -n) %>%
                                   dplyr::rename(cons_lev_interaction = cons_lev)) %>%
                         # filter(familyCons == 2) %>%
                         mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                                miR_cat = "miRNA") %>%
                         # filter(cons_lev_interaction == "Human only") %>%
                         as_granges(),
                       left_join(mismatch_miRNA_deeply_seed_transcript_position[overlapsAny(mismatch_miRNA_deeply_seed_transcript_position, utrs_all_filtered)] %>%
                                   as_tibble() %>%
                                   select(-utr),
                                 all_predictions_combined_shared_full_cons2 %>%
                                   ungroup() %>%
                                   dplyr::select(-data, -n) %>%
                                   dplyr::rename(cons_lev_interaction = cons_lev)) %>%
                         mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontargets", cons_lev_interaction),
                                miR_cat = "miRNA") %>%
                         # filter(cons_lev_interaction == "Human only") %>%
                         as_granges()) %>%
                       as_tibble(),
                     miRNA_coexpression_atlas2_new %>%
                       filter(expr_lev=="Expressed" & expr_lev_gene == "Expressed") %>%
                       select(Seed.m8, Description) %>%
                       distinct() %>%
                       collect() %>%
                       dplyr::rename(Gene.Symbol = Description,
                                     miRNA.family = Seed.m8)) %>%
            mutate(splitBy = paste0(cons_lev_interaction, "_", lev)) %>%
            select(seqnames, start, end, width, strand, splitBy) %>%
            as_granges()
          , 
          ~splitBy), 
    utrs_all_filtered_per_base, 
    times = 999, mc.cores = 4)

saveRDS(snp_ancest_overlap_permut_miRNA_consTarg_all_gene_coexpr_mismatch_seed, 
        "/workdir/infertility_variant_analysis/output/snp_permut_new_freq/snp_ancest_overlap_permut_miRNA_consTarg_all_gene_coexpr_mismatch_seed.RDS")


# gain vs loss cdfs

# enrichment test



coexpr_human_only <- inner_join(all_predictions_combined_shared_full_cons2 %>%
                                  filter(familyCons== 2 & cons_lev %in% c("Species specific") & lev) %>%
                                  ungroup(),
                                miRNA_coexpression_atlas2_new %>%
                                  filter(expr_lev=="Expressed" & expr_lev_gene == "Expressed") %>%
                                  select(Seed.m8, Description) %>%
                                  distinct() %>%
                                  collect() %>%
                                  dplyr::rename(Gene.Symbol = Description,
                                                miRNA.family = Seed.m8)) %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)



coexpr_human_only_miR124 <- inner_join(all_predictions_combined_shared_full_cons2 %>%
                                         filter(cons_lev == c("Species specific") & lev & 
                                                  (miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-124-3p.2/506-3p"] | 
                                                     miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-124-3p.1"])) %>%
                                         ungroup(),
                                       miRNA_coexpression_atlas2_new %>%
                                         filter(expr_lev_gene == "Expressed" & tissue_new == 'Brain_Cerebellum') %>%
                                         select(Seed.m8, Description) %>%
                                         distinct() %>%
                                         collect() %>%
                                         dplyr::rename(Gene.Symbol = Description,
                                                       miRNA.family = Seed.m8)) %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)



ncoexpr_human_only_miR124 <- inner_join(all_predictions_combined_shared_full_cons2 %>%
                                          filter(cons_lev == c("Species specific") & lev & 
                                                   (miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-124-3p.2/506-3p"] | 
                                                      miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-124-3p.1"])) %>%
                                          ungroup(),
                                        miRNA_coexpression_atlas2_new %>%
                                          filter(expr_lev_gene != "Expressed" & tissue_new == 'Brain_Cerebellum') %>%
                                          select(Seed.m8, Description) %>%
                                          distinct() %>%
                                          collect() %>%
                                          filter((Seed.m8 == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-124-3p.2/506-3p"] | 
                                                    Seed.m8 == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-124-3p.1"])) %>%
                                          dplyr::rename(Gene.Symbol = Description,
                                                        miRNA.family = Seed.m8)) %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)



coexpr_human_only_miR122 <- inner_join(all_predictions_combined_shared_full_cons2 %>%
                                         filter(cons_lev == c("Species specific") & lev & 
                                                  (miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-122-5p"])) %>%
                                         ungroup(),
                                       miRNA_coexpression_atlas2_new %>%
                                         filter(expr_lev_gene == "Expressed" & tissue_new == 'Brain_Cerebellum') %>%
                                         select(Seed.m8, Description) %>%
                                         distinct() %>%
                                         collect() %>%
                                         dplyr::rename(Gene.Symbol = Description,
                                                       miRNA.family = Seed.m8)) %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)



ncoexpr_human_only_miR122 <- inner_join(all_predictions_combined_shared_full_cons2 %>%
                                          filter(cons_lev == c("Species specific") & lev & 
                                                   (miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-122-5p"])) %>%
                                          ungroup(),
                                        miRNA_coexpression_atlas2_new %>%
                                          filter(expr_lev_gene != "Expressed" & tissue_new == 'Brain_Cerebellum') %>%
                                          select(Seed.m8, Description) %>%
                                          distinct() %>%
                                          collect() %>%
                                          filter((Seed.m8 == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-122-5p"])) %>%
                                          dplyr::rename(Gene.Symbol = Description,
                                                        miRNA.family = Seed.m8)) %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)



coexpr_human_only_miR1 <- inner_join(all_predictions_combined_shared_full_cons2 %>%
                                       filter(cons_lev == c("Species specific") & lev & 
                                                (miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-1-3p/206"])) %>%
                                       ungroup(),
                                     miRNA_coexpression_atlas2_new %>%
                                       filter(expr_lev_gene == "Expressed" & tissue_new == 'Brain_Cerebellum') %>%
                                       select(Seed.m8, Description) %>%
                                       distinct() %>%
                                       collect() %>%
                                       dplyr::rename(Gene.Symbol = Description,
                                                     miRNA.family = Seed.m8)) %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)



ncoexpr_human_only_miR1 <- inner_join(all_predictions_combined_shared_full_cons2 %>%
                                        filter(cons_lev == c("Species specific") & lev & 
                                                 (miRNA.family == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-1-3p/206"])) %>%
                                        ungroup(),
                                      miRNA_coexpression_atlas2_new %>%
                                        filter(expr_lev_gene != "Expressed" & tissue_new == 'Brain_Cerebellum') %>%
                                        select(Seed.m8, Description) %>%
                                        distinct() %>%
                                        collect() %>%
                                        filter((Seed.m8 == miRNA_families_human_unique$Seed.m8[miRNA_families_human_unique$miR.family == "miR-1-3p/206"])) %>%
                                        dplyr::rename(Gene.Symbol = Description,
                                                      miRNA.family = Seed.m8)) %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)




coexpr_all2 <- all_predictions_combined_shared_full_cons2 %>%
  ungroup() %>%
  select(Gene.Symbol) %>%
  distinct() %>%
  unlist(use.names = F)


enriched_coexpr <- clusterProfiler::enrichGO(gene = coexpr_human_only,
                                             ont = "BP",
                                             OrgDb = org.Hs.eg.db,
                                             minGSSize    = 50,
                                             pvalueCutoff = 1,
                                             qvalueCutoff = 1,
                                             universe = coexpr_all2,
                                             keyType = "ALIAS")

enriched_coexpr_CC <- clusterProfiler::enrichGO(gene = coexpr_human_only,
                                                ont = "CC",
                                                OrgDb = org.Hs.eg.db,
                                                minGSSize    = 50,
                                                pvalueCutoff = 1,
                                                qvalueCutoff = 1,
                                                keyType = "ALIAS",
                                                universe = coexpr_all2)


enriched_coexpr_124 <- sapply(list(coexpr_human_only_miR124, ncoexpr_human_only_miR124,
                                   coexpr_human_only_miR122, ncoexpr_human_only_miR122,
                                   coexpr_human_only_miR1, ncoexpr_human_only_miR1), 
                              function(x) clusterProfiler::enrichGO(gene = x,
                                                                    ont = "BP",
                                                                    OrgDb = org.Hs.eg.db,
                                                                    pvalueCutoff = 1,
                                                                    qvalueCutoff = 1,
                                                                    minGSSize = 5,
                                                                    universe = coexpr_all2,
                                                                    keyType = "ALIAS"),
                              simplify = F)

names(enriched_coexpr_124) <- c("c_124", "n_124", "c_122", "n_122", "c_1", "n_1")


# qtl overlaps

snp_eqtl_overlaps_miRNA_cons_finemapped <- 
  bind_rows(sapply(c(
    split(left_join(combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
                                                                                   combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family %in% 
                                                                                   miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)] &
                                                                                   overlapsAny(combined_context_score_family_gr_transcripts_hg38_unfiltered,
                                                                                               utrs_all_filtered)] %>%
                      as_tibble(),
                    all_predictions_combined_shared_full_cons2 %>%
                      ungroup() %>%
                      select(-data, -n) %>%
                      dplyr::rename(cons_lev_interaction = cons_lev) %>%
                      mutate(miR.family = miRNA_families_human_unique$miR.family[match(miRNA.family, miRNA_families_human_unique$Seed.m8)])) %>%
            as_granges() %>%
            mutate(cons_lev_interaction = if_else(is.na(cons_lev_interaction), "Nontarget", cons_lev_interaction),
                   splitBy = paste0(fam_cons, "_", cons_lev_interaction, "_", lev)), 
          ~splitBy), 
    list(UTR = utrs_all_filtered)), 
                   function(x) cbind(data.frame(Total = sum(countOverlaps(parquet_eQTL_v10_gr[parquet_eQTL_v10_gr$pip>=0.2] %>%
                                                                            as_tibble() %>%
                                                                            select(-sample_type) %>%
                                                                            distinct() %>%
                                                                            as_granges(),
                                                                          x[overlapsAny(x,utrs_all_filtered)])>0),
                                                Non = sum(countOverlaps(parquet_eQTL_v10_gr[parquet_eQTL_v10_gr$pip<0.2] %>%
                                                                          as_tibble() %>%
                                                                          select(-sample_type) %>%
                                                                          distinct() %>%
                                                                          as_granges(),
                                                                        x[overlapsAny(x,utrs_all_filtered)])>0)),
                                     mclapply(split(parquet_eQTL_v10_gr[parquet_eQTL_v10_gr$pip>=0.2], ~sample_type), 
                                              function(y) {
                                                to_ret <- data.frame(col1 = sum(countOverlaps(y,x[overlapsAny(x,utrs_all_filtered)])>0))
                                                colnames(to_ret) <- y$sample_type[1]
                                                return(to_ret)
                                              },
                                              mc.cores = 32) %>% bind_cols()), simplify = F), .id = "type")


# save.image("output/all_data_3-17-26.RData", compress = T)
