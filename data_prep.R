# First need to get the 3′UTRs and make bed for overlapping with SNPs and cons scores

gene_info_table <- read.table("/workdir/annotations/Homo_sapiens.GRCh38_transcript_details.txt", stringsAsFactors = F, sep = "\t")
colnames(gene_info_table) <- c("geneID", "geneSymbol", "geneBiotype", "transcriptID", "transcriptBiotype", "transcriptSupportLevel")
head(gene_info_table)


genes_96_txdb <- makeTxDbFromGFF("/workdir/annotations/Homo_sapiens.GRCh38.96.gtf",
                                 organism = "Homo sapiens")
genes_96_txdb_genes <- left_join(genes(genes_96_txdb) %>%
                                   as_tibble(),
                                 gene_info_table %>%
                                   rename(gene_id = geneID) %>%
                                   select(gene_id, geneSymbol) %>%
                                   distinct()) %>%
  as_granges()
seqlevelsStyle(genes_96_txdb_genes) <- "UCSC"

genes_96_txdb_utrs <- threeUTRsByTranscript(genes_96_txdb, use.names = T)

genes_96_txdb_utrs2 <- unlist(genes_96_txdb_utrs)

genes_96_txdb_utrs2$transcriptID <- names(genes_96_txdb_utrs2)


genes_96_txdb_utrs3 <- left_join(genes_96_txdb_utrs2[seqnames(genes_96_txdb_utrs2) %in% c(1:22, "X", "Y")] %>%
                                   as_tibble(),
                                 gene_info_table) %>%
  group_by(transcriptID) %>%
  dplyr::mutate(n = dplyr::n(),
                tot_width = sum(width),
                intron = if_else(n>1, TRUE, FALSE),
                start = if_else(strand=="+", start, start-100),
                end = if_else(strand=="+", end+100, end), 
                width = width+100) %>%
  as_granges()

seqlevelsStyle(genes_96_txdb_utrs3) <- "UCSC"



transcript_db_115 <- makeTxDbFromEnsembl(release = 115)


# load in the SNPs from the 3′UTRs

# gnomad SNPS

gnomad_3UTR_all <- unlist(as(mclapply(c(1:22, "X", "Y"), 
                                      function(x){
                                        yy <- readVcfAsVRanges(paste0("/workdir/gnomad/v3/3UTR_vcfs/gnomad.genomes.v3.1.2.sites.chr", x, "_filtered_3_UTR_5kb_96_header.vcf.gz"))
                                        yy <- yy[overlapsAny(yy, genes_96_txdb_utrs3)] %>%
                                          as_tibble() %>%
                                          select(seqnames, start, end, strand, width, ref, alt, AC, AN, AF, AC_popmax,AN_popmax,AF_popmax,nhomalt,nhomalt_popmax,popmax) %>%
                                          dplyr::filter(nchar(ref)==1 & nchar(alt)==1) %>%
                                          dplyr::mutate(across(AC:nhomalt_popmax, as.numeric),
                                                        popmax = as.character(popmax)) %>%
                                          as_granges()
                                      },
                                      mc.cores = 3), "GRangesList"))


# saveRDS(gnomad_3UTR_all, file = "data_files/gnomad_3UTR_all.RDS")

gnomad_3UTR_all <- readRDS("data_files/gnomad_3UTR_all.RDS")


gnomad_3UTR_all_combined <- gnomad_3UTR_all %>% 
  as_tibble() %>%
  filter(nchar(alt)==1) %>%
  distinct() %>%
  mutate(freq = if_else(AC==1 | (AN-AC)==1, "singleton",
                        if_else(AF<0.01 | AF >0.99, "rare",
                                if_else(AF<0.05 | AF>0.95, "low-freq", "common"))),
         MAF = if_else(AF>0.5, 1-AF, AF)) %>%
  dplyr::group_by(seqnames, start, end, width, strand, ref) %>%
  dplyr::summarise(n_alt = dplyr::n_distinct(alt),
                   min_AC = min(AC),
                   max_AC = max(AC),
                   min_AF = min(AF),
                   max_AF = max(AF),
                   min_AN = min(AN),
                   max_AN = max(AN),
                   freqs_new_max = unique(freq[MAF == max(MAF)]),
                   alts = paste0(unique(alt), collapse = "|")) %>%
  as_granges()

mcols(gnomad_3UTR_all_combined)$bp_3 <-  getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                                mutate(anchor_center(gnomad_3UTR_all_combined), width = 3))

gnomad_3UTR_all_combined <- gnomad_3UTR_all_combined %>%
  as_tibble() %>%
  filter(nchar(alt)==1) %>%
  select(seqnames, start, end, width, strand, ref, n_alt, min_AC, max_AC, min_AF, max_AF, min_AN, max_AN, freqs_new_max, alts, bp_3) %>%
  distinct() %>%
  as_granges()

gnomad_3UTR_all_combined <- c(find_overlaps(gnomad_3UTR_all_combined, phastcons_phylop_470_utrs_all_gr),
                              gnomad_3UTR_all_combined[!overlapsAny(gnomad_3UTR_all_combined, phastcons_phylop_470_utrs_all_gr)])

saveRDS(gnomad_3UTR_all_combined, file = "data_files/gnomad_3UTR_all_combined.RDS")

gnomad_3UTR_all_combined <- readRDS("data_files/gnomad_3UTR_all_combined.RDS")

########################################################
# haploinsufficiency data
########################################################

# reading in the data from paper
# ref: Collins RL, Glessner JT, Porcu E, Lepamets M, Brandon R, Lauricella C, Han L, Morley T, Niestroj LM, Ulirsch J et al. 
# A cross-disorder dosage sensitivity map of the human genome. Cell. 2022 Aug 4;185(16):3041-3055.e25. PMID: 35917817; PMC: PMC9742861

gene_hap_data <- read_table("/workdir/annotations/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz") %>%
  rename(gene = `#gene`)

head(gene_hap_data)


# gold stantard cutoffs as used by UCSC and paper are as follows:
# pHaplo≥0.86. pHaplo scores ≥0.55 indicate an odds ratio ≥2.
# pTriplo≥0.94. pHaplo scores ≥0.68 indicate an odds ratio ≥2.

gene_hap_data <- gene_hap_data %>%
  mutate(pHaplo_cat = if_else(pHaplo>=0.86, "High",
                              if_else(pHaplo>=0.55, "Low", "None")),
         pTriplo_cat = if_else(pTriplo>=0.94, "High",
                               if_else(pTriplo>=0.68, "Low", "None")),
         Hap_Trip_cat = paste0(pHaplo_cat, "_", pTriplo_cat),
         Hap_Trip_cat2 = paste0(if_else(pHaplo>=0.86, "High",
                                        if_else(pHaplo>=0.55, "None", "None")),
                                "_",
                                if_else(pTriplo>=0.94, "High",
                                        if_else(pTriplo>=0.68, "None", "None"))),
         Hap_Trip_cat3 = paste0(if_else(pHaplo>=0.86, "High",
                                        if_else(pHaplo>=0.55, "High", "None")),
                                "_",
                                if_else(pTriplo>=0.94, "High",
                                        if_else(pTriplo>=0.68, "High", "None"))))


genes_96_txdb_utrs3$haplo <- if_else(genes_96_txdb_utrs3$geneSymbol %in% gene_hap_data$gene[gene_hap_data$pHaplo>=0.86], "haplo", 
                                     if_else(genes_96_txdb_utrs3$geneSymbol %in% gene_hap_data$gene, "nonhaplo", "not_in_dataset"))
########################################################
# dbSNP SNPs
########################################################


dbSNP_utr <- read.table("/workdir/dbSNP/dbSnp155_genes_96_txdb_utrs3.bed.gz", header = F, sep = "\t", stringsAsFactors = F, skip = 1)

dbSNP_utr_gr <- dbSNP_utr %>%
  filter(V14 == "snv" & 
           !grepl("classMismatch", V15) & 
           !grepl("multiMap", V15)) %>%
  mutate(freqs = if_else(grepl("rareAll", V15), "rareAll",
                         if_else(grepl("commonAll", V15), "commonAll", "commonSome")),
         V2 = V2+1) %>%
  dplyr::select(V1, V2, V3, V5, V7, freqs) %>%
  dplyr::rename(seqnames = V1, start = V2, end = V3, ref = V5, alt = V7) %>% 
  distinct() %>%
  as_granges()

rm(dbSNP_utr); gc()

dbSNP_utr_gr <- dbSNP_utr_gr[overlapsAny(dbSNP_utr_gr, genes_96_txdb_utrs3)]

mcols(dbSNP_utr_gr)$bp_3 <- getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                   mutate(anchor_center(dbSNP_utr_gr), width = 3))

# saveRDS(dbSNP_utr_gr, "data_files/dbSNP_utr_gr.RDS")

# dbSNP_utr_gr <- readRDS("data_files/dbSNP_utr_gr.RDS")

########################################################
# expression data
########################################################
gtex_v10_gene_tissue_TPM <- read_delim("/workdir/gtex/v10/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", delim = "\t", skip = 2)

mirAtlas_med <- read_parquet("/workdir/annotations/TissueAtlas/v3/all_human_miRNA_rpmm_harmonized_meta_data.parquet")

mirAtlas_med_fam <- left_join(mirAtlas_med %>%
                                filter(Metric=="mean" & Biotype == "tissue") %>%
                                pivot_longer(cols = colnames(mirAtlas_med)[5:ncol(mirAtlas_med)], names_to = "mirbase_name", values_to = "miRTPM") %>%
                                select(-Biotype, -Metric),
                              miRNA_families_human %>%
                                dplyr::rename(MIMAT = MiRBase.Accession,
                                              mirbase_name = MiRBase.ID)) %>%
  select(-Species.ID, -Mature.sequence) %>%
  filter(!is.na(miR.family)) %>%
  distinct() %>%
  filter(Family.Conservation. != -1) %>%
  group_by(Organ_system, Tissue,miR.family, Seed.m8, Family.Conservation.) %>%
  summarise(miRTPM = sum(miRTPM))

########################################################
# adding ancestral and derived info to SNPs
########################################################

genes_96_txdb_utrs3

genes_96_txdb_utrs3_red <- GenomicRanges::reduce(genes_96_txdb_utrs3 %>%
                                                   as_tibble() %>%
                                                   mutate(strand = "*") %>%
                                                   as_granges()) %>%
  as_tibble() %>%
  mutate(start = start+1,
         width = width-1) %>%
  as_granges()

seqlevelsStyle(genes_96_txdb_utrs3_red) <- "NCBI"

write_bed(genes_96_txdb_utrs3_red, "data_files/genes_96_txdb_utrs3_reduce_1-base_NCBI.bed")

write_bed(GenomicRanges::reduce(genes_96_txdb_utrs3 %>%
                                  as_tibble() %>%
                                  mutate(strand = "*") %>%
                                  as_granges()), 
          "data_files/genes_96_txdb_utrs3_reduce.bed")


ensembl_vcfs <- sapply(c(1:22, "X", "Y"),
                       function(x){
                         aa <- readVcfAsVRanges(paste0("/workdir/annotations/ensembl/release_115/v2/homo_sapiens-chr", x, "_SNV_3UTR.vcf.gz"))
                         mcols(aa) <- mcols(aa[,c("AA", "TSA")])
                         aa <- aa[!is.na(aa$AA) & aa$TSA=="SNV"]
                         seqlevelsStyle(aa) = "UCSC"
                         seqlevels(aa) <- paste0("chr", c(1:22, "X", "Y"))
                         aa <- aa[overlapsAny(aa, genes_96_txdb_utrs3)]
                         return(aa)
                       }, simplify = F)


ensembl_vcfs2 <- unlist(as(ensembl_vcfs, "GRangesList")) %>%
  as_tibble() %>%
  select(seqnames, start, end, ref, width, strand, AA) %>%
  filter(width==1) %>%
  distinct() %>%
  as_granges()

table(overlapsAny(ensembl_vcfs2, drop.self = T, drop.redundant = T))

seqlevelsStyle(ensembl_vcfs2) <- "UCSC"


gnomad_3UTR_all_combined_ancestral <- left_join(gnomad_3UTR_all_combined %>%
                                                  as_tibble(),
                                                ensembl_vcfs2 %>%
                                                  as_tibble()) %>%
  as_granges()

gnomad_3UTR_all_combined_ancestral_dr <- gnomad_3UTR_all_combined_ancestral %>%
  as_tibble() %>%
  filter(!is.na(AA) & n_alt==1) %>%
  dplyr::mutate(isA = map2_lgl(ref,AA, ~.x==.y),
                isD = map2_lgl(alts,AA, ~.x==.y)) %>%
  filter(isA | isD) %>%
  mutate(DAC = if_else(isA, max_AC, max_AN-max_AC),
         DAF = DAC/max_AN,
         freqs_derived = if_else(DAC==(max_AN-1), "derived_singleton",
                                 if_else(DAF>0.99, "derived_rare",
                                         if_else(DAF>0.95, "derived_low-frequency",
                                                 if_else(DAF>0.5, "derived_common",
                                                         if_else(DAF>=0.05, "common",
                                                                 if_else(DAF>=0.01, "low-freq",
                                                                         if_else(DAC>1, "rare", "singleton")))))))) %>%
  as_granges()

# saveRDS(gnomad_3UTR_all_combined_ancestral_dr, file = "data_files/gnomad_3UTR_all_combined_ancestral_dr.RDS")

rm(ensembl_vcfs2, ensembl_vcfs); gc()

table(gnomad_3UTR_all_combined_ancestral_dr$freqs_new_max) 

##############################
# load in list of genes from MGI with phenotype
##############################
mgi_mouse_human <- read_delim("/workdir/annotations/HMD_HumanPhenotype.txt.gz", delim = "\t", col_names = F)

mgi_mouse_human

mgi_pheno_gene <- read_delim("/workdir/annotations/MGI_PhenoGenoMP.txt.gz", delim = "\t", col_names = F)
mgi_pheno_gene


pheno_list <- read_delim("/workdir/annotations/VOC_MammalianPhenotype.rpt", delim = "\t", col_names = F)

pheno_list

MP_terms <- read_delim("/workdir/annotations/mgi_new_infertility_terms_fixed/MP_terms.txt", delim = "\t", col_names = F)

MP_terms <- MP_terms %>% filter(!(X1 %in% c("MP:0004179")))

c(pheno_list %>%
    filter(grepl("sperm", X2) & !(X2 %in% c("polyspermy", "increased anti-sperm antibody level", "spermatocele", "spermatic granuloma"))) %>%
    print(n = 200),
  MP_terms,
  
  c("MP:0031474", "MP:0031425", "MP:0031012", "MP:0031011", "MP:0020550", "MP:0020362", "MP:0014717", "MP:0014052", "MP:0011752", "MP:0011751", "MP:0008975",
    "MP:0008280", "MP:0008261", "MP:0006362", "MP:0004901", "MP:0005169", "MP:0001925", "MP:0001922", "MP:0001930", "MP:0001924", "MP:0001921", "MP:0002161"))

pheno_list %>%
  filter(X1 %in% MP_terms$X1) %>%
  print(n = 100)

mgi_pheno_gene %>%
  filter(X4 %in% MP_terms$X1) %>% 
  select(X6) %>%
  rowwise() %>%
  reframe(X6 = unlist(str_split(X6, "\\|"))) %>%
  distinct() %>%
  unlist(use.names = F)

mgi_mouse_human %>%
  filter(X4 %in% (mgi_pheno_gene %>%
                    filter(X4 %in% MP_terms$X1) %>% 
                    select(X6) %>%
                    rowwise() %>%
                    reframe(X6 = unlist(str_split(X6, "\\|"))) %>%
                    distinct() %>%
                    unlist()) & 
           X1 %in% (gtex_v10_gene_tissue_TPM %>% 
                      filter(Testis>=10) %>% 
                      select(Description) %>% 
                      unlist(use.names = F)))



mgi_mouse_human %>%
  filter(X4 %in% (mgi_pheno_gene %>%
                    filter(X4 %in% c(pheno_list %>%
                                       filter(grepl("sperm", X2) & !(X2 %in% c("polyspermy", "increased anti-sperm antibody level", "spermatocele", "spermatic granuloma"))) %>%
                                       select(X1) %>% unlist(use.names = F),
                                     MP_terms,
                                     c("MP:0031474", "MP:0031425", "MP:0031012", "MP:0031011", "MP:0020550", "MP:0020362", "MP:0014717", "MP:0014052", 
                                       "MP:0011752", "MP:0011751", "MP:0008975", "MP:0008280", "MP:0008261", "MP:0006362", "MP:0004901", "MP:0005169", 
                                       "MP:0001925", "MP:0001922", "MP:0001930", "MP:0001924", "MP:0001921", "MP:0002161"))) %>% 
                    select(X6) %>%
                    rowwise() %>%
                    reframe(X6 = unlist(str_split(X6, "\\|"))) %>%
                    distinct() %>%
                    unlist()))


# go terms

go_anno <- get_ontology("/workdir/annotations/go.obo", propagate_relationships = c("is_a", "part_of"))

get_descendants(go_anno, c("GO:0048232", "GO:0007283", "GO:0048515", "GO:0007286", "GO:0048240", "GO:0007289", "GO:0051321", 
                           "GO:0140013", "GO:0048137", "GO:0120316", "GO:0007127", "GO:0007135", "GO:0098764", "GO:0007054", "GO:0097722", "GO:0007340", "GO:0007126"))

mgi_go <- read_delim("go_terms", delim = "\t", col_names = F)




mgi_go %>%
  filter(X5 %in% c("GO:0048232", "GO:0007283", "GO:0051321", "GO:0140013")) %>%
  select(X2) %>%
  unlist(use.names = F)


mgi_go %>%
  filter(X5 %in% get_descendants(go_anno, c("GO:0048232", "GO:0007283", "GO:0048515", "GO:0007286", "GO:0048240", "GO:0007289", "GO:0051321", 
                                            "GO:0140013", "GO:0048137", "GO:0120316", "GO:0007127", "GO:0007135", "GO:0098764", "GO:0007054", "GO:0097722", "GO:0007340", "GO:0007126"))) %>%
  select(X2) %>%
  distinct()


##############################
# subset UTRs to those with correct transcript support level and protein coding and size
##############################
utrs_all_filtered <- genes_96_txdb_utrs3 %>%
  as_tibble() %>%
  filter(!intron & transcriptSupportLevel %in% 1:3 & transcriptBiotype == "protein_coding" & tot_width>=50) %>%
  mutate(expr_test = if_else(geneSymbol %in% (gtex_v10_gene_tissue_TPM %>% 
                                                filter(Testis>=10) %>% 
                                                select(Description) %>% 
                                                unlist(use.names = F)), TRUE, FALSE)) %>%
  as_granges()

utrs_all_filtered

write_bed(utrs_all_filtered, "data_files/utrs_all_filtered.bed")
write_bed(GenomicRanges::reduce(utrs_all_filtered %>%
                                  as_tibble() %>%
                                  mutate(strand = "*") %>%
                                  as_granges()), "data_files/utrs_all_filtered_reduce.bed")

write_bed(GenomicRanges::reduce(utrs_all_filtered %>%
                                  as_tibble() %>%
                                  mutate(strand = "*") %>%
                                  as_granges()) %>%
            as_tibble() %>%
            mutate(start = start+1,
                   width = width-1) %>%
            as_granges(), "data_files/utrs_all_filtered_reduce_1-base.bed")





gtex_v10_gene_tissue_TPM %>%
  filter(Description %in% utrs_all_filtered$geneSymbol) %>%
  pivot_longer(cols = colnames(gtex_v10_gene_tissue_TPM)[3:ncol(gtex_v10_gene_tissue_TPM)], names_to = "tissue", values_to = "med") %>%
  group_by(Description) %>%
  summarise(tiss = tissue[med == (max(med))]) %>%
  filter(tiss == "Testis") %>%
  select(Description) %>%
  unlist(use.names = T)

gtex_v10_gene_tissue_TPM %>%
  filter(Description %in% utrs_all_filtered$geneSymbol) %>%
  filter(Testis>=50) %>%
  select(Description) %>%
  unlist(use.names = T)



utrs_all_filtered_per_base <- unlist(GenomicRanges::slidingWindows(GenomicRanges::reduce(utrs_all_filtered), width = 1)) %>%
  mutate(strand = "*")
mcols(utrs_all_filtered_per_base)$ref <-  getSeq(BSgenome.Hsapiens.UCSC.hg38, utrs_all_filtered_per_base)

mcols(utrs_all_filtered_per_base)$bp_3 <-  getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                                  mutate(anchor_center(utrs_all_filtered_per_base), width = 3))


gtex_v10_gene_tissue_TPM %>%
  filter(Description %in% utrs_all_filtered$geneSymbol) %>%
  pivot_longer(cols = colnames(gtex_v10_gene_tissue_TPM)[3:ncol(gtex_v10_gene_tissue_TPM)],
               names_to = "tissue", values_to = "med") %>%
  group_by(Description) %>%
  dplyr::summarise(n = dplyr::n(),
                   maxx = log2(max(med)+1), 
                   spec_score = sum(1-(log2(med+1)/maxx))/(n-1)) %>%
  # filter(spec_score>=0.5)
  ggplot(aes(x = spec_score)) + 
  geom_density()



utrs_inf_filtered <- 
  utrs_all_filtered[utrs_all_filtered$geneSymbol %in% 
                      unique(union(c(mgi_mouse_human %>%
                                       filter(X4 %in% c(mgi_pheno_gene %>%
                                                          filter(X4 %in% c(pheno_list %>%
                                                                             filter(grepl("sperm", X2) & !(X2 %in% c("polyspermy", "increased anti-sperm antibody level", 
                                                                                                                     "spermatocele", "spermatic granuloma"))) %>%
                                                                             select(X1) %>% 
                                                                             unlist(use.names = F),
                                                                           MP_terms,
                                                                           c("MP:0031474", "MP:0031425", "MP:0031012", "MP:0031011", "MP:0020550", "MP:0020362", 
                                                                             "MP:0014717", "MP:0014052", 
                                                                             "MP:0011752", "MP:0011751", "MP:0008975", "MP:0008280", "MP:0008261", "MP:0006362", 
                                                                             "MP:0004901", "MP:0005169", 
                                                                             "MP:0001925", "MP:0001922", "MP:0001930", "MP:0001924", "MP:0001921", "MP:0002161"))) %>% 
                                                          select(X6) %>%
                                                          rowwise() %>%
                                                          reframe(X6 = unlist(str_split(X6, "\\|"))) %>%
                                                          distinct() %>%
                                                          unlist(use.names = F)
                                                        ,
                                                        mgi_go %>%
                                                          filter(X5 %in% get_descendants(go_anno, c("GO:0048232", "GO:0007283", "GO:0048515", "GO:0007286",
                                                                                                    "GO:0048240", "GO:0007289", "GO:0051321", "GO:0140013",
                                                                                                    "GO:0048137", "GO:0120316", "GO:0007127", "GO:0007135",
                                                                                                    "GO:0098764", "GO:0007054", "GO:0097722", "GO:0007340",
                                                                                                    "GO:0007126"))) %>%
                                                          select(X2) %>%
                                                          unlist(use.names = F)
                                       )) %>% 
                                       select(X1) %>%
                                       distinct() %>%
                                       unlist(use.names = F)),
                                   unique(c(
                                     gtex_v10_gene_tissue_TPM %>%
                                       filter(Description %in% utrs_all_filtered$geneSymbol) %>%
                                       pivot_longer(cols = colnames(gtex_v10_gene_tissue_TPM)[3:ncol(gtex_v10_gene_tissue_TPM)],
                                                    names_to = "tissue", values_to = "med") %>%
                                       group_by(Description) %>%
                                       dplyr::mutate(n = dplyr::n_distinct(tissue),
                                                     maxx = log2(max(med)+1),
                                                     spec_score = sum(1-log2(med+1)/maxx)/(n-1)) %>%
                                       arrange(desc(med), .by_group = T) %>%
                                       slice_head(n = 2) %>%
                                       ungroup() %>%
                                       dplyr::filter(tissue == "Testis" & (spec_score>=0.65)) %>%
                                       select(Description) %>%
                                       unlist(use.names = F)
                                     ,
                                     gtex_v10_gene_tissue_TPM %>%
                                       filter(Description %in% utrs_all_filtered$geneSymbol) %>%
                                       filter(Testis>=40) %>%
                                       select(Description) %>%
                                       unlist(use.names = F)
                                   )
                                   )
                      ))]






gtex_v10_gene_tissue_TPM %>%
  filter(Description %in% utrs_all_filtered$geneSymbol) %>%
  pivot_longer(cols = colnames(gtex_v10_gene_tissue_TPM)[3:ncol(gtex_v10_gene_tissue_TPM)],
               names_to = "tissue", values_to = "med") %>%
  group_by(Description) %>%
  dplyr::mutate(n = dplyr::n_distinct(tissue),
                spec_score = sum(1-med/max(med))/(n)) %>%
  arrange(desc(med), .by_group = T) %>%
  slice_head(n = 2) %>%
  ungroup() %>%
  dplyr::filter(tissue == "Testis" & (med>=10 | spec_score>0.85))
reframe(tiss = tissue[med == (max(med))]) %>%
  filter(tiss == "Testis") %>%
  select(Description) %>%
  unlist(use.names = F)



gtex_v10_gene_tissue_TPM %>%
  filter(Description %in% utrs_all_filtered$geneSymbol & Testis >=75) %>%
  summarise(med = median(Testis))

utrs_inf_filtered

utrs_inf_filtered_per_base <- unlist(GenomicRanges::slidingWindows(GenomicRanges::reduce(utrs_inf_filtered), width = 1)) %>%
  mutate(strand = "*")
mcols(utrs_inf_filtered_per_base)$ref <-  getSeq(BSgenome.Hsapiens.UCSC.hg38, utrs_inf_filtered_per_base)

mcols(utrs_inf_filtered_per_base)$bp_3 <-  getSeq(BSgenome.Hsapiens.UCSC.hg38, 
                                                  mutate(anchor_center(utrs_inf_filtered_per_base), width = 3))
#########
# loading in conservation scores
########

phastcons_phylop_470_utrs_all <- read_delim("/workdir/annotations/conservation/hg38.phastCons.phyloP470way_utrs_all_filtered.bedGraph.gz", 
                                            delim = "\t", col_names = F)

phastcons_phylop_470_utrs_all_gr <- phastcons_phylop_470_utrs_all %>%
  dplyr::rename(seqnames = X1, start = X2, end = X3, phast470 = X4, phylo470 = X5) %>%
  mutate(start = start+1) %>%
  as_granges()


phastcons_phylop_470_utrs_all_gr_per_base <- unlist(GenomicRanges::slidingWindows(GenomicRanges::reduce(phastcons_phylop_470_utrs_all_gr), width = 1)) %>%
  find_overlaps(phastcons_phylop_470_utrs_all_gr)


##############

# importing datasets

###########
# miRNAs: importing family info and targetscan sites

#########
miRNA_families <- read.table("/workdir/annotations/TargetScan/human_8.0/miR_Family_Info.txt.gz", header = T, stringsAsFactors = F, sep = "\t")
head(miRNA_families)

miRNA_families_human <- miRNA_families %>%
  filter(Species.ID == 9606)

miRNA_families_human_unique <- miRNA_families_human %>%
  group_by(miR.family, Seed.m8, Family.Conservation.) %>%
  dplyr::summarise(n_miRNAs = dplyr::n_distinct(MiRBase.ID)) %>%
  ungroup()


targetscan_transcript_info <- import.gff("/workdir/annotations/TargetScan/human_8.0/TSHuman_7_hg19_3UTRs_no_header.gff.gz")
targetscan_transcript_info

targetscan_transcript_info_list <- split(targetscan_transcript_info, ~group)
targetscan_transcript_info_list




conserved_context_score <- read.table("/workdir/annotations/TargetScan/human_8.0/Conserved_Site_Context_Scores.txt.gz", 
                                      header = T, stringsAsFactors = F, sep = "\t") %>%
  filter(Gene.Tax.ID == 9606)

conserved_context_score <- conserved_context_score %>%
  mutate(miR.family = sapply(miRNA, function(x) miRNA_families_human$miR.family[miRNA_families_human$MiRBase.ID == x])) %>%
  mutate(Predicted.relative.KD = as.numeric(Predicted.relative.KD))


conserved_context_score_filtered <- conserved_context_score %>%
  group_by(Transcript.ID, UTR_start, UTR.end, miR.family) %>%
  mutate(context...score = min(context...score), 
         context...score.percentile = min(context...score.percentile),
         weighted.context...score = min(weighted.context...score), 
         weighted.context...score.percentile = min(weighted.context...score.percentile),
         Predicted.relative.KD = min(Predicted.relative.KD),
         miRNAs = paste(miRNA, sep = "|", collapse = "|")) %>%
  ungroup()

conserved_context_score_filtered

conserved_context_score_filtered <- unique(conserved_context_score_filtered[,c(1:4,6:15)])

conserved_context_score_filtered <- conserved_context_score_filtered %>%
  rename(seqnames = Transcript.ID, start = UTR_start, end = UTR.end) %>%
  as_granges()

conserved_context_score_family_gr

conserved_context_score_family_gr_transcripts <- mapFromTranscripts(conserved_context_score_family_gr, targetscan_transcript_info_list)

mcols(conserved_context_score_family_gr_transcripts) <-
  cbind(mcols(conserved_context_score_family_gr_transcripts),
        DataFrame(conserved_context_score_family_gr[conserved_context_score_family_gr_transcripts$xHits]))

conserved_context_score_family_gr_transcripts

table(width(conserved_context_score_family_gr_transcripts))

conserved_context_score_family_gr_transcripts <- 
  conserved_context_score_family_gr_transcripts[width(conserved_context_score_family_gr_transcripts) %in% c(7,8,13,12)]

saveRDS(conserved_context_score_family_gr_transcripts, "data_files/conserved_context_score_family_gr_transcripts.RDS")

library(rtracklayer)

ch = import.chain("/workdir/annotations/chain/hg19ToHg38.over.chain")
ch



seqlevelsStyle(conserved_context_score_family_gr_transcripts) = "UCSC"
conserved_context_score_family_gr_transcripts_hg38 <- unlist(liftOver(conserved_context_score_family_gr_transcripts, ch))

conserved_context_score_family_gr_transcripts_hg38

table(width(conserved_context_score_family_gr_transcripts_hg38))

conserved_context_score_family_gr_transcripts_hg38 <- 
  conserved_context_score_family_gr_transcripts_hg38[width(conserved_context_score_family_gr_transcripts_hg38) %in% c(7,8,13,12)]

conserved_context_score_family_gr_transcripts_hg38

saveRDS(conserved_context_score_family_gr_transcripts_hg38, "data_files/conserved_context_score_family_gr_transcripts_hg38.RDS")



nonconserved_context_score <- read.table("/workdir/annotations/TargetScan/human_8.0/Nonconserved_Site_Context_Scores.txt.gz", 
                                         header = T, stringsAsFactors = F, sep = "\t") %>%
  filter(Gene.Tax.ID == 9606)

nonconserved_context_score <- nonconserved_context_score %>%
  mutate(miR.family = sapply(miRNA, function(x) miRNA_families_human$miR.family[miRNA_families_human$MiRBase.ID == x]),
         Predicted.relative.KD = as.numeric(Predicted.relative.KD))

head(nonconserved_context_score)

nonconserved_context_score_filtered <- nonconserved_context_score %>%
  group_by(Transcript.ID, UTR_start, UTR.end, miR.family) %>%
  mutate(context...score = min(context...score), 
         context...score.percentile = min(context...score.percentile),
         weighted.context...score = min(weighted.context...score), 
         weighted.context...score.percentile = min(weighted.context...score.percentile),
         Predicted.relative.KD = min(Predicted.relative.KD),
         miRNAs = paste(miRNA, sep = "|", collapse = "|")) %>%
  ungroup()

nonconserved_context_score_filtered

nonconserved_context_score_filtered <- unique(nonconserved_context_score_filtered[,c(1:4,6:15)])

nonconserved_context_score_family_gr <- nonconserved_context_score_filtered %>%
  rename(seqnames = Transcript.ID, start = UTR_start, end = UTR.end) %>%
  as_granges()

nonconserved_context_score_family_gr

nonconserved_context_score_family_gr_transcripts <- mapFromTranscripts(nonconserved_context_score_family_gr, targetscan_transcript_info_list)

mcols(nonconserved_context_score_family_gr_transcripts) <- 
  cbind(mcols(nonconserved_context_score_family_gr_transcripts),
        DataFrame(nonconserved_context_score_family_gr[nonconserved_context_score_family_gr_transcripts$xHits]))

nonconserved_context_score_family_gr_transcripts

table(width(nonconserved_context_score_family_gr_transcripts))

nonconserved_context_score_family_gr_transcripts <- 
  nonconserved_context_score_family_gr_transcripts[width(nonconserved_context_score_family_gr_transcripts) %in% c(7,8,13,12)]



saveRDS(nonconserved_context_score_family_gr_transcripts, "data_files/nonconserved_context_score_family_gr_transcripts.RDS")

seqlevelsStyle(nonconserved_context_score_family_gr_transcripts) = "UCSC"
nonconserved_context_score_family_gr_transcripts_hg38 <- unlist(liftOver(nonconserved_context_score_family_gr_transcripts, ch))

table(width(nonconserved_context_score_family_gr_transcripts_hg38))

nonconserved_context_score_family_gr_transcripts_hg38 <- 
  nonconserved_context_score_family_gr_transcripts_hg38[width(nonconserved_context_score_family_gr_transcripts_hg38) %in% c(7,8,13,12)]

saveRDS(nonconserved_context_score_family_gr_transcripts_hg38, "data_files/nonconserved_context_score_family_gr_transcripts_hg38.RDS")


combined_context_score_family_gr_transcripts_hg38_unfiltered <- c(conserved_context_score_family_gr_transcripts_hg38 %>%
                                                                    mutate(cons = "conserved"),
                                                                  nonconserved_context_score_family_gr_transcripts_hg38 %>%
                                                                    mutate(cons = "nonconserved")) %>%
  mutate(fam_cons = miRNA_families_human_unique$Family.Conservation.[match(miR.family, miRNA_families_human_unique$miR.family)])


combined_context_score_family_gr_transcripts_hg38_unfiltered_hits_470 <- 
  findOverlaps(combined_context_score_family_gr_transcripts_hg38_unfiltered, phastcons_phylop_470_utrs_all_gr_per_base) %>%
  as_tibble() %>%
  mutate(widths = phastcons_phylop_470_utrs_all_gr_per_base@ranges@width[subjectHits],
         phylo470 = phastcons_phylop_470_utrs_all_gr_per_base$phylo470[subjectHits]*widths,
         phast470 = phastcons_phylop_470_utrs_all_gr_per_base$phast470[subjectHits]*widths,
         orig_width = width(combined_context_score_family_gr_transcripts_hg38_unfiltered)[queryHits]) %>%
  group_by(queryHits) %>%
  mutate(widths_n = sum(widths)) %>%
  filter(widths_n>=orig_width) %>%
  summarise(phylo470 = sum(phylo470)/unique(widths_n),
            phast470 = sum(phast470)/unique(widths_n)) %>%
  distinct()


combined_context_score_family_gr_transcripts_hg38_unfiltered <- 
  inner_join(combined_context_score_family_gr_transcripts_hg38_unfiltered %>%
               as_tibble() %>%
               mutate(queryHits = 1:length(combined_context_score_family_gr_transcripts_hg38_unfiltered)),
             combined_context_score_family_gr_transcripts_hg38_unfiltered_hits_470 %>%
               distinct()) %>% 
  dplyr::select(-queryHits) %>%
  distinct() %>%
  as_granges()


#
#########
# RBPs: importing motifs and identifying in sequence from 
#########

# rbp info from Van Nostrand 2020

rbp_table_info <- readxl::read_excel("/workdir/41586_2020_2077_MOESM3_ESM.xlsx", skip = 1)

rbp_table_info2 <- rbp_table_info %>%
  filter(`RNA stability & decay`==1 | `Translation regulation` == 1 | `Novel RBP` == 1) %>%
  pivot_longer(cols = c("RNA stability & decay", "RNA localization", "RNA export", "Translation regulation", "Novel RBP", "Other"), names_to = "reg_type", values_to = "reg_val")

rbp_table_info %>%
  mutate(n = rowSums(across(`Splicing regulation`:Other))) %>%
  group_by(n) %>%
  dplyr::summarise(n2 = dplyr::n())

# reading in the CisBP-RNA motifs


motif_info <- read.table("/workdir/annotations/CisBP/Homo_sapiens_2025_09_16/RBP_Information_all_motifs.txt", stringsAsFactors = F, header = T, sep = "\t") %>%
  filter(Motif_ID!=".") %>%
  distinct()

cisbp_human_rbp_motifs <- sapply(str_split_i(list.files(path = "/workdir/annotations/CisBP/Homo_sapiens_2025_09_16/pwms_all_motifs/"), "\\.txt", 1),
                                 function(x){
                                   mot <- read_cisbp(paste0("/workdir/annotations/CisBP/Homo_sapiens_2025_09_16/pwms_all_motifs/", x, ".txt"))
                                   if(class(mot)=="list"){
                                     return(NULL)
                                   }
                                   mot['name'] <- x
                                   return(mot)
                                 }, simplify = F)




cisbp_human_rbp_motifs_dna <- switch_alph(cisbp_human_rbp_motifs)



# using FIMO to identify the motifs

utrs_no_filter_gr_seq_reduce <- reduce(utrs_no_filter_gr[utrs_no_filter_gr$intron=="no_intron"]) %>%
  get_sequence(BSgenome.Hsapiens.UCSC.hg38)


fimo_results_cisbp <- runFimo(utrs_no_filter_gr_seq, cisbp_human_rbp_motifs_dna, skip_matched_sequence = F, norc = T) %>%
  as_tibble() %>%
  distinct() %>%
  as_granges()

fimo_results_cisbp2 <- fimo_results_cisbp %>%
  as_tibble() %>%
  mutate(ref = as.character(fimo_results_cisbp %>% get_sequence(BSgenome.Hsapiens.UCSC.hg38)),
         strand = if_else(matched_sequence == ref, "+", "-")) %>%
  as_granges()



fimo_results_cisbp2_hits_470 <- findOverlaps(fimo_results_cisbp2, phastcons_phylop_470_utrs_all_gr_per_base) %>%
  as_tibble() %>%
  mutate(widths = phastcons_phylop_470_utrs_all_gr_per_base@ranges@width[subjectHits],
         phylo470 = phastcons_phylop_470_utrs_all_gr_per_base$phylo470[subjectHits]*widths,
         phast470 = phastcons_phylop_470_utrs_all_gr_per_base$phast470[subjectHits]*widths,
         orig_width = width(fimo_results_cisbp2)[queryHits]) %>%
  group_by(queryHits) %>%
  mutate(widths_n = sum(widths)) %>%
  filter(widths_n>=orig_width) %>%
  summarise(phylo470 = sum(phylo470)/unique(widths_n),
            phast470 = sum(phast470)/unique(widths_n)) %>%
  distinct()


fimo_results_cisbp3 <- inner_join(fimo_results_cisbp2 %>%
                                    as_tibble() %>%
                                    mutate(queryHits = 1:length(fimo_results_cisbp2)),
                                  fimo_results_cisbp2_hits_470 %>%
                                    distinct()) %>% 
  group_by(motif_id) %>% 
  dplyr::mutate(score_max = max(score),
                consGroup = if_else(phast470>=0.5, "cons", "noncons"),
                rbpName = motif_info$RBP_Name[motif_info$RBP_Status == "D" & 
                                                motif_info$RBP_Species == "Homo_sapiens"][match(motif_id, motif_info$Motif_ID[motif_info$RBP_Status == "D" & 
                                                                                                                                motif_info$RBP_Species == "Homo_sapiens"])]) %>%
  ungroup() %>%
  filter(score>=(score_max-1)) %>%
  dplyr::select(-queryHits) %>%
  distinct() %>%
  as_granges()


#########
#polyA: importing sites, filtering by expression, and assigning primary/secondary etc
#########

polyAsite <- read.table("/workdir/annotations/PolyASite/Homo_sapiens/atlas.clusters.2.0.GRCh38.96_noheader.txt.gz", header = F, stringsAsFactors = F, sep = "\t")
head(polyAsite)


polyAsite <- polyAsite %>%
  filter(V10 %in% c("TE", "EX", "DS"))



polyAsite_meta <- read_lines("/workdir/annotations/PolyASite/Homo_sapiens/atlas.clusters.2.0.GRCh38.96_header.txt")

polyAsite_meta[1:13]

do.call(data.frame, str_split(polyAsite_meta[14:length(polyAsite_meta)], pattern = "\\|"))

str_split(polyAsite_meta, pattern = "\\|", simplify = T)

polyAsite$testis <- rowMeans(polyAsite[,grep("testis|Testis", str_split_i(polyAsite_meta, pattern = "\\|", 3))])


polyAsite_all_sites_gr <- 
  polyAsite %>%
  filter(V1 %in% c(1:22, "X", "Y") & (testis>=0.5 | V5 >=0.5)) %>%
  dplyr::rename(TPM = V5,
                testisTPM = testis,
                end = V3,
                site_name = V4,
                strand = V6,
                summit = V7,
                repSite_signals = V13,
                gene_name = V11,
                annot = V10) %>%
  mutate(start = V2+1,
         seqnames = paste0("chr", V1)) %>%
  select(seqnames, start, end, strand,
         TPM,
         testisTPM,
         site_name,
         summit,
         repSite_signals,
         gene_name,
         annot) %>%
  mutate(expr_grouping = if_else(testisTPM>=5 & TPM>=5, "general_high", 
                                 if_else(TPM>=5, "other_high", 
                                         if_else(testisTPM>=5, "testis_high", 
                                                 if_else(TPM>=0.5 & testisTPM>=0.5, "general_low", 
                                                         if_else(TPM>=0.5, "other_low", 
                                                                 if_else(testisTPM>=0.5, "testis_low", "unexpressed"))))))) %>%
  as_granges()




polyAsite_all_sites_gr <- left_join(left_join(polyAsite_all_sites_gr %>%
                                                as_tibble() %>%
                                                mutate(queryHits = 1:length(polyAsite_all_sites_gr),
                                                       prec_subj = follow(polyAsite_all_sites_gr, genes_96_txdb_genes)),
                                              left_join(distanceToNearest(polyAsite_all_sites_gr, genes_96_txdb_genes) %>%
                                                          as_tibble(),
                                                        genes_96_txdb_genes %>%
                                                          as_tibble() %>%
                                                          mutate(subjectHits = 1:length(genes_96_txdb_genes)) %>%
                                                          select(subjectHits, geneSymbol))),
                                    genes_96_txdb_genes %>%
                                      as_tibble() %>%
                                      mutate(prec_subj = 1:length(genes_96_txdb_genes),
                                             prec_end = if_else(strand=="+", end, start)) %>%
                                      select(prec_subj, prec_end, geneSymbol) %>%
                                      dplyr::rename(geneSymbol2 = geneSymbol)) %>%
  mutate(geneSymbol = if_else(distance==0, geneSymbol, geneSymbol2)) %>%
  select(-queryHits, -prec_subj, -subjectHits, -distance, -geneSymbol2, -prec_end) %>%
  dplyr::group_by(geneSymbol) %>%
  dplyr::mutate(nn = dplyr::n_distinct(start),
                site_type = if_else(nn==1, "single",
                                    if_else(strand == "+",
                                            if_else(end == max(end),
                                                    "distal",
                                                    if_else(start == min(start), 
                                                            "proximal", "middle")),
                                            if_else(start == min(start),
                                                    "distal",
                                                    if_else(end == max(end),
                                                            "proximal", "middle")))),
                tes_max = max(testisTPM),
                tot_max = max(TPM),
                expr_test = if_else(testisTPM == tes_max, "primary", "secondary"),
                expr_all = if_else(TPM == tot_max, "primary", "secondary")) %>%
  ungroup() %>%
  as_granges()

polyAsite_all_sites_gr <- polyAsite_all_sites_gr %>%
  mutate(polyA_grouping = if_else(is.na(repSite_signals),
                                  "None",
                                  if_else(grepl("AATAAA", repSite_signals),
                                          "Strong",
                                          if_else(grepl("ATTAAA", repSite_signals),
                                                  "Intermediate", "Weak"))))

polyAsite_all_sites_gr_PAS <- polyAsite_all_sites_gr %>%
  as_tibble() %>%
  filter(!is.na(repSite_signals)) %>%
  group_by(seqnames, strand, TPM, testisTPM, site_name,
           gene_name, annot, expr_grouping, geneSymbol, 
           site_type, polyA_grouping, nn, expr_test, expr_all) %>%
  reframe(pAsig = str_squish(unlist(str_split(repSite_signals, ";")))) %>%
  ungroup() %>%
  mutate(pa_pos = as.numeric(str_split_i(pAsig, "@", 3)),
         pAsig2 = str_split_i(pAsig, "@", 1),
         polyA_grouping = if_else(pAsig2 == "AATAAA", "Strong",
                                  if_else(pAsig2 == "ATTAAA", "Intermediate", "Weak")),
         start = if_else(strand == "+", pa_pos, pa_pos-5),
         end = if_else(strand == "+", pa_pos+5, pa_pos),
         width = 6) %>%
  select(-pAsig, -pa_pos) %>%
  as_granges()


polyAsite_all_sites_gr_PAS_hits_470 <- findOverlaps(polyAsite_all_sites_gr_PAS, phastcons_phylop_470_utrs_all_gr_per_base) %>%
  as_tibble() %>%
  mutate(widths = phastcons_phylop_470_utrs_all_gr_per_base@ranges@width[subjectHits],
         phylo470 = phastcons_phylop_470_utrs_all_gr_per_base$phylo470[subjectHits]*widths,
         phast470 = phastcons_phylop_470_utrs_all_gr_per_base$phast470[subjectHits]*widths,
         orig_width = width(polyAsite_all_sites_gr_PAS)[queryHits]) %>%
  group_by(queryHits) %>%
  mutate(widths_n = sum(widths)) %>%
  filter(widths_n>=orig_width) %>%
  summarise(phylo470 = sum(phylo470)/unique(widths_n),
            phast470 = sum(phast470)/unique(widths_n)) %>%
  distinct()


polyAsite_all_sites_gr_PAS <- inner_join(polyAsite_all_sites_gr_PAS %>%
                                           as_tibble() %>%
                                           mutate(queryHits = 1:length(polyAsite_all_sites_gr_PAS)),
                                         polyAsite_all_sites_gr_PAS_hits_470 %>%
                                           distinct()) %>% 
  dplyr::select(-queryHits) %>%
  distinct() %>%
  as_granges()




#########
# processing eqts and paQTLs
##############################

parquet_eQTL_v10 <- sapply(read.table("/workdir/gtex/v10/GTEx_v10_SuSiE_eQTL/sample_name.txt", stringsAsFactors = F)$V1,
                           function(x) read_parquet(paste0("/workdir/gtex/v10/GTEx_v10_SuSiE_eQTL/", x, ".v10.eQTLs.SuSiE_summary.parquet")), simplify = F) %>%
  bind_rows(.id = "sample_type")

parquet_eQTL_v10

parquet_eQTL_v10_gr <- parquet_eQTL_v10 %>%
  mutate(seqnames = str_split_i(variant_id, "_", 1),
         start = as.numeric(str_split_i(variant_id, "_", 2)),
         ref = str_split_i(variant_id, "_", 3),
         alt = str_split_i(variant_id, "_", 4)) %>%
  filter(nchar(ref) == 1 & nchar(alt) == 1) %>%
  mutate(width = 1) %>%
  as_granges()


summary(parquet_eQTL_v10$pip)



parquet_apaQTL_v10 <- sapply(read.table("/workdir/gtex/v10/GTEx_v10_SuSiE_apaQTL/sample_name.txt", stringsAsFactors = F)$V1,
                             function(x) read_parquet(paste0("/workdir/gtex/v10/GTEx_v10_SuSiE_apaQTL/", x, ".v10.apaQTLs.SuSiE_summary.parquet")), simplify = F) %>%
  bind_rows(.id = "sample_type")

parquet_apaQTL_v10


parquet_apaQTL_v10_gr <- parquet_apaQTL_v10 %>%
  mutate(seqnames = str_split_i(variant_id, "_", 1),
         start = as.numeric(str_split_i(variant_id, "_", 2)),
         ref = str_split_i(variant_id, "_", 3),
         alt = str_split_i(variant_id, "_", 4)) %>%
  filter(nchar(ref) == 1 & nchar(alt) == 1) %>%
  mutate(width = 1) %>%
  as_granges()

##############################
# making lists of infertility-associated and all sites
##############################

reg_site_list_inf <- 
  GRangesList(miRNA = combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) & 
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
                                                                                     miRNA_families_human_unique$miR.family[miRNA_families_human$Family.Conservation.>(-1)]] %>%
                as_tibble() %>%
                dplyr::select(start, end, width, seqnames, strand, phast470, phylo470) %>%
                mutate(region = "miRNA") %>%
                as_granges(),
              polyAsite = polyAsite_all_sites_gr_PAS %>%
                as_tibble() %>%
                filter(testisTPM>=0.5) %>%
                dplyr::select(start, end, width, seqnames, strand, phast470, phylo470) %>%
                mutate(region = "polyAsite") %>%
                as_granges(),
              rbps = fimo_results_cisbp3[fimo_results_cisbp3$score == fimo_results_cisbp3$score_max &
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
                as_tibble() %>%
                dplyr::select(start, end, width, seqnames, strand, phast470, phylo470) %>%
                mutate(region = "rbps") %>%
                as_granges())




reg_site_list <- 
  GRangesList(miRNA = combined_context_score_family_gr_transcripts_hg38_unfiltered[combined_context_score_family_gr_transcripts_hg38_unfiltered$context...score<=(-0.15) &
                                                                                     combined_context_score_family_gr_transcripts_hg38_unfiltered$miR.family 
                                                                                   %in% miRNA_families_human$miR.family[miRNA_families_human$Family.Conservation.>(-1)]] %>%
                as_tibble() %>%
                dplyr::select(start, end, width, seqnames, strand, phast470, phylo470) %>%
                as_granges(),
              polyAsite = polyAsite_all_sites_gr_PAS %>%
                as_tibble() %>%
                filter(testisTPM>=0.5 | TPM>=0.5) %>%
                dplyr::select(start, end, width, seqnames, strand, phast470, phylo470) %>%
                mutate(region = "polyAsite") %>%
                as_granges(),
              rbps = fimo_results_cisbp3[fimo_results_cisbp3$score == fimo_results_cisbp3$score_max &
                                           fimo_results_cisbp3$motif_id %in% 
                                           (motif_info %>%
                                              filter(RBP_Status == "D" & 
                                                       RBP_Name %in% c(rbp_table_info %>%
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
                                                                       "CELF3", "ELAVL3", "SAMD4A", "ZC3H12A")) %>%
                                              select(Motif_ID) %>% unlist(use.names = F))] %>%
                as_tibble() %>%
                dplyr::select(start, end, width, seqnames, strand, phast470, phylo470) %>%
                mutate(region = "rbps") %>%
                as_granges())







######

# RData object with required files


save(reg_site_list, reg_site_list_inf, combined_context_score_family_gr_transcripts_hg38_unfiltered, fimo_results_cisbp3)







