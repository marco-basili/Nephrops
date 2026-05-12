# Starting 16S analysis
# load R library

#################
 #   CUTADAPT
# rimozione Primer paired end
# scartando le untrimmed

'
for i in *_R1_001.fastq.gz;
do
SAMPLE=$(echo ${i} | sed "s/_R1_\001\.fastq.gz//") 
cutadapt -g "CCTACGGGNGGCNGCAG;max_error_rate=0.20" -G "GACTACNNGGGTATCTAATCC;max_error_rate=0.20" --discard-untrimmed -o ${SAMPLE}_R1_001_noP.fastq.gz -p ${SAMPLE}_R2_001_noP.fastq.gz ${SAMPLE}_R1_001.fastq.gz ${SAMPLE}_R2_001.fastq.gz
done
'
library(dada2)

path_Pomo <- "Row_Seq/" 
list.files(path_Pomo)

fnFs_Pomo <- sort(list.files(path_Pomo, pattern="R1_001.fastq.gz", full.names = TRUE))
fnRs_Pomo <- sort(list.files(path_Pomo, pattern="R2_001.fastq.gz", full.names = TRUE))
sample.names_Pomo <- sapply(strsplit(basename(fnFs_Pomo), "_S"), `[`, 1)

plotQualityProfile(fnFs_Pomo[10:21])

filtFs_Pomo <- file.path(path_Pomo, "filtered2", paste0(sample.names_Pomo, "_F_filt.fastq.gz"))
filtRs_Pomo <- file.path(path_Pomo, "filtered2", paste0(sample.names_Pomo, "_R_filt.fastq.gz"))

names(filtFs_Pomo) <- sample.names_Pomo
names(filtRs_Pomo) <- sample.names_Pomo

set.seed(100)
# Set the seed of R‘s random number generator, which is useful for creating simulations or random 
# objects that can be reproduced.

# questo è buono
Pomo_out <- filterAndTrim(fnFs_Pomo, filtFs_Pomo, fnRs_Pomo, filtRs_Pomo, trimLeft = c(17,21), truncLen=c(260,220),
                          maxN=0, maxEE=c(3,3), truncQ=2, rm.phix=TRUE,
                          compress=TRUE, multithread=FALSE)

errF_Pomo <- learnErrors(filtFs_Pomo, multithread=FALSE, randomize=TRUE, verbose=TRUE)
errR_Pomo <- learnErrors(filtRs_Pomo, multithread=FALSE, randomize=TRUE, verbose=TRUE)

dadaF_Pomo <- dada(filtFs_Pomo, err=errF_Pomo, multithread=TRUE)
dadaR_Pomo <- dada(filtRs_Pomo, err=errR_Pomo, multithread=TRUE)


mergers_Pomo <- mergePairs(dadaF_Pomo, filtFs_Pomo, dadaR_Pomo, filtRs_Pomo, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers_Pomo[[1]])

seqtab_Pomo <- makeSequenceTable(mergers_Pomo)
dim(seqtab_Pomo)
# [1]   104 21858
seqtab.nochim_Pomo <- removeBimeraDenovo(seqtab_Pomo, method="consensus", multithread=FALSE, verbose=TRUE)
# Identified 17131 bimeras out of 54804 input sequences

dim(seqtab.nochim_Pomo)
sum(seqtab.nochim_Pomo)/sum(seqtab_Pomo)
# [1] 0.96187


getN <- function(x) sum(getUniques(x))
track_Pomo <- cbind(Pomo_out, sapply(dadaF_Pomo, getN), sapply(dadaR_Pomo, getN), sapply(mergers_Pomo, getN), rowSums(seqtab.nochim_Pomo))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaF_Pomo, getN) with getN(dadaF_Pomo)
colnames(track_Pomo) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track_Pomo) <- sample.names_Pomo
head(track_Pomo,100)

write.csv( track_Pomo,"out_Pomo2026.csv")

save.image()
taxa_seqtab_Pomo <- assignTaxonomy(seqtab.nochim_Pomo, "../Silva/silva_nr99_v138.1_train_set.fa.gz", multithread=TRUE)
seqtab.nochim_Pomo <-otu_table(seqtab.nochim_Pomo, taxa_are_rows = FALSE)
taxa_seqtab_Pomo <- tax_table(taxa_seqtab_Pomo)

saveRDS(taxa_seqtab_Pomo, file ="taxa_table_Pomo_filt2.RDS")
saveRDS(seqtab.nochim_Pomo, file ="otu_table_Pomo_filt2.RDS")

######################

# load library
library(phyloseq)
library(microbiome)
library(ggplot2)
library(tidyr)
library(vegan)
library(RColorBrewer)
library(gridExtra)
library(vegan)
library(dplyr)
library(ggrepel)


# Palette 
library(pals)
pal.bands(alphabet, alphabet2, cols25, glasbey, kelly, polychrome, 
          stepped, tol, watlington,
          show.names=FALSE)




###################
#  FILT  2
#####################

seqtab.nochim_Pomo <-readRDS("otu_table_Pomo_filt2.RDS")
taxa_seqtab_Pomo <-readRDS("taxa_table_Pomo_filt2.RDS")
sample_env<-read.csv("Meta.csv", row.names = 1)

# Oggetto Phyloseq ottenuto da DADA2 Marco (2026)
ps<-phyloseq(otu_table(seqtab.nochim_Pomo, taxa_are_rows = FALSE), tax_table(taxa_seqtab_Pomo))
ps<- merge_phyloseq(ps, sample_data(sample_env))

# Extract sequence table and add ASV name
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))

# assegnare nome (semplificato) ai campioni
sample_names(ps)<- sample_data(ps)$Num..Campione

##########################
# test dimensioni samples
# rimuovere campioni con 0 o xx reads
ps_subset<- subset_samples(ps,sample_sums(ps) > 0)
# da 104 a 103 campioni 
ps_subset2<- subset_samples(ps,sample_sums(ps) > 500)
# da 104 a 73 campioni 
ps_subset3<- subset_samples(ps,sample_sums(ps) > 1000)
# da 104 a 65 campioni 
ps_subset4<- subset_samples(ps,sample_sums(ps) > 5000)
# da 104 a 53 campioni 

write.csv(otu_table(ps_subset4), "Otu_tab_Filtered.csv")
write.csv(tax_table(ps_subset4), "Taxa_tab_Filtered.csv")


# check del totale delle reads
mean(sample_sums(ps_subset4))
mean(sample_sums(subset_samples(ps_subset4, sample_data(ps_subset4)$Type == "Nephrops")))
mean(sample_sums(subset_samples(ps_subset4, sample_data(ps_subset4)$Type != "Nephrops")))
# Subset Nephrops
ps_subset4_Nep<-subset_samples(ps_subset4, sample_data(ps_subset4)$Type == "Nephrops")

# Rarefaction
subset_otu <- as.matrix.data.frame(otu_table(ps_subset4))
Col_Site<-ps_subset4@sam_data[["Type"]]
Col_Site <- gsub("Sediment", "#FF7F00", Col_Site)
Col_Site <- gsub("Water", "Dodgerblue", Col_Site)
Col_Site <- gsub("Nephrops", "Black", Col_Site)

S <- specnumber(subset_otu) # observed number of species
raremax <- min(rowSums(subset_otu))
Srare <- rarefy((subset_otu), raremax)
plot(S, Srare, xlab = "Observed No. of Species", ylab = "Rarefied No. of Species")
abline(0, 1)
rarecurve(subset_otu, step = 10, col = Col_Site, 
          xlab = "Sample Size", ylab = "Species")
abline(v=(min(rowSums((otu_table(subset_otu, taxa_are_rows = TRUE))))))
# overview of the sample dimension
barplot(rowSums(seqtab.nochim_Pomo))
hist(sample_sums(ps_subset4), breaks = 25)

###############################################
# Agglomerate  Taxa for "Phylum" rank test
# test on not normalized abundance table
###############################################

########################################
# Pre-processing, Taxonomical check e Normalizzazione
########################################

# check presenza chloroplasti
ps_Chloroplast <- ps_subset4 %>% subset_taxa( Order  == "Chloroplast" | Family  == "Mitochondria")
plot_bar(ps_Chloroplast, fill = "Phylum")+
  facet_grid(~Type*Data, scales = "free", space = "free")

# check presenza Archaea
ps_Arch <-  (subset_taxa(ps_subset4, (Kingdom  == "Archaea" ) ))
plot_bar(ps_Arch, fill = "Phylum")+
  facet_grid(~Type*Data, scales = "free", space = "free")
# rimozione Chloroplast (Usually found at Order taxonomic level) and Mytochondria (at Family)

ps_Bac <- ps_subset4 %>%
  subset_taxa(
    Family  != "Mitochondria" &
      Order   != "Chloroplast"
  )

# normalizazione con mediana (calcolata su tutto il dataset)
ps_normaliz <- transform_sample_counts(ps_subset4, function(x) ((x / sum(x))*median(readcount(ps_subset4))))
# trasformare in percentuale (relative abundance)
ps_norm_rel <- transform_sample_counts(ps_normaliz, function(x) ((x / sum(x))*100))

########################
# Barplot normalizzato Phylum totale
########################

# raggruppare a livello di taxa = Phylum
ps_norm_phylum = tax_glom(ps_norm_rel, taxrank="Phylum", NArm=FALSE)
ps_norm_class = tax_glom(ps_norm_rel, taxrank="Order", NArm=FALSE)
ps_norm_Gen = tax_glom(ps_norm_rel, taxrank="Genus", NArm=FALSE)
ps_norm_Fam = tax_glom(ps_norm_rel, taxrank="Family", NArm=FALSE)

#####
# subset only Nephrops
ps_Nep<-subset_samples(ps_norm_rel, sample_data(ps_norm_rel)$Type == "Nephrops")

ps_Nep_phylum = tax_glom(ps_Nep, taxrank="Phylum", NArm=FALSE)
ps_Nep_Fam = tax_glom(ps_Nep, taxrank="Family", NArm=FALSE)

#  Focus e osservazione top 10 Phylum & Family
top.names = names(sort(taxa_sums(ps_Nep_Fam), TRUE)[1:20])
#Cut down the physeq.tree data to only the top 10 Phyla
top = prune_taxa(top.names, ps_Nep_Fam)
plot_bar(top, fill = "Family")+
  facet_grid(~Type*Site*Data, scales = "free", space = "free")+
  scale_fill_manual(values=unname(glasbey()))+
  theme(  axis.text.x=element_blank(),axis.title.x = element_blank(),
          panel.background=element_rect(fill="white"),
          panel.grid=element_blank(),
          strip.clip = "off",   strip.text.x  = element_text( angle=90),
        legend.position = "bottom",
        legend.key.size = unit(0.8, "lines"),
        legend.key.height = NULL,
        legend.key.width = NULL,
        legend.text = element_text(size = rel(.8)))

# mean and sd of specific Taxa
mean(sample_sums(subset_taxa(ps_Nep, Family == "Fusobacteriaceae")))
sd(sample_sums(subset_taxa(ps_Nep,  Family == "Fusobacteriaceae")))

# new barplot with pool for each group
sample_data(ps_Nep_Fam)$Group <- paste(sample_data(ps_Nep_Fam)$Site,
                                 sample_data(ps_Nep_Fam)$Data,
                                 sep = "_")

# Merge samples by the new grouping column
ps_Nep_grouped <- merge_samples(ps_Nep_Fam, "Group", mean)
ps_Nep_group_rel <- transform_sample_counts(ps_Nep_grouped, function(x) ((x / sum(x))*100))

#  Focus e osservazione top 10 Family
top.names = names(sort(taxa_sums(ps_Nep_grouped), TRUE)[1:10])
#Cut down the physeq.tree data to only the top 10 Phyla
top = prune_taxa(top.names, ps_Nep_grouped)
plot_bar(top, fill = "Family")+
  scale_fill_manual(values=unname(glasbey()))+
  theme(  axis.title.x = element_blank(),
          panel.background=element_rect(fill="white"),
          panel.grid=element_blank(),
          strip.clip = "off",   strip.text.x  = element_text( angle=90),
          legend.position = "right",
          legend.key.size = unit(0.8, "lines"),
          legend.key.height = NULL,
          legend.key.width = NULL,
          legend.text = element_text(size = rel(.8)))

###################################
# All samples
# filter the environmental samples
ps_norm_rel_Bottom <- subset_samples(ps_norm_rel, sample_data(ps_norm_rel)$Type2 != "Water_Sup" &
                                       sample_data(ps_norm_rel)$Type2 != "Water_Middle")

# Calculate different ALPHA diversity indices
richness <- specnumber((otu_table(ps_norm_rel_Bottom))) #calculate different diversity indices
shannon <- microbiome::alpha(ps_norm_rel_Bottom, index = 'shannon' )
# anche estimateR funziona, ma in questo caso ha problemi con numeri non interi
shannon$richness <- richness

#convert cluster object to use with ggplot
sample_alpha <- meta(ps_norm_rel_Bottom_Fam)
sample_alpha$shannon <- shannon$diversity_shannon
sample_alpha$richness <- shannon$richness

# ANOVA
fit <- aov(shannon~Type, data=sample_alpha)
summary(fit)

# Evidenziare differenze tra i gruppi singolarmente
tuk<-TukeyHSD(fit, "Type",  ordered = TRUE)
tuk
plot(TukeyHSD(fit,"Type"))

sample_alpha %>%  ggplot(aes(x=as.factor(Data), y=shannon))+
  geom_violin(aes(fill=Site)) +
  facet_grid(~Type2, scales = "free", space = "free")+
  scale_fill_manual(values=unname(glasbey()))+
  #stat_pvalue_manual(pwc, hide.ns = TRUE) +
  theme_classic()

######################

# Group samples per Site-Data factor


# Merge samples by the new grouping column
sample_data(ps_norm_rel_Bottom)$Group <- paste(sample_data(ps_norm_rel_Bottom)$Site,
                                   sample_data(ps_norm_rel_Bottom_Fam)$Data,
                                   sample_data(ps_norm_rel_Bottom_Fam)$Type2,
                                   sep = "_")

# Merge samples by the new grouping column
ps_grouped <- merge_samples(ps_norm_rel_Bottom, "Group", mean)
ps_grouped@sam_data[["Group"]] <-  sample_names(ps_grouped)

ps_group_rel <- transform_sample_counts(ps_grouped, function(x) ((x / sum(x))*100))
ps_group_phylum = tax_glom(ps_group_rel, taxrank="Phylum", NArm=FALSE)
ps_group_Fam = tax_glom(ps_group_rel, taxrank="Family", NArm=FALSE)
#  Focus e osservazione top 10 Phylum

top.names = names(sort(taxa_sums(ps_group_phylum), TRUE)[1:10])
#Cut down the physeq.tree data to only the top 10 Phyla
top = prune_taxa(top.names, ps_group_phylum)
plot_bar(top, fill = "Phylum")+
  scale_fill_manual(values=unname(glasbey()))+
  theme(  axis.title.x = element_blank(),
          panel.background=element_rect(fill="white"),
          panel.grid=element_blank(),
          strip.clip = "off",   strip.text.x  = element_text( angle=90),
          legend.position = "right",
          legend.key.size = unit(0.8, "lines"),
          legend.key.height = NULL,
          legend.key.width = NULL,
          legend.text = element_text(size = rel(.8)))




###############################
# ordination plot
###############################

# calcolare la matrice di distanze
# si possono usare diverse distanze e metodi (i.e Jaccard, Bray, Euclidea....)
ps_j_w <- phyloseq::distance(ps_Nep, method = "bray")
ord_nmds_w <- ordinate(ps_Nep, ps_j_w, method = "NMDS")
# stress = 0.17

# sceglierre color e shape per diverse visualizzazioni
plot_ordination(ps_Nep, ord_nmds_w, title="NMDS bray") + 
  geom_point(aes(color = as.factor(Site), shape = Site),  stroke=1, size =3)+
  #stat_ellipse(geom = "polygon",aes(color = as.factor(Data)))+
  #scale_shape_manual(values = c(21,22,15,16,17))+
  scale_color_manual(values=unname(glasbey()))+
  #scale_colour_gradient(low = "gold", high = "black")+
  theme(panel.background = element_rect(fill = "white", colour = "grey50"))


library(vegan)
# Test dispersion
disp <- betadisper(ps_j_w, sample_data(ps_Nep)$Site)
disp

anova(disp)
permutest(disp)

#ANOSIM per test statistici
# (Analysis of Similarity)
anosim(ps_j_w, sample_data(ps_Nep)$Site, 
       permutations = 999)


# PERMANOVA
permanova_result <- adonis2(ps_j_w~Site*Data , data = as(sample_data(ps_Nep),"data.frame"))
permanova_result
###################

# check taxa that drive the beta diversity - ENVFIT

#  Extract NMDS scores for samples
nmds_scores <- as.data.frame(scores(ord_nmds_w, display = "sites"))
nmds_scores$SampleID <- sample_names(ps_Nep)
metadata <- as.data.frame(sample_data(ps_Nep))
plot_data <- cbind(nmds_scores, metadata)

#  Fit taxa to ordination (envfit)
otu_table_t <- as(otu_table(ps_Nep), "matrix")
list<-as(ps_Nep@tax_table[,4], "matrix")
colnames(otu_table_t) <- list
subset_taxa<-subset(otu_table_t[,c(1:1000)])
fit <- envfit(ord_nmds_w, subset_taxa, permutations = 999)


#  Extract significant taxa (p < 0.05)
sig_taxa <- fit$vectors[fit$vectors$pvals <= 0.05, ]
sig_taxa <- sig_taxa[order(sig_taxa$r2, decreasing = TRUE), ]
head(sig_taxa, 10)  #

#  Get top discriminant taxa (highest R2)
fit_df <- as.data.frame(fit$vectors$arrows)
fit_df$R2 <- fit$vectors$r
fit_df$p <- fit$vectors$pvals
top_taxa <- fit_df %>% 
  arrange(desc(R2)) %>% 
    slice(1:20) # Top 10 discriminant taxa


top_taxa_p <- fit_df %>% 
  arrange(desc(-p)) %>% 
  slice(1:20) # Top 10 discriminant taxa


top.names = row.names(top_taxa)
#write.csv(otu_table(top), "discriminant_taxa.csv")
list_ASV_Taxa<-as(colnames(otu_table_t),"matrix")
filtered_mat <- list_ASV_Taxa[rownames(list_ASV_Taxa) %in% top.names, ]

write.csv(filtered_mat, "discriminant_taxa2.csv")

#  NMDS plot with taxa arrows
ggplot(plot_data, aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes( shape = Site, color = as.factor(Data)),size = 5, alpha = 0.8) +
  stat_ellipse(aes(color=as.factor(Data)),level = 0.80, linetype = 2, size = 1)+
  geom_segment(data = top_taxa, aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  geom_text_repel(data = top_taxa, aes(x = NMDS1, y = NMDS2, label = rownames(top_taxa)), 
                   col = "black",size = 3, max.overlaps = Inf) +
  theme_minimal() +
  labs(title = "NMDS of Microbial Communities",
       subtitle = "Arrows: Most discriminant taxa",
       color = "Year", shape ="Area")
    

# option 2 RDA
# First, run RDA on Hellinger-transformed OTU table
library(vegan)
otu_hell <- decostand(otu_table_t, "hellinger")
rda_model <- rda(otu_hell ~ 1)  # Unconstrained
# Or constrained by groups: rda(otu_hell ~ Group)

# Then find taxa strongly correlated with RDA axes
taxa_scores <- scores(rda_model, display = "species")
# Taxa with high absolute scores (e.g., > |0.5|) on axis 1 or 2 drive separation


###################################
# Taxa focus
# taxonomical composition
    
#  Mean and avg and standard deviation

ps_Nephrops_IN <- subset_samples(ps_Nephrops, sample_data(ps_Nephrops)$Site == "In")
ps_Nephrops_OUT <- subset_samples(ps_Nephrops, sample_data(ps_Nephrops)$Site == "Out")

mean(sample_sums(subset_taxa(ps_Nep, Family =="Mycoplasmataceae")))
sd(sample_sums(subset_taxa(ps_Nep, Family =="Mycoplasmataceae")))
   

##############
# venn
################

install.packages("MiscMetabar")
library(MiscMetabar)
library(ggVennDiagram)

# test change color
if (requireNamespace("ggVennDiagram")) {
  pl1 <- ggvenn_pq(ps_norm_rel_Bottom_Fam, fact = "Type") +
    ggplot2::scale_fill_distiller(palette = "GnBu", direction = 1)
  pl <- ggvenn_pq(ps_Nep_Fam, fact = "Group")+
    ggplot2::scale_fill_distiller(palette = "GnBu", direction = 1)
}
pl1
pl



#################

# Network with taxa per Sample

# Load libraries
library(phyloseq)
library(igraph)
library(reshape2)

# Extract abundance table (OTU table)
otu <- as.data.frame(otu_table(ps_Nep))
# Make sure taxa are rows
if(!taxa_are_rows(ps_Nep)) otu <-(t(otu))
#  Melt into long format: Sample - Family - Abundance
otu_long <- melt(otu, varnames = c("Family", "Sample"), value.name = "Abundance")

# Keep only nonzero abundances (occurrence filter)
otu_long <- subset(otu_long, Abundance > 0.1)

#  Create igraph edges (sample ↔ family, weighted by abundance)
edges <- data.frame(
  from = otu_long$Sample,
  to = otu_long$Family,
  weight = otu_long$Abundance
)

#  Create node attributes
#  Family total abundance (for node size)
family_sizes <- aggregate(Abundance ~ Family, data = otu_long, sum)
family_sizes_filt <- subset(family_sizes, Abundance >0)

# Create a node dataframe
samples <- unique(otu_long$Sample)
families <- unique(otu_long$Family)

nodes <- data.frame(
  name = c(samples, families),
  type = c(rep("Sample", length(samples)), rep("Family", length(families)))
)

# Add Family abundance size
nodes$size <- ifelse(nodes$type == "Family",
                     family_sizes$Abundance[match(nodes$name, family_sizes$Family)],
                     1) # keep samples as size 1

# Build igraph object
g <- graph_from_data_frame(d = edges, vertices = nodes, directed = FALSE)

#  Plot
plot(
  g,
  vertex.color = ifelse(V(g)$type == "Sample", "skyblue", "tomato"),
  vertex.shape = ifelse(V(g)$type == "Sample", "circle", "circle"),
  vertex.size = ifelse(V(g)$type == "Sample", 8, 4), # scale Family size
  vertex.label = NA,
  edge.width = E(g)$weight /2, # scale edge by abundance
  edge.color = "grey70",
  layout = layout_with_fr
)

# Save as CSV for Gephi
colnames(edges)<-c("Source", "Target", "Weight")
write.csv(edges, "edges.csv", row.names = FALSE)

# Extract taxonomy table
tax <- as.data.frame(tax_table(ps_Nep))

# join table
tax_filt <- merge(tax,family_sizes, by.x = "row.names", by.y = "Family")
row.names(tax_filt) <- tax_filt$Row.names

# Extract sample metadata
smd <- as.data.frame(sample_data(ps_Nep))
smd$Sample <- rownames(smd)

# Build nodes table
nodes_samples <- data.frame(
  Id = smd$Sample,
  Label = smd$Sample,
  Type = "Sample",
  Group = smd$Group,       # example: grouping variable
  Site = smd$Site        # example: another grouping variable
)

nodes_taxa <- data.frame(
  Id = rownames(tax_filt),
  Label = tax_filt$Family,
  Type = "Family",
  Phylum = tax_filt$Phylum,
  Class = tax_filt$Class,
  Abundance = tax_filt$Abundance
)
nodes_taxa <- subset(nodes_taxa, Abundance > 0.1)

# Combine
nodes <- bind_rows(nodes_samples, nodes_taxa)

# Save as CSV for Gephi
write.csv(nodes, "nodes.csv", row.names = FALSE)

##################
# core
###############

library(microbiome)
pseq <- core(ps_Nep, 0, 60/100)

plot_bar(pseq, fill = "Family")+
  facet_grid(~Type*Data*Site, scales = "free", space = "free")+
  theme(  axis.text.x=element_blank(),axis.title.x = element_blank(),
          panel.background=element_rect(fill="white"),
          panel.grid=element_blank())+
  #scale_color(palette = "rainbow")+
  theme(legend.position = "bottom",
        legend.key.size = unit(0.8, "lines"),
        legend.key.height = NULL,
        legend.key.width = NULL,
        legend.text = element_text(size = rel(.8)))


#############################

# Network co-occurrance between 16S and COI
sample_names(ps_Nep)

library(microeco)
library(ggraph)
library(igraph)
library(dplyr)
library(magrittr)
library(tidyr)

if(!require("WGCNA")) install.packages("WGCNA", repos = BiocManager::repositories())

#################################
# load COI dataset (otu and taxa table)
#####################################

COI_NN <- read.csv("~/Desktop/Norvegicus_pomo/COI_NN.csv", row.names=1)
Otu_COI <- COI_NN[,c(8:47)]
Tax_COI <- COI_NN[,c(1:7)]

# filter the ps object
samples_to_keep <- colnames(Otu_COI)
ps_Nep_Gen = tax_glom(ps_Nep, taxrank="Genus", NArm=FALSE)
ps_sub <- prune_samples(sample_names(ps_Nep) %in% samples_to_keep, ps_Nep)
ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

Otu_16S <- as.data.frame(t(otu_table(ps_sub)))
tax_16S <- as.data.frame(tax_table(ps_sub))

# Merge the datasets for 16S and COI
Otu_COI <- as.data.frame(sweep(
  Otu_COI, 2, colSums(Otu_COI), FUN = "/"))
# check the abundance and composition
Otu_COI_n<-Otu_COI
Otu_COI_n$Taxa <- row.names(Otu_COI_n)
df_long <- pivot_longer(Otu_COI_n, -Taxa, names_to = "Sample", values_to = "Abundance")
ggplot(df_long, aes(x = Sample, y = Abundance, fill = Taxa)) +
  geom_bar(stat = "identity")

Otu_16S <- as.data.frame(sweep(
  Otu_16S, 2, colSums(Otu_16S), FUN = "/"))
common_cols <- intersect(names(Otu_16S), names(Otu_COI))
otu_Net_all <- bind_rows(
  select(Otu_16S, all_of(common_cols)),
  select(Otu_COI, all_of(common_cols))
)

tax_Net_all <- bind_rows(tax_16S, Tax_COI)

any(is.na(otu_Net_all))
otu_Net_all[is.na(otu_Net_all)] <- 0
colSums(otu_Net_all)

library(dplyr)
# filttro taxa presenti in solo un campione
# otu_Net_all_pa <- ifelse(otu_Net_all > 0, 1, 0)
otu_filtered <- otu_Net_all[rowSums(otu_Net_all  > 0) > 1, ]
# da 1379 a 334 

taxa_filtered <- tax_Net_all[rownames(tax_Net_all) %in% rownames(otu_filtered), ]

dataset_Net <- microtable$new(
  otu_table = as.data.frame(otu_filtered),
  tax_table = taxa_filtered
)


##############
#  network inference
#############

t1 <- trans_network$new(
  dataset = dataset_Net,
  cor_method = "pearson", 
  use_WGCNA_pearson_spearman = TRUE, 
  taxa_level = "OTU"
  #filter_thres = 0.0001
)

# After filtering, 334 features are left
# poi 325 ??

t1$cal_network(COR_optimization = TRUE)
t1$cal_module(method = "cluster_fast_greedy")

t1$plot_network(method = "ggraph", # c("igraph", "ggraph", "networkD3")
                   node_color = "Kingdom",
                   ggraph_layout = "fr",  #ggraph_layout = "fr", # fr o kk: default "fr"; for method = "ggraph"
                   ggraph_node_size = 5,
                   ggraph_node_text= TRUE,
                   #  COR_p_thres = 0.01, # select the correlation threshold
                   #  COR_optimization = TRUE #find the optimized coefficient threshold
)  + 
  geom_node_point(size = 4, alpha = 0)

# Work on Modules
g <- t1$res_network
modules <- unique(V(g)$module)
module_components <- list()

for (m in modules) {  
  nodes_m <- V(g)[module == m]   # Nodes in the module
  subg <- induced_subgraph(g, vids = nodes_m)   # subgrafo del modulo
  comp <- components(subg)  # Module components (connected subgraphs)
  module_components[[as.character(m)]] <- comp
}

# network coloured by module
ggraph(g, layout = "fr") +
  geom_edge_link(alpha = 0.7) +
  geom_node_point(size = 5,
                  aes(color = module)
  ) + theme_void()+
  scale_color_manual(values=as.vector(stepped(24))
  ) 

