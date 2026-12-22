###New Supplemental Figure 
###Created on: 12/22/26
###Emma Thompson 

# Load packages
library(ggplot2)
library(vegan)
library(dplyr)
library(phyloseq)
library(ape)
library(tidyr)
library(microbiome)
library(vegan)
library(patchwork)
library(cowplot)
library(microViz)
library(ggpubr)

####Reading in GTDB information####

#reading in data (not sure if it's necessary to put this in snce it's in another script but here we go anyways)
#SV table#
sv<- read.csv("featuretable16S 2.csv")
row.names(sv) <- sv$OTU_ID
sv$OTU_ID <- NULL

#Taxonomy#
taxa <- read.csv("taxa_columns.csv")
row.names(taxa) <- taxa$Feature_ID
taxa$Feature_ID <- NULL

#Metadata#
metadata <- read.csv("Metadata16sThesis.csv")

# Convert dataframes into phyloseq format

sv = otu_table(sv, taxa_are_rows = TRUE)
taxa = tax_table(as.matrix(taxa))

metadata <- sample_data(metadata)
rownames(metadata) <- metadata$SampleID
metadata$SampleID <- NULL

metadata.2 <- metadata[!is.na(metadata$Temperature), ]

# merge SV & taxa data into phyloseq object
physeq <- phyloseq(sv, taxa)

# create random phylo tree with ASV names as tips
random_tree = rtree(ntaxa(physeq), rooted=TRUE, tip.label=taxa_names(physeq))

# create new phyloseq object with all info
physeq16s <- phyloseq(sv, taxa, metadata.2, random_tree)

sample_data(physeq16s)

physeq_filtered1 <- subset_samples(physeq16s, Contents != "Bd")

physeq_filtered2 <- subset_samples(physeq_filtered1, Contents != "Bsal")

physeq_filtered3 <- subset_samples(physeq_filtered2, Contents != "Ext_cntrl")

physeq_filtered4 <- subset_samples(physeq_filtered3, Contents != "PCR_cntrl")

physeq_filtered5 <- subset_samples(physeq_filtered4, Contents != "Media")


####Pruning Low Abundance Taxa ####
taxa_to_keep <- taxa_sums(physeq_filtered5) > 800
ps_pruned <- prune_taxa(taxa_to_keep, physeq_filtered5)

sample_data(physeq_filtered5)
ps_sorted <- ps_arrange(physeq_filtered5, Temperature)
sample_data(ps_sorted)

Sample_Data_For_Updating <- data.frame(sample_data(ps_sorted2), check.names = FALSE)
Sample_Data_For_Updating$SampleID <- rownames(Sample_Data_For_Updating)

write.csv(Sample_Data_For_Updating, "Sample_Data_For_Updating.csv", row.names = FALSE)

Sample_data_updated <- read.csv("Sample_Data_For_Updated.csv", check.names = FALSE)
rownames(Sample_data_updated) <- Sample_data_updated$SampleID
Sample_data_updated$SampleID <- NULL

sample_data(ps_sorted) <- sample_data(Sample_data_updated)


####Mean Reads Per Sample ####
total_reads_per_sample <- sort(sample_sums(physeq_filtered5))
mean_reads <- mean(total_reads_per_sample)
print(mean_reads)

set.seed(123)
ps.rarefied.all=rarefy_even_depth(ps_sorted, rngseed=1, sample.size =8000, replace=F)

set.seed(123)
physeq16s.log.all <- transform_sample_counts(ps.rarefied.all, function(x) log(1 + x))
physeq16s.ord.all <- ordinate(physeq16s.log.all, method = "NMDS", distance = "bray")

sample_data(physeq16s.log.all)$Temperature <- as.factor(sample_data(physeq16s.log.all)$Temperature)
sample_data(physeq16s.log.all)$Contents <- as.factor(sample_data(physeq16s.log.all)$Pathogen)
                                                     
 Pathogen_Control_PCoA<- plot_ordination(physeq16s.log.all, physeq16s.ord.all, shape = "Temperature", color = "Pathogen") +
    geom_point(size = 2) +
    scale_color_manual(values = c("Chytrid" = "black", "None" = "#A9A9A9"), 
                       name = "Treatment", # You can also set the title here
                       labels = c("None" = "Control", "Chytrid" = "Pathogen"))+
   theme_classic()
print(Pathogen_Control_PCoA)

ggsave("Pathogen_Control_PCoA.png", plot= Pathogen_Control_PCoA, height = 5, width = 6, units = "in", dpi = 600)
